#!/usr/bin/env python3
"""
Phase 5 - Study assembly (schema 2.0).

Assembles a self-contained study directory from validated layer bundles
(``protein``, ``phospho``, ``rna``), each produced by the ETL as
``<prefix>_{logFC_matrix.csv,padj_matrix.csv,feature_metadata.tsv,layer.json}``.
The optional combined view is a block-diagonal union of independent layers
(structural NaN); it is NOT an integrated assay matrix.

Usage
-----
    python apps/api/scripts/ingest_study.py \
        --study_id TNF_timecourse \
        --protein-dir results/protein_matrices \
        --rna-dir     results/rna_matrices \
        --outdir      studies

The legacy ``--ms_dir`` option is a hard error: legacy ``ms`` studies are
historical records and are never silently converted to a protein/phospho layer.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

if __name__ == "__main__":  # allow `python apps/api/scripts/ingest_study.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
import pandas as pd

from apps.api.contracts.bundle import LayerBundle, find_bundle, read_bundle, write_layer_dir
from apps.api.contracts.layers import LAYER_IDS, STUDY_SCHEMA_VERSION, ContractError, StudyMeta
from apps.api.contracts.validate import require_valid, validate_study

# ── Constants ────────────────────────────────────────────────────────

LOGFC_SUFFIX = "_logFC_matrix.csv"
PADJ_SUFFIX = "_padj_matrix.csv"


# ── Helpers ──────────────────────────────────────────────────────────


def validate_matrix(path: Path) -> pd.DataFrame:
    """Read a matrix CSV and perform sanity checks.

    Checks
    ------
    * CSV is readable and non-empty.
    * First column (index) is ``feature_id``.
    * All remaining columns start with ``logFC_`` or ``padj_``.

    Returns the loaded ``DataFrame`` (index = feature_id).
    """
    df = pd.read_csv(path, index_col=0)
    if df.empty:
        raise ValueError(f"Matrix is empty: {path}")
    if df.index.name != "feature_id":
        raise ValueError(
            f"Expected index name 'feature_id', got '{df.index.name}' in {path}"
        )
    # Determine expected column prefix from the canonical filename suffix;
    # fall back to inspecting the actual column names for non-standard filenames.
    if path.name.endswith(LOGFC_SUFFIX):
        prefix = "logFC_"
    elif path.name.endswith(PADJ_SUFFIX):
        prefix = "padj_"
    else:
        all_logfc = all(c.startswith("logFC_") for c in df.columns)
        all_padj = all(c.startswith("padj_") for c in df.columns)
        if all_logfc and not all_padj:
            prefix = "logFC_"
        elif all_padj and not all_logfc:
            prefix = "padj_"
        else:
            raise ValueError(
                f"Could not determine expected column prefix for {path}; "
                "columns must all start with 'logFC_' or all start with 'padj_'."
            )
    bad_cols = [c for c in df.columns if not c.startswith(prefix)]
    if bad_cols:
        raise ValueError(
            f"Unexpected columns {bad_cols} in {path} (expected prefix '{prefix}')"
        )
    if df.index.duplicated().any():
        raise ValueError(f"Duplicate feature_ids in {path}")
    if prefix == "padj_":
        vals = df.to_numpy(dtype=float)
        finite = vals[~np.isnan(vals)]
        if ((finite < 0) | (finite > 1)).any():
            raise ValueError(f"padj values outside [0, 1] in {path}")
    return df


class LegacyLayerError(ValueError):
    """Raised for the removed legacy ``ms_dir`` input."""


_LEGACY_MSG = (
    "ms_dir is no longer supported: legacy 'ms' inputs are not silently converted. "
    "Use --protein-dir (and --phospho-dir only for independently validated "
    "site-level data) with ETL bundles; migrate legacy studies explicitly to a new "
    "versioned study instead of reusing ms data."
)

INTEGRATION_DEFAULT = {
    "status": "not_assessed",
    "reason": "Experimental comparability not assessed",
    "evidence": [],
}
COMBINED_NOTE = {
    "view_type": "block_diagonal_union",
    "integrated": False,
    "note": "Union of independent layers; structural NaN; not an integrated assay matrix",
}


def build_layer_summary(bundle: LayerBundle) -> dict:
    """JSON-serialisable study.json entry for one layer (timepoints in layer order)."""
    vals = bundle.lfc.to_numpy(dtype=float).ravel()
    vals = vals[np.isfinite(vals)]
    rng = [float(vals.min()), float(vals.max())] if len(vals) else [None, None]
    m = bundle.meta
    return {
        "path": f"{m.layer_id}/layer.json",
        "features": int(len(bundle.lfc)),
        "timepoints": list(m.timepoints),
        "time_unit": m.time_unit,
        "organism": m.organism,
        "estimand": m.estimand,
        "execution_mode": m.execution_mode,
        "scientific_validation": m.scientific_validation,
        "logFC_range": rng,
    }


REJECTED_SUFFIX = "_rejected_features.tsv"


def find_rejected_features(phospho_dir: Path) -> Path | None:
    """The phospho ETL's per-row rejected-features file, if present (more than one is an error)."""
    matches = sorted(Path(phospho_dir).glob(f"*{REJECTED_SUFFIX}"))
    if len(matches) > 1:
        raise ValueError(f"Multiple *{REJECTED_SUFFIX} files in {phospho_dir}: "
                         f"{[m.name for m in matches]}; cannot tell which belongs to the bundle")
    return matches[0] if matches else None


def _combined(bundles: dict[str, LayerBundle]) -> tuple[pd.DataFrame, pd.DataFrame]:
    lfc_frames, padj_frames = [], []
    for layer, b in bundles.items():
        idx = pd.Index([f"{layer}:{fid}" for fid in b.lfc.index], name="feature_id")
        lfc_frames.append(b.lfc.set_axis(idx).rename(columns=lambda c, l=layer: f"{l}:{c}"))
        padj_frames.append(b.padj.set_axis(idx).rename(columns=lambda c, l=layer: f"{l}:{c}"))
    lfc = pd.concat(lfc_frames, axis=0)
    padj = pd.concat(padj_frames, axis=0)
    lfc.index.name = padj.index.name = "feature_id"
    return lfc, padj


# ── Core functions ───────────────────────────────────────────────────


def prepare_study_dir(
    study_id: str,
    outdir: Path,
    *,
    protein_dir: Path | None = None,
    phospho_dir: Path | None = None,
    rna_dir: Path | None = None,
    combined: bool = True,
    ms_dir: Path | None = None,
) -> Path:
    """Assemble ``{outdir}/{study_id}`` (schema 2.0) from layer bundle directories.

    All inputs are validated before anything is written; the study is built in a
    temporary sibling directory and renamed into place, so failures leave no
    partial study. An existing study directory is never touched.
    """
    if ms_dir is not None:
        raise LegacyLayerError(_LEGACY_MSG)
    sources = {"protein": protein_dir, "phospho": phospho_dir, "rna": rna_dir}
    sources = {k: Path(v) for k, v in sources.items() if v is not None}
    if not sources:
        raise ValueError("At least one of --protein-dir, --phospho-dir, --rna-dir is required")

    outdir = Path(outdir)
    study_root = outdir / study_id
    if study_root.exists():
        raise FileExistsError(f"Study already exists, refusing to overwrite: {study_root}")

    bundles: dict[str, LayerBundle] = {}
    for layer in LAYER_IDS:  # canonical order
        if layer not in sources:
            continue
        b = read_bundle(find_bundle(sources[layer]))
        if b.meta.layer_id != layer:
            raise ContractError(
                f"layer_id mismatch: {sources[layer]} holds layer_id {b.meta.layer_id!r} "
                f"but was passed as the {layer!r} layer"
            )
        bundles[layer] = b
    rejected = find_rejected_features(sources["phospho"]) if "phospho" in sources else None

    study = StudyMeta(
        schema_version=STUDY_SCHEMA_VERSION,
        study_id=study_id,
        created=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        layers={k: build_layer_summary(b) for k, b in bundles.items()},
        integration={**INTEGRATION_DEFAULT, "evidence": []},
        combined=None,
    )
    comb_lfc = comb_padj = None
    if combined:
        comb_lfc, comb_padj = _combined(bundles)
        study = StudyMeta(**{**study.__dict__, "combined": {**COMBINED_NOTE, "features": int(len(comb_lfc))}})
    require_valid(validate_study(study, {k: b.meta for k, b in bundles.items()}), study_id)

    outdir.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{study_id}.tmp-", dir=outdir))
    try:
        for layer, b in bundles.items():
            write_layer_dir(b, tmp / layer)
        if rejected is not None:  # kept with the layer so release manifests hash it
            shutil.copyfile(rejected, tmp / "phospho" / "rejected_features.tsv")
        if comb_lfc is not None:
            (tmp / "combined").mkdir()
            comb_lfc.to_csv(tmp / "combined" / "logFC_matrix.csv", index_label="feature_id", na_rep="")
            comb_padj.to_csv(tmp / "combined" / "padj_matrix.csv", index_label="feature_id", na_rep="")
        (tmp / "study.json").write_text(
            json.dumps(study.to_dict(), indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        if study_root.exists():
            raise FileExistsError(f"Study already exists, refusing to overwrite: {study_root}")
        umask = os.umask(0)  # read the current umask without changing it
        os.umask(umask)
        os.chmod(tmp, 0o777 & ~umask)  # mkdtemp is 0700; restore umask-default mode
        os.rename(tmp, study_root)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return study_root


# ── CLI ──────────────────────────────────────────────────────────────

def main(argv: list[str] | None = None) -> Path:
    parser = argparse.ArgumentParser(
        description="Phase 5: assemble a schema-2.0 study from protein/phospho/rna layer bundles"
    )
    parser.add_argument("--study_id", required=True,
                        help="Unique study identifier (becomes directory name)")
    parser.add_argument("--protein-dir", dest="protein_dir", default=None,
                        help="Directory with one ETL protein bundle (*_logFC_matrix.csv, "
                             "*_padj_matrix.csv, *_feature_metadata.tsv, *_layer.json)")
    parser.add_argument("--phospho-dir", dest="phospho_dir", default=None,
                        help="Directory with one ETL phospho (phosphosite) bundle")
    parser.add_argument("--rna-dir", "--rna_dir", dest="rna_dir", default=None,
                        help="Directory with one ETL rna bundle")
    parser.add_argument("--ms_dir", default=None,
                        help="REMOVED: raises an error; use --protein-dir")
    parser.add_argument("--outdir", default="studies",
                        help="Parent output directory (default: studies)")
    parser.add_argument("--no-combined", dest="combined", action="store_false",
                        help="Do not write the block-diagonal combined view")
    args = parser.parse_args(argv)

    study_root = prepare_study_dir(
        study_id=args.study_id,
        outdir=Path(args.outdir),
        protein_dir=Path(args.protein_dir) if args.protein_dir else None,
        phospho_dir=Path(args.phospho_dir) if args.phospho_dir else None,
        rna_dir=Path(args.rna_dir) if args.rna_dir else None,
        combined=args.combined,
        ms_dir=Path(args.ms_dir) if args.ms_dir else None,
    )
    print(f"Study ingested -> {study_root}")
    print(f"Manifest       -> {study_root / 'study.json'}")
    return study_root


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileExistsError, FileNotFoundError) as exc:  # incl. LegacyLayerError, ContractError
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)
