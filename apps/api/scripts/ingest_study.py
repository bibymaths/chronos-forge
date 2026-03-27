#!/usr/bin/env python3
"""
Phase 5 — Study Directory Preparation & Ingestion.

Reads Phase-4 time-series matrices (logFC / padj for MS and RNA), validates
them, and assembles a self-contained study directory with a JSON manifest.

Usage
-----
    python apps/api/scripts/ingest_study.py \
        --study_id TNF_timecourse \
        --ms_dir  results/ms_matrices \
        --rna_dir results/rna_matrices \
        --outdir  studies
"""
from __future__ import annotations

import argparse
import datetime
import json
from pathlib import Path

import numpy as np
import pandas as pd

# ── Constants ────────────────────────────────────────────────────────

LOGFC_SUFFIX = "_logFC_matrix.csv"
PADJ_SUFFIX = "_padj_matrix.csv"


# ── Helpers ──────────────────────────────────────────────────────────


def _find_matrix_pair(directory: Path) -> tuple[Path, Path]:
    """Return (logFC_path, padj_path) from *directory*.

    Raises ``FileNotFoundError`` when either file is missing or when
    more than one candidate is found for a suffix (ambiguous input).
    """
    logfc_files = sorted(directory.glob(f"*{LOGFC_SUFFIX}"))
    padj_files = sorted(directory.glob(f"*{PADJ_SUFFIX}"))
    if not logfc_files:
        raise FileNotFoundError(
            f"No *{LOGFC_SUFFIX} found in {directory}"
        )
    if len(logfc_files) > 1:
        raise FileNotFoundError(
            f"Multiple *{LOGFC_SUFFIX} found in {directory}: {logfc_files}; "
            "expected exactly one"
        )
    if not padj_files:
        raise FileNotFoundError(
            f"No *{PADJ_SUFFIX} found in {directory}"
        )
    if len(padj_files) > 1:
        raise FileNotFoundError(
            f"Multiple *{PADJ_SUFFIX} found in {directory}: {padj_files}; "
            "expected exactly one"
        )
    return logfc_files[0], padj_files[0]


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
    return df


def build_layer_summary(logfc: pd.DataFrame, padj: pd.DataFrame) -> dict:
    """Return a JSON-serialisable summary dict for one data layer."""
    timepoints = sorted(
        c.replace("logFC_", "") for c in logfc.columns
    )
    finite_vals = logfc.values.ravel()
    finite_vals = finite_vals[~np.isnan(finite_vals)]
    if len(finite_vals) > 0:
        logfc_range: list = [float(np.min(finite_vals)), float(np.max(finite_vals))]
    else:
        logfc_range = [None, None]
    return {
        "features": int(len(logfc)),
        "timepoints": timepoints,
        "logFC_range": logfc_range,
    }


# ── Core functions ───────────────────────────────────────────────────


def prepare_study_dir(
    study_id: str,
    outdir: Path,
    ms_dir: Path | None = None,
    rna_dir: Path | None = None,
) -> Path:
    """Create the study directory tree and copy validated matrices.

    Structure
    ---------
    ::

        {outdir}/{study_id}/
        ├── study.json
        ├── ms/
        │   ├── logFC_matrix.csv
        │   └── padj_matrix.csv
        ├── rna/
        │   ├── logFC_matrix.csv
        │   └── padj_matrix.csv
        └── combined/
            ├── logFC_matrix.csv
            └── padj_matrix.csv

    Returns the ``Path`` to the study root.
    """
    if ms_dir is None and rna_dir is None:
        raise ValueError("At least one of --ms_dir or --rna_dir is required")

    study_root = outdir / study_id
    study_root.mkdir(parents=True, exist_ok=True)

    manifest: dict = {
        "study_id": study_id,
        "created": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "layers": {},
    }

    combined_logfc_frames: list[pd.DataFrame] = []
    combined_padj_frames: list[pd.DataFrame] = []

    for layer_name, src_dir in [("ms", ms_dir), ("rna", rna_dir)]:
        if src_dir is None:
            continue
        src = Path(src_dir)
        logfc_src, padj_src = _find_matrix_pair(src)

        logfc_df = validate_matrix(logfc_src)
        padj_df = validate_matrix(padj_src)

        # Verify that logFC and padj matrices are aligned on feature index and timepoints
        logfc_tp = [c.replace("logFC_", "") for c in logfc_df.columns]
        padj_tp = [c.replace("padj_", "") for c in padj_df.columns]
        if not logfc_df.index.equals(padj_df.index):
            raise ValueError(
                f"Index mismatch between logFC ({logfc_src.name}) and padj "
                f"({padj_src.name}) for layer '{layer_name}'. Both matrices must "
                "have the same features in the same order."
            )
        if logfc_tp != padj_tp:
            raise ValueError(
                f"Column mismatch between logFC ({logfc_src.name}) and padj "
                f"({padj_src.name}) for layer '{layer_name}'. Both matrices must "
                "have the same timepoint columns in the same order."
            )

        # Write validated copies into study dir
        layer_dir = study_root / layer_name
        layer_dir.mkdir(exist_ok=True)
        logfc_df.to_csv(layer_dir / "logFC_matrix.csv")
        padj_df.to_csv(layer_dir / "padj_matrix.csv")

        manifest["layers"][layer_name] = build_layer_summary(logfc_df, padj_df)

        # Prefix feature_ids with layer name so combined rows stay unambiguous
        # even when MS and RNA share UniProt IDs.
        prefixed_index = pd.Index(
            logfc_df.index.map(lambda fid: f"{layer_name}:{fid}"), name="feature_id"
        )
        combined_logfc_frames.append(
            logfc_df.set_axis(prefixed_index).rename(
                columns={c: f"{layer_name}:{c}" for c in logfc_df.columns}
            )
        )
        combined_padj_frames.append(
            padj_df.set_axis(prefixed_index).rename(
                columns={c: f"{layer_name}:{c}" for c in padj_df.columns}
            )
        )

    # ── Combined matrix ──────────────────────────────────────────────
    combined_dir = study_root / "combined"
    combined_dir.mkdir(exist_ok=True)

    combined_logfc = pd.concat(combined_logfc_frames, axis=0)
    combined_padj = pd.concat(combined_padj_frames, axis=0)
    combined_logfc.index.name = "feature_id"
    combined_padj.index.name = "feature_id"
    combined_logfc.to_csv(combined_dir / "logFC_matrix.csv")
    combined_padj.to_csv(combined_dir / "padj_matrix.csv")

    manifest["combined"] = {
        "features": int(len(combined_logfc)),
    }

    # ── Manifest ─────────────────────────────────────────────────────
    manifest_path = study_root / "study.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    return study_root


# ── CLI ──────────────────────────────────────────────────────────────

def main(argv: list[str] | None = None) -> Path:
    parser = argparse.ArgumentParser(
        description="Phase 5: prepare study directory and ingest matrices"
    )
    parser.add_argument("--study_id", required=True,
                        help="Unique study identifier (becomes directory name)")
    parser.add_argument("--ms_dir", default=None,
                        help="Directory containing MS *_logFC_matrix.csv / *_padj_matrix.csv")
    parser.add_argument("--rna_dir", default=None,
                        help="Directory containing RNA *_logFC_matrix.csv / *_padj_matrix.csv")
    parser.add_argument("--outdir", default="studies",
                        help="Parent output directory (default: studies)")
    args = parser.parse_args(argv)

    study_root = prepare_study_dir(
        study_id=args.study_id,
        outdir=Path(args.outdir),
        ms_dir=Path(args.ms_dir) if args.ms_dir else None,
        rna_dir=Path(args.rna_dir) if args.rna_dir else None,
    )
    print(f"Study ingested → {study_root}")
    print(f"Manifest       → {study_root / 'study.json'}")
    return study_root


if __name__ == "__main__":
    main()
