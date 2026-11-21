"""Read-only reader for legacy v1 (ms/rna) studies and a protein-only v1 -> v2 converter.

v1 studies are historical records and are never modified. The converter writes a NEW
schema-2.0 study. ``ms`` maps to ``protein`` only under an explicit assertion; a
``phospho`` layer is never created or inferred.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .bundle import LayerBundle, sha256_file, write_bundle
from .feature_md import protein_feature_md
from .layers import FEATURE_MD_COLUMNS, ContractError, new_layer_meta
from .timepoints import order_timepoints

V1_LAYERS = {"ms": "protein", "rna": "rna"}
LEGACY_UNRECORDED = "LEGACY_V1_UNRECORDED"
_ENSEMBL_GENE = re.compile(r"^ENS[A-Z]*G\d{11}$")
_REPO_ROOT = Path(__file__).resolve().parents[3]


@dataclass(frozen=True)
class V1Study:
    root: Path
    manifest: dict
    layers: dict[str, tuple[pd.DataFrame, pd.DataFrame]]


def _read_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, dtype={"feature_id": str}, keep_default_na=False, na_values=[""])
    if "feature_id" not in df.columns:
        raise ContractError(f"not a v1 study: {path} has no feature_id column")
    return df.set_index("feature_id")


def read_v1_study(path: Path) -> V1Study:
    """Read a v1 study without touching it. Raises ContractError('not a v1 study ...')."""
    root = Path(path)
    manifest_path = root / "study.json"
    if not manifest_path.is_file():
        raise ContractError(f"not a v1 study: {manifest_path} is missing")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ContractError(f"not a v1 study: study.json is not valid JSON ({exc})") from exc
    if not isinstance(manifest, dict) or "schema_version" in manifest:
        raise ContractError("not a v1 study: study.json carries schema_version (or is not an object)")
    names = manifest.get("layers")
    if not isinstance(names, dict) or not names or not set(names) <= set(V1_LAYERS):
        raise ContractError(f"not a v1 study: layer keys must be a non-empty subset of {sorted(V1_LAYERS)}, "
                            f"got {sorted(names) if isinstance(names, dict) else names!r}")
    layers = {}
    for name in names:
        files = [root / name / "logFC_matrix.csv", root / name / "padj_matrix.csv"]
        for f in files:
            if not f.is_file():
                raise ContractError(f"not a v1 study: {f} is missing")
        layers[name] = (_read_matrix(files[0]), _read_matrix(files[1]))
    return V1Study(root=root, manifest=manifest, layers=layers)


def _git_commit() -> str:
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=_REPO_ROOT, capture_output=True, text=True)
        out = r.stdout.strip()
        return out if r.returncode == 0 and out else "unknown"
    except Exception:
        return "unknown"


def _detect_baseline(name: str, lfc: pd.DataFrame, padj: pd.DataFrame) -> tuple[list[str], str]:
    tps = [c[len("logFC_"):] for c in lfc.columns if c.startswith("logFC_")]
    if len(tps) != len(lfc.columns) or list(padj.columns) != [f"padj_{t}" for t in tps]:
        raise ContractError(f"v1 layer {name}: logFC/padj columns do not pair up as logFC_<tp>/padj_<tp>")
    if not lfc.index.equals(padj.index):
        raise ContractError(f"v1 layer {name}: logFC and padj feature_id index differ")
    cands = [t for t in tps
             if (lfc[f"logFC_{t}"].to_numpy(dtype=float) == 0.0).all()
             and (padj[f"padj_{t}"].to_numpy(dtype=float) == 1.0).all()]
    if len(cands) != 1:
        raise ContractError(f"v1 layer {name}: cannot determine baseline; need exactly one timepoint with "
                            f"all logFC == 0 and all padj == 1, found {cands}")
    return tps, cands[0]


def _convert_layer(name, lfc, padj, v1_study_id, provenance, organism, relpath) -> LayerBundle:
    layer_id = V1_LAYERS[name]
    ids = [str(i) for i in lfc.index]
    if layer_id == "rna" and not all(_ENSEMBL_GENE.match(i) for i in ids):
        bad = [i for i in ids if not _ENSEMBL_GENE.match(i)][:5]
        raise ContractError("UniProt-keyed v1 RNA cannot be converted: rna feature_ids must be Ensembl "
                            f"gene IDs (e.g. {bad} are not); v1 recorded no gene crosswalk to rebuild one")
    tps, baseline = _detect_baseline(name, lfc, padj)
    labels, values, unit = order_timepoints(tps, baseline, "unknown")
    lfc = lfc[[f"logFC_{t}" for t in labels]].astype(float)
    padj = padj[[f"padj_{t}" for t in labels]].astype(float)
    lfc.index = padj.index = pd.Index(ids, name="feature_id")

    prov = f"legacy_v1:{relpath}"
    if layer_id == "protein":
        md = protein_feature_md(ids, prov)
    else:
        md = pd.DataFrame({
            "source_id": ids, "id_namespace": "ensembl_gene", "mapping_status": "primary_id",
            "provenance": prov, "ensembl_gene_id": ids, "gene_symbol": "", "uniprot_crosswalk": "",
            "crosswalk_status": "none", "shared_uniprot": "false",
        }, index=pd.Index(ids, name="feature_id"))[list(FEATURE_MD_COLUMNS["rna"][1:])]
    meta = new_layer_meta(
        layer_id, organism=organism, time_unit=unit, timepoints=labels, time_values=values,
        source_contrast_labels={t: None for t in labels},  # v1 recorded no contrast labels
        baseline_label=baseline, statistical_method=LEGACY_UNRECORDED,
        source_dataset=f"LEGACY_V1:{v1_study_id}", execution_mode="synthetic",
        lfc_shrinkage="unknown" if layer_id == "rna" else None,
        provenance=provenance)
    return LayerBundle(meta, lfc, padj, md)


def migrate_v1_to_v2(src: Path, dest_outdir: Path, *, assert_protein_level: bool,
                     provenance_note: str, organism: str) -> Path:
    """Write a NEW schema-2.0 study ``dest_outdir/<study_id>`` from the v1 study at ``src``.

    ``organism`` is required: v1 studies recorded none, so the curator must state it.
    """
    if not isinstance(organism, str) or not organism.strip():
        raise ValueError("organism is required (v1 studies recorded none; no default)")
    src = Path(src)
    dest_outdir = Path(dest_outdir)
    src_r, dest_r = src.resolve(), dest_outdir.resolve()
    if dest_r == src_r or src_r in dest_r.parents:
        raise ValueError(f"destination {dest_outdir} is inside the v1 source study {src}; "
                         "v1 studies are read-only")
    study = read_v1_study(src)
    study_id = study.manifest.get("study_id")
    if not isinstance(study_id, str) or not study_id:
        raise ContractError("not a v1 study: study.json has no study_id")
    if (dest_outdir / study_id).exists():
        raise FileExistsError(f"Study already exists, refusing to overwrite: {dest_outdir / study_id}")
    if "ms" in study.layers and not assert_protein_level:
        raise ContractError("v1 'ms' layer has no recorded quantification level; converting it to the "
                            "protein layer requires an explicit assert_protein_level (--assert-protein-level)")

    digests = {p.relative_to(src).as_posix(): sha256_file(p)
               for p in sorted(src.rglob("*")) if p.is_file()}
    commit = _git_commit()
    bundles: dict[str, LayerBundle] = {}
    for name, (lfc, padj) in study.layers.items():
        provenance = {
            "generator": "legacy.migrate_v1_to_v2", "git_commit": commit, "note": provenance_note,
            "inputs": {k: v for k, v in digests.items() if k == "study.json" or k.startswith(f"{name}/")},
            "derived_from": {"schema_version": "1", "path": str(src_r), "files": digests},
        }
        bundles[name] = _convert_layer(name, lfc, padj, study_id, provenance, organism,
                                       f"{name}/logFC_matrix.csv")

    with tempfile.TemporaryDirectory() as tmp:
        dirs: dict[str, Path] = {}
        for name, bundle in bundles.items():
            layer_id = V1_LAYERS[name]
            dirs[layer_id] = Path(tmp) / layer_id
            write_bundle(bundle, dirs[layer_id] / "legacy")
        from apps.api.scripts.ingest_study import prepare_study_dir
        return prepare_study_dir(study_id, dest_outdir, protein_dir=dirs.get("protein"),
                                 rna_dir=dirs.get("rna"))


def main(argv: list[str] | None = None) -> Path:
    ap = argparse.ArgumentParser(description="Convert a legacy v1 (ms/rna) study into a NEW schema-2.0 "
                                             "study (ms -> protein only; never creates phospho)")
    ap.add_argument("--src", required=True, help="v1 study directory (read-only)")
    ap.add_argument("--outdir", required=True, help="parent directory for the new v2 study")
    ap.add_argument("--assert-protein-level", dest="assert_protein_level", action="store_true",
                    help="assert the v1 'ms' data is protein-level quantification")
    ap.add_argument("--note", required=True, help="provenance note recorded in each layer")
    ap.add_argument("--organism", required=True, help="organism of the v1 study (required; v1 recorded none)")
    a = ap.parse_args(argv)
    return migrate_v1_to_v2(Path(a.src), Path(a.outdir), assert_protein_level=a.assert_protein_level,
                            provenance_note=a.note, organism=a.organism)


if __name__ == "__main__":
    try:
        print(main())
    except (ContractError, FileExistsError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)
