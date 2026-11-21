"""Validated read/write of a layer bundle (logFC, padj, feature metadata, layer.json)."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import pandas as pd

from .layers import ContractError, LayerMeta
from .validate import require_valid, validate_layer

BUNDLE_SUFFIXES = {
    "lfc": "_logFC_matrix.csv",
    "padj": "_padj_matrix.csv",
    "feature_md": "_feature_metadata.tsv",
    "meta": "_layer.json",
}
LAYER_DIR_FILES = {
    "lfc": "logFC_matrix.csv",
    "padj": "padj_matrix.csv",
    "feature_md": "feature_metadata.tsv",
    "meta": "layer.json",
}


@dataclass(frozen=True)
class LayerBundle:
    meta: LayerMeta
    lfc: pd.DataFrame
    padj: pd.DataFrame
    feature_md: pd.DataFrame


def _check(bundle: LayerBundle, context: str) -> None:
    require_valid(validate_layer(bundle.meta, bundle.lfc, bundle.padj, bundle.feature_md), context)


def _write_files(bundle: LayerBundle, paths: Mapping[str, Path]) -> None:
    bundle.lfc.to_csv(paths["lfc"], index_label="feature_id", na_rep="")
    bundle.padj.to_csv(paths["padj"], index_label="feature_id", na_rep="")
    bundle.feature_md.to_csv(paths["feature_md"], sep="\t", index_label="feature_id")
    text = json.dumps(bundle.meta.to_dict(), indent=2, allow_nan=False) + "\n"
    Path(paths["meta"]).write_text(text, encoding="utf-8")


def write_bundle(bundle: LayerBundle, out_prefix: Path) -> dict[str, Path]:
    """Validate, then write <prefix><suffix> files (existing intermediates may be overwritten)."""
    out_prefix = Path(out_prefix)
    _check(bundle, str(out_prefix))
    paths = {k: Path(f"{out_prefix}{s}") for k, s in BUNDLE_SUFFIXES.items()}
    paths["lfc"].parent.mkdir(parents=True, exist_ok=True)
    _write_files(bundle, paths)
    return paths


def write_layer_dir(bundle: LayerBundle, layer_dir: Path) -> None:
    """Validate, then write a new layer directory; never overwrites an existing one."""
    layer_dir = Path(layer_dir)
    _check(bundle, str(layer_dir))
    layer_dir.mkdir(parents=True, exist_ok=False)  # raises FileExistsError
    _write_files(bundle, {k: layer_dir / n for k, n in LAYER_DIR_FILES.items()})


def find_bundle(directory: Path) -> dict[str, Path]:
    directory = Path(directory)
    found: dict[str, Path] = {}
    for key, suffix in BUNDLE_SUFFIXES.items():
        matches = sorted(directory.glob(f"*{suffix}"))
        if not matches:
            raise FileNotFoundError(f"No *{suffix} file in {directory}")
        if len(matches) > 1:
            raise FileNotFoundError(
                f"Multiple *{suffix} files in {directory}: {[m.name for m in matches]}"
            )
        found[key] = matches[0]
    return found


def bundle_paths_for(lfc_path: Path) -> dict[str, Path]:
    lfc_path = Path(lfc_path)
    suffix = BUNDLE_SUFFIXES["lfc"]
    if not lfc_path.name.endswith(suffix):
        raise ValueError(f"{lfc_path.name} does not end with {suffix}")
    prefix = str(lfc_path)[: -len(suffix)]
    return {k: Path(f"{prefix}{s}") for k, s in BUNDLE_SUFFIXES.items()}


def _read_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0, dtype={0: str}, keep_default_na=True)
    df.index = df.index.astype(str)
    df.index.name = "feature_id"
    return df


def read_bundle(paths: Mapping[str, Path]) -> LayerBundle:
    meta = LayerMeta.from_dict(json.loads(Path(paths["meta"]).read_text(encoding="utf-8")))
    md = pd.read_csv(paths["feature_md"], sep="\t", dtype=str, keep_default_na=False, index_col=0)
    md.index = md.index.astype(str)
    md.index.name = "feature_id"
    bundle = LayerBundle(meta, _read_matrix(Path(paths["lfc"])), _read_matrix(Path(paths["padj"])), md)
    _check(bundle, str(paths["meta"]))
    return bundle


def read_layer_dir(layer_dir: Path) -> LayerBundle:
    layer_dir = Path(layer_dir)
    return read_bundle({k: layer_dir / n for k, n in LAYER_DIR_FILES.items()})


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
