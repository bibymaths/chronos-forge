#!/usr/bin/env python3
"""
Phase 5 (pipeline step) — Upload time-series matrices to the ChronosForge database.

Reads a pair of logFC / padj matrices produced by clean_to_timeseries.py and
uploads them to the REST API (or writes them to a local study directory when
API_BASE_URL is not set).

Usage
-----
    python3 etl/db_write.py \
        --lfc_matrix  results/clean/ms_protein_logFC_matrix.csv \
        --padj_matrix results/clean/ms_protein_padj_matrix.csv \
        --study_id    PXD028735 \
        --layer       protein \
        --organism    "Homo sapiens"

Environment variables
---------------------
API_BASE_URL   Base URL of the REST API (e.g. http://localhost:8000).
               When unset the script falls back to writing a local study dir.
API_TOKEN      Bearer token for API authentication.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import pandas as pd


# ── Validation helpers ────────────────────────────────────────────────


def _load_and_validate(path: Path, expected_prefix: str) -> pd.DataFrame:
    """Load a matrix CSV and validate its basic structure."""
    if not path.is_file():
        raise FileNotFoundError(f"Matrix file not found: {path}")
    df = pd.read_csv(path, index_col=0)
    if df.empty:
        raise ValueError(f"Matrix is empty: {path}")
    if df.index.name != "feature_id":
        raise ValueError(
            f"Expected index column named 'feature_id', got '{df.index.name}' in {path}"
        )
    bad = [c for c in df.columns if not c.startswith(expected_prefix)]
    if bad:
        raise ValueError(
            f"Unexpected columns {bad} in {path}; expected prefix '{expected_prefix}'"
        )
    if df.index.duplicated().any():
        raise ValueError(f"Duplicate feature_ids in {path}")
    return df


# ── Upload / write functions ──────────────────────────────────────────


def _post_to_api(
    lfc: pd.DataFrame,
    padj: pd.DataFrame,
    study_id: str,
    layer: str,
    organism: str,
    api_base_url: str,
    api_token: str,
) -> None:
    """Upload matrices to the REST API."""
    import requests  # type: ignore[import]

    headers = {"Authorization": f"Bearer {api_token}"}
    url = f"{api_base_url.rstrip('/')}/api/v1/studies/{study_id}/layers/{layer}"

    payload = {
        "study_id": study_id,
        "layer": layer,
        "organism": organism,
        "features": lfc.index.tolist(),
        "timepoints": [c.replace("logFC_", "") for c in lfc.columns],
        "logFC": lfc.values.tolist(),
        "padj": padj.values.tolist(),
    }

    resp = requests.post(url, json=payload, headers=headers, timeout=60)
    if resp.status_code not in (200, 201):
        raise RuntimeError(
            f"API upload failed [{resp.status_code}]: {resp.text}"
        )
    print(f"Uploaded layer '{layer}' for study '{study_id}' → {url}")


def _write_local(
    lfc: pd.DataFrame,
    padj: pd.DataFrame,
    study_id: str,
    layer: str,
    organism: str,
    outdir: Path,
) -> Path:
    """Write matrices to a local study directory (fallback when no API)."""
    layer_dir = outdir / study_id / layer
    layer_dir.mkdir(parents=True, exist_ok=True)

    lfc.to_csv(layer_dir / "logFC_matrix.csv")
    padj.to_csv(layer_dir / "padj_matrix.csv")

    meta_path = layer_dir / "meta.json"
    meta_path.write_text(
        json.dumps(
            {
                "study_id": study_id,
                "layer": layer,
                "organism": organism,
                "features": int(len(lfc)),
                "timepoints": [c.replace("logFC_", "") for c in lfc.columns],
            },
            indent=2,
        )
        + "\n"
    )
    print(f"Written layer '{layer}' for study '{study_id}' → {layer_dir}")
    return layer_dir


# ── CLI ───────────────────────────────────────────────────────────────


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Upload logFC/padj matrices to the ChronosForge database"
    )
    parser.add_argument("--lfc_matrix", required=True,
                        help="Path to *_logFC_matrix.csv")
    parser.add_argument("--padj_matrix", required=True,
                        help="Path to *_padj_matrix.csv")
    parser.add_argument("--study_id", required=True,
                        help="Study identifier (e.g. PXD028735)")
    parser.add_argument("--layer", required=True,
                        choices=["protein", "phospho", "rna"],
                        help="Data layer type")
    parser.add_argument("--organism", default="Homo sapiens",
                        help="Organism name (default: Homo sapiens)")
    parser.add_argument("--outdir", default="studies",
                        help="Local output directory when API_BASE_URL is not set "
                             "(default: studies)")
    args = parser.parse_args(argv)

    lfc_path = Path(args.lfc_matrix)
    padj_path = Path(args.padj_matrix)

    lfc = _load_and_validate(lfc_path, "logFC_")
    padj = _load_and_validate(padj_path, "padj_")

    # Sanity-check alignment between the two matrices
    if not lfc.index.equals(padj.index):
        raise ValueError(
            f"Feature index mismatch between {lfc_path.name} and {padj_path.name}"
        )
    lfc_tp = [c.replace("logFC_", "") for c in lfc.columns]
    padj_tp = [c.replace("padj_", "") for c in padj.columns]
    if lfc_tp != padj_tp:
        raise ValueError(
            f"Timepoint column mismatch between {lfc_path.name} and {padj_path.name}"
        )

    api_base_url = os.environ.get("API_BASE_URL", "")
    api_token = os.environ.get("API_TOKEN", "")

    if api_base_url:
        _post_to_api(lfc, padj, args.study_id, args.layer, args.organism,
                     api_base_url, api_token)
    else:
        _write_local(lfc, padj, args.study_id, args.layer, args.organism,
                     Path(args.outdir))


if __name__ == "__main__":
    main()
