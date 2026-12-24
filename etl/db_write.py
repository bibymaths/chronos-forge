#!/usr/bin/env python3
"""
Phase 5 (pipeline step) - Upload time-series matrices to the ChronosForge database.

Reads a pair of logFC / padj matrices produced by clean_to_timeseries.py and
uploads them to the REST API (or writes them to a local study directory when
API_BASE_URL is not set).

Usage
-----
    python3 etl/db_write.py \
        --lfc_matrix  results/clean/protein/protein_logFC_matrix.csv \
        --padj_matrix results/clean/protein/protein_padj_matrix.csv \
        [--layer_json ... --feature_metadata ...]   # default: sibling bundle files \
        --study_id    STUDY001 \
        --layer       protein \
        --organism    "Homo sapiens"

Environment variables
---------------------
API_BASE_URL   Base URL of the REST API (e.g. http://localhost:8000).
               When unset the script falls back to writing a local study dir.
API_TOKEN      Bearer token for API authentication.
               Required when API_BASE_URL is set.
CHRONOSFORGE_LEGACY_UPLOAD
               Must be "1" for the HTTP upload to run. The upload posts to
               ``POST /api/v1/studies/{id}/layers/{layer}``, which chronosptm
               does not have (its backend defines GET routes only; checked at
               chronosptm e60d13a, see docs/checked.md). Without the opt-in,
               setting API_BASE_URL is an error.

Scientific note: the matrices this script uploads come from
``clean_to_timeseries.py``, which takes group comparisons (replicates already
collapsed by MSstats or DESeq2) and inserts a baseline column with logFC 0 and
padj 1 that was not measured. They are not raw observations and are not what
ptmcurve or PhosKinTime need.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:  # allow `python etl/db_write.py`
    sys.path.insert(0, str(ROOT))

import pandas as pd  # noqa: E402

from apps.api.contracts.bundle import (  # noqa: E402
    LayerBundle,
    bundle_paths_for,
    read_bundle,
    write_layer_dir,
)
from apps.api.contracts.layers import LAYER_IDS, LAYER_SCHEMA_VERSION, ContractError  # noqa: E402


def _nan_to_none(df: pd.DataFrame) -> list[list[float | None]]:
    """Row-major floats; NaN -> None (the only NaN coercion allowed)."""
    return [[None if pd.isna(v) else float(v) for v in row] for row in df.to_numpy(dtype=float)]


def build_layer_payload(bundle: LayerBundle, study_id: str) -> dict:
    """The single HTTP body for a layer; local output is the same contract on disk."""
    meta = bundle.meta
    md = bundle.feature_md.reset_index().astype(str)
    payload = {
        "schema_version": LAYER_SCHEMA_VERSION,
        "study_id": study_id,
        "layer": meta.layer_id,
        "layer_meta": meta.to_dict(),
        "features": [str(f) for f in bundle.lfc.index],
        "timepoints": list(meta.timepoints),
        "logFC": _nan_to_none(bundle.lfc),
        "padj": _nan_to_none(bundle.padj),
        "feature_metadata": md.to_dict(orient="records"),
    }
    json.dumps(payload, allow_nan=False)  # fail loudly on any stray NaN/Inf
    return payload


def _post_to_api(payload: dict, api_base_url: str, api_token: str) -> None:
    """Upload a layer payload to the REST API."""
    import requests  # type: ignore[import]

    study_id, layer = payload["study_id"], payload["layer"]
    url = f"{api_base_url.rstrip('/')}/api/v1/studies/{study_id}/layers/{layer}"
    resp = requests.post(
        url,
        data=json.dumps(payload, allow_nan=False),
        headers={"Authorization": f"Bearer {api_token}", "Content-Type": "application/json"},
        timeout=60,
    )
    if resp.status_code not in (200, 201):
        raise RuntimeError(f"API upload failed [{resp.status_code}]: {resp.text}")
    print(f"Uploaded layer '{layer}' for study '{study_id}' -> {url}")


def _write_local(bundle: LayerBundle, study_id: str, outdir: Path) -> Path:
    """Write a new schema-2.0 layer directory; refuses to touch an existing one."""
    layer_dir = Path(outdir) / study_id / bundle.meta.layer_id
    write_layer_dir(bundle, layer_dir)
    print(f"Written layer '{bundle.meta.layer_id}' for study '{study_id}' -> {layer_dir}")
    return layer_dir


# -- CLI ---------------------------------------------------------------


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Upload a validated layer bundle to the ChronosForge database"
    )
    parser.add_argument("--lfc_matrix", required=True, help="Path to *_logFC_matrix.csv")
    parser.add_argument("--padj_matrix", required=True, help="Path to *_padj_matrix.csv")
    parser.add_argument("--layer_json", default=None,
                        help="Path to *_layer.json (default: sibling of --lfc_matrix)")
    parser.add_argument("--feature_metadata", default=None,
                        help="Path to *_feature_metadata.tsv (default: sibling of --lfc_matrix)")
    parser.add_argument("--study_id", required=True, help="Study identifier (e.g. STUDY001)")
    parser.add_argument("--layer", required=True, choices=list(LAYER_IDS),
                        help="Data layer type; must equal layer_id in layer.json")
    parser.add_argument("--organism", default=None,
                        help="Optional; must equal organism in layer.json if given")
    parser.add_argument("--outdir", default="studies",
                        help="Local output directory when API_BASE_URL is not set "
                             "(default: studies)")
    args = parser.parse_args(argv)

    lfc_path = Path(args.lfc_matrix)
    # Sibling defaults are derived only when a sidecar path is not given (the
    # derivation requires the canonical *_logFC_matrix.csv name).
    defaults = (bundle_paths_for(lfc_path)
                if args.feature_metadata is None or args.layer_json is None else {})
    paths = {
        "lfc": lfc_path,
        "padj": Path(args.padj_matrix),
        "feature_md": Path(args.feature_metadata) if args.feature_metadata else defaults["feature_md"],
        "meta": Path(args.layer_json) if args.layer_json else defaults["meta"],
    }
    for key, p in paths.items():
        if not p.is_file():
            raise FileNotFoundError(f"missing bundle file ({key}): {p}")

    bundle = read_bundle(paths)
    if args.layer != bundle.meta.layer_id:
        raise ContractError(
            f"--layer {args.layer!r} does not match layer_id {bundle.meta.layer_id!r} "
            f"in {paths['meta'].name}"
        )
    if args.organism is not None and args.organism != bundle.meta.organism:
        raise ContractError(
            f"--organism {args.organism!r} does not match organism "
            f"{bundle.meta.organism!r} in {paths['meta'].name}"
        )

    api_base_url = os.environ.get("API_BASE_URL", "")
    api_token = os.environ.get("API_TOKEN", "")

    if api_base_url:
        if os.environ.get("CHRONOSFORGE_LEGACY_UPLOAD", "") != "1":
            sys.exit(
                "Error: API_BASE_URL is set, but the upload endpoint "
                "POST /api/v1/studies/{id}/layers/{layer} does not exist in chronosptm.\n"
                "Unset API_BASE_URL to write a local layer directory, or set "
                "CHRONOSFORGE_LEGACY_UPLOAD=1 if you run a server that implements it."
            )
        if not api_token:
            sys.exit(
                "Error: API_BASE_URL is set but API_TOKEN is missing.\n"
                "Please set the API_TOKEN environment variable with a valid bearer token."
            )
        _post_to_api(build_layer_payload(bundle, args.study_id), api_base_url, api_token)
    else:
        _write_local(bundle, args.study_id, Path(args.outdir))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileExistsError, FileNotFoundError) as exc:  # ContractError is a ValueError
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)
