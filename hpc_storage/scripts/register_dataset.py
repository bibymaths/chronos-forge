#!/usr/bin/env python3
"""
register_dataset.py
~~~~~~~~~~~~~~~~~~~
Append a new dataset entry to metadata/dataset_registry.csv.
Validates the dataset does not already exist before appending.

Usage
-----
    python register_dataset.py \\
        --dataset-id DATASET003 \\
        --project-id PROJECT001 \\
        --sample-id HeLa_T12h_rep1 \\
        --condition T12h \\
        --replicate 1 \\
        --raw-file raw_archive/PROJECT001/DATASET003/20240316_HeLa_T12h_rep1.raw \\
        --batch BATCH001 \\
        --instrument Orbitrap_Exploris_480 \\
        --registry metadata/dataset_registry.csv

    # Dry-run: print the row that would be appended without writing
    python register_dataset.py ... --dry-run
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

# ── Naming validation ────────────────────────────────────────────────────────

_ID_RE = re.compile(r"^[A-Z][A-Z0-9_]{2,31}$")


def _validate_id(name: str, value: str) -> None:
    if not _ID_RE.match(value):
        raise ValueError(
            f"{name} '{value}' is invalid. "
            "Must match ^[A-Z][A-Z0-9_]{{2,31}}$ (e.g. DATASET001)."
        )


# ── Registry helpers ──────────────────────────────────────────────────────────

REGISTRY_FIELDS = [
    "dataset_id",
    "project_id",
    "sample_id",
    "condition",
    "replicate",
    "raw_file_path",
    "acquisition_batch",
    "instrument",
    "processing_status",
    "analysis_id",
    "pipeline_version",
    "result_path",
    "last_updated",
]


def _read_registry(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def _write_registry(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=REGISTRY_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def _dataset_exists(rows: list[dict], dataset_id: str, sample_id: str) -> bool:
    return any(
        r.get("dataset_id") == dataset_id and r.get("sample_id") == sample_id
        for r in rows
    )


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Register a new dataset entry in the metadata registry.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--dataset-id", required=True)
    parser.add_argument("--project-id", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--condition", required=True, help="Experimental condition (e.g. T0)")
    parser.add_argument("--replicate", required=True, type=int, help="Replicate number")
    parser.add_argument(
        "--raw-file",
        required=True,
        help="Path to the raw file (relative to hpc_storage root)",
    )
    parser.add_argument("--batch", default="", help="Acquisition batch ID")
    parser.add_argument("--instrument", default="", help="Instrument model")
    parser.add_argument(
        "--registry",
        default="metadata/dataset_registry.csv",
        help="Path to dataset_registry.csv (default: metadata/dataset_registry.csv)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Print the row that would be appended without writing",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    try:
        _validate_id("--dataset-id", args.dataset_id)
        _validate_id("--project-id", args.project_id)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    registry_path = Path(args.registry)
    rows = _read_registry(registry_path)

    if _dataset_exists(rows, args.dataset_id, args.sample_id):
        print(
            f"ERROR: dataset_id='{args.dataset_id}' / sample_id='{args.sample_id}' "
            "already exists in the registry. Use a different ID or update the row manually.",
            file=sys.stderr,
        )
        return 1

    new_row: dict = {
        "dataset_id": args.dataset_id,
        "project_id": args.project_id,
        "sample_id": args.sample_id,
        "condition": args.condition,
        "replicate": str(args.replicate),
        "raw_file_path": args.raw_file,
        "acquisition_batch": args.batch,
        "instrument": args.instrument,
        "processing_status": "REGISTERED",
        "analysis_id": "",
        "pipeline_version": "",
        "result_path": "",
        "last_updated": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }

    if args.dry_run:
        print("[DRY-RUN] Would append the following row:")
        for k, v in new_row.items():
            print(f"  {k}: {v}")
        return 0

    rows.append(new_row)
    _write_registry(registry_path, rows)
    print(f"Registered dataset '{args.dataset_id}' / sample '{args.sample_id}' in {registry_path}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
