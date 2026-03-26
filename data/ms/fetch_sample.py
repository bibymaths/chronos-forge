#!/usr/bin/env python3
"""Fetch small phosphoproteomics sample data from PRIDE project PXD028735.

Downloads the first 4 raw files (2 timepoints × 2 replicates),
verifies SHA-1 checksums, and writes metadata CSVs for MSstats.
"""

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent
PROJECT_ACCESSION = "PXD028735"

# First 4 raw files expected from PXD028735 (2 timepoints × 2 replicates)
EXPECTED_FILES = [
    "file1.raw",
    "file2.raw",
    "file3.raw",
    "file4.raw",
]

# Annotation rows matching each raw file to experimental design
ANNOTATION_ROWS = [
    {"Raw.file": "file1.raw", "Experiment": "Phospho", "Condition": "TNF_T0",
     "BioReplicate": "1", "Run": "1"},
    {"Raw.file": "file2.raw", "Experiment": "Phospho", "Condition": "TNF_T0",
     "BioReplicate": "2", "Run": "2"},
    {"Raw.file": "file3.raw", "Experiment": "Phospho", "Condition": "TNF_T60",
     "BioReplicate": "1", "Run": "3"},
    {"Raw.file": "file4.raw", "Experiment": "Phospho", "Condition": "TNF_T60",
     "BioReplicate": "2", "Run": "4"},
]

CONTRASTS = [
    {"Name": "T60_vs_T0", "Numerator": "TNF_T60", "Denominator": "TNF_T0"},
]


def sha1_file(filepath: Path) -> str:
    """Compute SHA-1 hex digest for a file."""
    h = hashlib.sha1()
    with open(filepath, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_files() -> dict[str, str]:
    """Download first 4 raw files from PRIDE and return {filename: sha1}."""
    try:
        from pridepy.files import Files
    except ImportError:
        sys.exit(
            "pridepy is required.  Install with:  pip install pridepy"
        )

    api = Files()
    all_files = api.get_all_files_from_project(PROJECT_ACCESSION)

    # Keep only .raw files and index them by filename for deterministic lookup
    raw_files = [f for f in all_files if f.get("fileName", "").endswith(".raw")]
    raw_files_by_name = {f.get("fileName", ""): f for f in raw_files}

    # Sort alphabetically for a stable ordering, then take the first 4.
    # For PXD028735 (TNF time series) alphabetical sort maps to:
    #   T0_rep1, T0_rep2, T60_rep1, T60_rep2 — consistent with ANNOTATION_ROWS.
    selected_remote_names = sorted(raw_files_by_name)[:4]

    if len(selected_remote_names) < 4:
        sys.exit(
            f"Expected at least 4 .raw files in {PROJECT_ACCESSION}, "
            f"found {len(selected_remote_names)}"
        )

    checksums: dict[str, str] = {}
    for local_name, remote_name in zip(EXPECTED_FILES, selected_remote_names):
        entry = raw_files_by_name[remote_name]
        local_path = DATA_DIR / local_name

        # Download via PRIDE FTP/HTTP link
        download_url = entry.get("value", entry.get("publicFileLocation", ""))
        print(f"Downloading {remote_name} → {local_path} ...")
        api.download_file(download_url, str(DATA_DIR), remote_name)

        # Rename to canonical name
        downloaded = DATA_DIR / remote_name
        if downloaded.exists() and downloaded != local_path:
            downloaded.rename(local_path)

        # Verify checksum — fail fast if PRIDE provides no checksum
        expected_sha1 = entry.get("checksum")
        if not expected_sha1:
            sys.exit(
                f"No checksum provided by PRIDE for {remote_name}; "
                "cannot verify file integrity."
            )
        actual_sha1 = sha1_file(local_path)
        if actual_sha1 != expected_sha1:
            sys.exit(
                f"Checksum mismatch for {local_name}: "
                f"expected {expected_sha1}, got {actual_sha1}"
            )
        checksums[local_name] = actual_sha1

    return checksums


def write_checksums(checksums: dict[str, str]) -> None:
    """Save checksums.json."""
    path = DATA_DIR / "checksums.json"
    with open(path, "w") as fh:
        json.dump(checksums, fh, indent=2)
    print(f"Wrote {path}")


def write_annotation() -> None:
    """Save annotation.csv for MSstats."""
    path = DATA_DIR / "annotation.csv"
    fieldnames = ["Raw.file", "Experiment", "Condition", "BioReplicate", "Run"]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(ANNOTATION_ROWS)
    print(f"Wrote {path}")


def write_contrasts() -> None:
    """Save contrasts.csv for MSstats."""
    path = DATA_DIR / "contrasts.csv"
    fieldnames = ["Name", "Numerator", "Denominator"]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(CONTRASTS)
    print(f"Wrote {path}")


def main() -> None:
    os.makedirs(DATA_DIR, exist_ok=True)
    checksums = fetch_files()
    write_checksums(checksums)
    write_annotation()
    write_contrasts()
    print("Phase 1A complete — MS sample data fetched and validated.")


if __name__ == "__main__":
    main()
