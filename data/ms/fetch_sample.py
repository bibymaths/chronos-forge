#!/usr/bin/env python3
"""Fetch small phosphoproteomics sample data from PRIDE project PXD028735.

Downloads the first 4 raw files (2 timepoints × 2 replicates),
verifies SHA-1 checksums, and writes metadata CSVs for MSstats.
"""

import csv
import argparse
import hashlib
import json
import os
import sys
from json import JSONDecodeError
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import urlopen

import requests

DATA_DIR = Path(__file__).resolve().parent
DEFAULT_PROJECT_ACCESSION = os.environ.get("PRIDE_PROJECT_ACCESSION", "PXD028735")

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


def _extract_sha1(entry: dict) -> str | None:
    """Best-effort extraction of SHA-1 checksum from PRIDE file metadata."""
    checksum = entry.get("checksum")
    if isinstance(checksum, str) and checksum:
        return checksum.lower()

    if isinstance(checksum, dict):
        value = checksum.get("value") or checksum.get("checksum")
        method = str(checksum.get("checksumMethod") or checksum.get("type") or "").upper()
        if isinstance(value, str) and value and ("SHA1" in method or method == ""):
            return value.lower()

    for key in ("sha1", "sha1Checksum", "fileChecksum", "checksumValue"):
        value = entry.get(key)
        if isinstance(value, str) and value:
            return value.lower()

    checksums = entry.get("checksums")
    if isinstance(checksums, list):
        for item in checksums:
            if not isinstance(item, dict):
                continue
            value = item.get("value") or item.get("checksum")
            method = str(item.get("checksumMethod") or item.get("type") or "").upper()
            if isinstance(value, str) and value and "SHA1" in method:
                return value.lower()

    return None


def _load_files_client():
    """Load pridepy Files class with compatibility across pridepy layouts."""
    try:
        from pridepy.files.files import Files

        return Files
    except ImportError:
        try:
            from pridepy.files import Files

            return Files
        except ImportError:
            return None


def _fetch_raw_metadata(project_accession: str, files_cls) -> list[dict]:
    """Return raw-file metadata, preferring pridepy then falling back to PRIDE v3 API."""
    if files_cls is not None:
        try:
            api = files_cls()
            payload = api.get_all_raw_file_list(project_accession)
            if isinstance(payload, list) and payload:
                return payload
        except (JSONDecodeError, requests.RequestException, ValueError):
            # Fallback below if pridepy endpoint returns empty/non-JSON payloads.
            pass

    url = f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{project_accession}/files"
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    payload = response.json()
    if not isinstance(payload, list):
        raise ValueError("Unexpected PRIDE file metadata response format.")
    return payload


def _pick_download_url(entry: dict) -> str | None:
    """Extract a public download URL from PRIDE file metadata."""
    locations = entry.get("publicFileLocations")
    if not isinstance(locations, list):
        return None

    for location in locations:
        if not isinstance(location, dict):
            continue
        value = location.get("value")
        if isinstance(value, str) and value and urlparse(value).scheme in {"http", "https"}:
            return value

    for location in locations:
        if not isinstance(location, dict):
            continue
        value = location.get("value")
        if isinstance(value, str) and value:
            return value

    return None


def _download_file(entry: dict, destination: Path, files_cls, project_accession: str) -> None:
    """Download one file using pridepy when available, or HTTP streaming fallback."""
    remote_name = entry.get("fileName", "")
    if files_cls is not None and remote_name:
        try:
            files_cls.download_files(
                [entry],
                project_accession,
                str(DATA_DIR),
                skip_if_downloaded_already=False,
                protocol="ftp",
                aspera_maximum_bandwidth="100M",
                checksum_check=False,
            )
        except Exception:
            # Fallback to direct URL streaming when pridepy transport fails.
            pass

        downloaded = DATA_DIR / remote_name
        if downloaded.exists() and downloaded != destination:
            downloaded.rename(destination)
        if destination.exists():
            return

    url = _pick_download_url(entry)
    if not url:
        raise RuntimeError(f"No public download URL found for {remote_name or 'unknown file'}")

    scheme = urlparse(url).scheme.lower()
    if scheme in {"http", "https"}:
        with requests.get(url, stream=True, timeout=600) as response:
            response.raise_for_status()
            with open(destination, "wb") as fh:
                for chunk in response.iter_content(chunk_size=1 << 20):
                    if chunk:
                        fh.write(chunk)
        return

    with urlopen(url, timeout=600) as response, open(destination, "wb") as fh:
        while True:
            chunk = response.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)


def fetch_files(project_accession: str) -> dict[str, str]:
    """Download first 4 raw files from PRIDE and return {filename: sha1}."""
    files_cls = _load_files_client()
    all_files = _fetch_raw_metadata(project_accession, files_cls)

    # Keep only .raw files and index them by filename for deterministic lookup
    raw_files = [f for f in all_files if f.get("fileName", "").lower().endswith(".raw")]
    raw_files_by_name = {f.get("fileName", ""): f for f in raw_files if f.get("fileName")}

    # Sort alphabetically for a stable ordering, then take the first 4.
    # For PXD028735 (TNF time series) alphabetical sort maps to:
    #   T0_rep1, T0_rep2, T60_rep1, T60_rep2 — consistent with ANNOTATION_ROWS.
    selected_remote_names = sorted(raw_files_by_name)[:4]

    if len(selected_remote_names) < 4:
        sys.exit(
            f"Expected at least 4 .raw files in {project_accession}, "
            f"found {len(selected_remote_names)}"
        )

    checksums: dict[str, str] = {}
    for local_name, remote_name in zip(EXPECTED_FILES, selected_remote_names):
        entry = raw_files_by_name[remote_name]
        local_path = DATA_DIR / local_name

        print(f"Downloading {remote_name} -> {local_path} ...")
        _download_file(entry, local_path, files_cls, project_accession)

        expected_sha1 = _extract_sha1(entry)
        actual_sha1 = sha1_file(local_path).lower()
        if expected_sha1 and actual_sha1 != expected_sha1:
            sys.exit(
                f"Checksum mismatch for {local_name}: "
                f"expected {expected_sha1}, got {actual_sha1}"
            )
        if not expected_sha1:
            print(
                f"WARNING: No SHA-1 metadata for {remote_name}; "
                "recording local checksum without remote validation."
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-accession", default=DEFAULT_PROJECT_ACCESSION)
    args = parser.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    checksums = fetch_files(args.project_accession)
    write_checksums(checksums)
    write_annotation()
    write_contrasts()
    print("Phase 1A complete - MS sample data fetched and validated.")


if __name__ == "__main__":
    main()
