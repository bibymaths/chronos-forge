#!/usr/bin/env python3
"""
generate_manifest.py
~~~~~~~~~~~~~~~~~~~~
Compute SHA-256 checksums for all files in an analysis output directory,
write a machine-readable run_manifest.json, and produce a checksums.sha256
file suitable for verification with `sha256sum --check`.

Usage
-----
    python generate_manifest.py \\
        --analysis-dir results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

    # Write manifest to a specific location
    python generate_manifest.py \\
        --analysis-dir results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0 \\
        --output manifests/PROJECT001/DATASET001_ANALYSIS001_v1.0.0_manifest.json

    # Skip specific sub-directories (e.g. avoid re-hashing everything during dev)
    python generate_manifest.py \\
        --analysis-dir results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0 \\
        --exclude-dir .git
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

# Files that are always excluded from manifests (self-referential)
_ALWAYS_EXCLUDE = {"checksums.sha256", "run_manifest.json"}

# ── Checksum helpers ──────────────────────────────────────────────────────────

def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    """Compute SHA-256 of a file in streaming chunks."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


# ── Category mapping ──────────────────────────────────────────────────────────

_CATEGORY_MAP = {
    "qc": "qc",
    "summaries": "summaries",
    "tables": "tables",
    "figures": "figures",
    "exports": "exports",
    "search": "search",
    "quant": "quant",
    "reports": "reports",
}


def _categorize(rel_path: Path) -> str:
    first_part = rel_path.parts[0] if rel_path.parts else ""
    return _CATEGORY_MAP.get(first_part, "metadata")


# ── Manifest generation ───────────────────────────────────────────────────────

def generate_manifest(
    analysis_dir: Path,
    exclude_dirs: set[str],
) -> tuple[dict, list[tuple[str, str]]]:
    """Walk analysis_dir, compute checksums, return manifest dict and checksum list."""
    files_info = []
    checksum_entries = []  # (sha256, relative_path) pairs
    total_bytes = 0

    for fpath in sorted(analysis_dir.rglob("*")):
        if not fpath.is_file():
            continue
        rel = fpath.relative_to(analysis_dir)
        # Skip excluded directories (match against relative path components only)
        if any(part in exclude_dirs for part in rel.parts):
            continue
        # Skip .gitkeep placeholders
        if fpath.name == ".gitkeep":
            continue
        if rel.name in _ALWAYS_EXCLUDE:
            continue

        print(f"  Hashing: {rel}")
        digest = sha256_file(fpath)
        size = fpath.stat().st_size
        total_bytes += size

        files_info.append(
            {
                "path": str(rel),
                "size_bytes": size,
                "sha256": digest,
                "category": _categorize(rel),
            }
        )
        checksum_entries.append((digest, str(rel)))

    # Infer identifiers from directory path
    parts = analysis_dir.resolve().parts
    try:
        results_idx = next(i for i, p in enumerate(parts) if p == "results")
        tail = parts[results_idx + 1:]
        project = tail[0] if len(tail) > 0 else "UNKNOWN"
        dataset = tail[1] if len(tail) > 1 else "UNKNOWN"
        analysis = tail[2] if len(tail) > 2 else "UNKNOWN"
        version = tail[3] if len(tail) > 3 else "UNKNOWN"
    except StopIteration:
        project = dataset = analysis = version = "UNKNOWN"

    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest = {
        "schema_version": "1.0",
        "manifest_generated_at": ts,
        "project_id": project,
        "dataset_id": dataset,
        "analysis_id": analysis,
        "pipeline_version": version,
        "analysis_directory": str(analysis_dir),
        "total_files": len(files_info),
        "total_size_bytes": total_bytes,
        "files": files_info,
    }
    return manifest, checksum_entries


def write_checksums_file(path: Path, checksum_entries: list[tuple[str, str]]) -> None:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = [
        f"# SHA-256 checksums for {path.parent}",
        f"# Generated: {ts}",
        "# Format: <sha256>  <relative-path>",
        "# Verify with: sha256sum --check checksums.sha256",
        "",
    ]
    for digest, rel in checksum_entries:
        lines.append(f"{digest}  {rel}")
    path.write_text("\n".join(lines) + "\n")


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate SHA-256 checksums and run_manifest.json for an analysis directory.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--analysis-dir",
        required=True,
        help="Path to the analysis version directory "
             "(e.g. results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0)",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Optional path for an additional copy of the manifest JSON. "
             "The manifest is always written to <analysis-dir>/run_manifest.json. "
             "Use this to also save a copy in manifests/<project>/ if desired.",
    )
    parser.add_argument(
        "--exclude-dir",
        action="append",
        default=[],
        dest="exclude_dirs",
        help="Sub-directory name(s) to exclude from hashing. May be repeated.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    analysis_dir = Path(args.analysis_dir).resolve()
    if not analysis_dir.is_dir():
        print(f"ERROR: '{analysis_dir}' is not a directory.", file=sys.stderr)
        return 1

    exclude_dirs = set(args.exclude_dirs)
    print(f"Generating manifest for: {analysis_dir}")

    manifest, checksum_entries = generate_manifest(analysis_dir, exclude_dirs)

    # Write run_manifest.json inside the analysis directory
    in_place = analysis_dir / "run_manifest.json"
    in_place.write_text(json.dumps(manifest, indent=2))
    print(f"Wrote: {in_place}")

    # Also write to the --output path if specified
    if args.output:
        out = Path(args.output)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(manifest, indent=2))
        print(f"Wrote: {out}")

    # Write checksums.sha256 inside the analysis directory
    chk_file = analysis_dir / "checksums.sha256"
    write_checksums_file(chk_file, checksum_entries)
    print(f"Wrote: {chk_file}")

    print(
        f"\nManifest complete: {manifest['total_files']} files, "
        f"{manifest['total_size_bytes']:,} bytes."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
