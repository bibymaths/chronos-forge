#!/usr/bin/env python3
"""
collect_provenance.py
~~~~~~~~~~~~~~~~~~~~~
Walk a project results directory tree and collect all provenance.yaml
files into a single project-level index (JSON).  Also updates
metadata/analysis_registry.csv with any newly discovered analyses.

Usage
-----
    python collect_provenance.py \\
        --project-dir results/PROJECT001 \\
        --output results/PROJECT001/project_index.json

    # Update analysis registry as well
    python collect_provenance.py \\
        --project-dir results/PROJECT001 \\
        --output results/PROJECT001/project_index.json \\
        --update-registry metadata/analysis_registry.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml  # PyYAML


# ── Registry helpers ──────────────────────────────────────────────────────────

ANALYSIS_FIELDS = [
    "analysis_id",
    "project_id",
    "dataset_id",
    "pipeline_version",
    "status",
    "result_path",
    "config_file",
    "provenance_file",
    "git_commit",
    "container_image",
    "execution_timestamp",
    "operator",
    "notes",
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
        writer = csv.DictWriter(fh, fieldnames=ANALYSIS_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _registry_key(row: dict) -> tuple:
    return (row.get("analysis_id", ""), row.get("project_id", ""), row.get("dataset_id", ""))


# ── Provenance collection ─────────────────────────────────────────────────────

def _load_provenance(prov_file: Path) -> dict | None:
    try:
        data = yaml.safe_load(prov_file.read_text())
    except (yaml.YAMLError, OSError) as exc:
        print(f"  WARNING: Could not parse {prov_file}: {exc}", file=sys.stderr)
        return None

    if not isinstance(data, dict):
        print(
            f"  WARNING: Skipping {prov_file}: provenance content must be a YAML mapping",
            file=sys.stderr,
        )
        return None

    return data


def collect_all_provenance(project_dir: Path) -> list[dict]:
    """Walk a project directory and collect all provenance.yaml records."""
    records = []
    for prov_file in sorted(project_dir.rglob("provenance.yaml")):
        data = _load_provenance(prov_file)
        if data is None:
            continue
        data["_provenance_file"] = str(prov_file)
        records.append(data)
        print(f"  Collected: {prov_file}")
    return records


def build_project_index(project_dir: Path, records: list[dict]) -> dict:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    project_id = project_dir.name

    return {
        "schema_version": "1.0",
        "index_generated_at": ts,
        "project_id": project_id,
        "total_analyses": len(records),
        "analyses": [
            {
                "project_id": r.get("project_id", ""),
                "dataset_id": r.get("dataset_id", ""),
                "analysis_id": r.get("analysis_id", ""),
                "pipeline_version": r.get("pipeline_version", ""),
                "status": r.get("status", ""),
                "execution_timestamp": r.get("execution_timestamp", ""),
                "operator": r.get("operator", ""),
                "git_commit": r.get("git_commit", ""),
                "container_image": r.get("software", {}).get("container_image", "")
                if isinstance(r.get("software"), dict)
                else "",
                "output_directory": r.get("output_directory", ""),
                "provenance_file": r.get("_provenance_file", ""),
            }
            for r in records
        ],
    }


def update_analysis_registry(registry_path: Path, records: list[dict]) -> None:
    existing = _read_registry(registry_path)
    existing_keys = {_registry_key(r) for r in existing}
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    added = 0
    for r in records:
        key = (
            r.get("analysis_id", ""),
            r.get("project_id", ""),
            r.get("dataset_id", ""),
        )
        if key not in existing_keys:
            new_row = {
                "analysis_id": r.get("analysis_id", ""),
                "project_id": r.get("project_id", ""),
                "dataset_id": r.get("dataset_id", ""),
                "pipeline_version": r.get("pipeline_version", ""),
                "status": r.get("status", ""),
                "result_path": r.get("output_directory", ""),
                "config_file": r.get("inputs", {}).get("config_file", "")
                if isinstance(r.get("inputs"), dict)
                else "",
                "provenance_file": r.get("_provenance_file", ""),
                "git_commit": r.get("git_commit", ""),
                "container_image": r.get("software", {}).get("container_image", "")
                if isinstance(r.get("software"), dict)
                else "",
                "execution_timestamp": r.get("execution_timestamp", ""),
                "operator": r.get("operator", ""),
                "notes": r.get("notes", ""),
                "last_updated": ts,
            }
            existing.append(new_row)
            existing_keys.add(key)
            added += 1

    _write_registry(registry_path, existing)
    print(f"Updated {registry_path}: {added} new row(s) added.")


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Collect all provenance.yaml files into a project-level index.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--project-dir",
        required=True,
        help="Path to the project results directory (e.g. results/PROJECT001)",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Output path for project_index.json. "
             "Defaults to <project-dir>/project_index.json",
    )
    parser.add_argument(
        "--update-registry",
        default=None,
        help="Path to analysis_registry.csv to update with newly found analyses.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    project_dir = Path(args.project_dir).resolve()
    if not project_dir.is_dir():
        print(f"ERROR: '{project_dir}' is not a directory.", file=sys.stderr)
        return 1

    print(f"Collecting provenance from: {project_dir}")
    records = collect_all_provenance(project_dir)

    if not records:
        print("No provenance.yaml files found.", file=sys.stderr)
        return 1

    index = build_project_index(project_dir, records)
    output_path = Path(args.output) if args.output else project_dir / "project_index.json"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(index, indent=2))
    print(f"Wrote project index: {output_path} ({len(records)} analyses)")

    if args.update_registry:
        update_analysis_registry(Path(args.update_registry), records)

    return 0


if __name__ == "__main__":
    sys.exit(main())
