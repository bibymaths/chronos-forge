#!/usr/bin/env python3
"""
create_project_structure.py
~~~~~~~~~~~~~~~~~~~~~~~~~~~
Create the standard HPC storage directory tree for a new project, dataset,
and analysis.  Generates placeholder provenance.yaml, run_manifest.json,
checksums.sha256, and config_used.yaml templates.

Usage
-----
    python create_project_structure.py \\
        --project PROJECT001 \\
        --dataset DATASET001 \\
        --analysis ANALYSIS001 \\
        --version v1.0.0 \\
        --base-dir /path/to/hpc_storage

    # Dry-run (default) — print what would be created without touching disk
    python create_project_structure.py --project P001 --dataset D001 \\
        --analysis A001 --version v1.0.0 --dry-run

    # Force creation even if directories already exist
    python create_project_structure.py --project P001 --dataset D001 \\
        --analysis A001 --version v1.0.0 --force
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

# ── Naming validation ────────────────────────────────────────────────────────

# IDs: uppercase letters/digits/underscores, 3–32 chars
_ID_RE = re.compile(r"^[A-Z][A-Z0-9_]{2,31}$")
# Pipeline versions: semantic version prefixed with 'v'
_VERSION_RE = re.compile(r"^v\d+\.\d+\.\d+$")


def _validate_id(name: str, value: str) -> None:
    if not _ID_RE.match(value):
        raise ValueError(
            f"{name} '{value}' is invalid. "
            "Must match ^[A-Z][A-Z0-9_]{{2,31}}$ (e.g. PROJECT001, DATASET002)."
        )


def _validate_version(value: str) -> None:
    if not _VERSION_RE.match(value):
        raise ValueError(
            f"Pipeline version '{value}' is invalid. "
            "Must match vMAJOR.MINOR.PATCH (e.g. v1.0.0)."
        )


# ── Directory layout ─────────────────────────────────────────────────────────

RESULT_SUBDIRS = [
    "qc",
    "summaries",
    "tables",
    "figures",
    "exports",
    "search",
    "quant",
    "reports",
]

TOP_LEVEL_DIRS = [
    "raw_archive",
    "processing/job_runs",
    "processing/scratch",
    "processing/staging",
    "results",
    "metadata",
    "manifests",
    "logs/scheduler",
    "logs/pipeline",
    "configs",
    "references",
    "scripts",
    "docs",
]


# ── Template generation ──────────────────────────────────────────────────────

def _provenance_template(project: str, dataset: str, analysis: str, version: str) -> str:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return (
        f"schema_version: \"1.0\"\n"
        f"\n"
        f"project_id: \"{project}\"\n"
        f"dataset_id: \"{dataset}\"\n"
        f"analysis_id: \"{analysis}\"\n"
        f"pipeline_version: \"{version}\"\n"
        f"\n"
        f"execution_timestamp: \"{ts}\"\n"
        f"operator: \"${{USER}}\"\n"
        f"scheduler: \"SLURM\"\n"
        f"scheduler_job_id: \"${{SLURM_JOB_ID}}\"\n"
        f"hpc_cluster: \"${{SLURM_CLUSTER_NAME}}\"\n"
        f"compute_node: \"${{SLURMD_NODENAME}}\"\n"
        f"\n"
        f"software:\n"
        f"  nextflow: \"FILL_IN\"\n"
        f"  container_image: \"FILL_IN\"\n"
        f"  container_digest: \"FILL_IN\"\n"
        f"\n"
        f"repository: \"https://github.com/bibymaths/chronos-forge\"\n"
        f"git_commit: \"FILL_IN\"\n"
        f"git_branch: \"FILL_IN\"\n"
        f"\n"
        f"command: \"FILL_IN\"\n"
        f"\n"
        f"inputs:\n"
        f"  raw_files: []\n"
        f"  config_file: \"configs/{project}/{dataset}/{analysis}_{version}_config.yaml\"\n"
        f"  reference_fasta: \"FILL_IN\"\n"
        f"\n"
        f"output_directory: \"results/{project}/{dataset}/{analysis}/{version}\"\n"
        f"checksum_file: \"results/{project}/{dataset}/{analysis}/{version}/checksums.sha256\"\n"
        f"manifest_file: \"results/{project}/{dataset}/{analysis}/{version}/run_manifest.json\"\n"
        f"\n"
        f"status: \"RUNNING\"\n"
        f"notes: \"\"\n"
    )


def _manifest_template(project: str, dataset: str, analysis: str, version: str) -> str:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest = {
        "schema_version": "1.0",
        "manifest_generated_at": ts,
        "project_id": project,
        "dataset_id": dataset,
        "analysis_id": analysis,
        "pipeline_version": version,
        "analysis_directory": f"results/{project}/{dataset}/{analysis}/{version}",
        "total_files": 0,
        "total_size_bytes": 0,
        "files": [],
    }
    return json.dumps(manifest, indent=2)


def _checksums_template(project: str, dataset: str, analysis: str, version: str) -> str:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return (
        f"# SHA-256 checksums for results/{project}/{dataset}/{analysis}/{version}/\n"
        f"# Generated: {ts}\n"
        f"# Format: <sha256>  <relative-path>\n"
        f"# Verify with: sha256sum --check checksums.sha256\n"
    )


def _config_template(project: str, dataset: str, analysis: str, version: str) -> str:
    return (
        f"# config_used.yaml — parameter snapshot for {analysis} {version}\n"
        f"# Fill in all fields before running the pipeline.\n"
        f"\n"
        f"pipeline_version: \"{version}\"\n"
        f"project_id: \"{project}\"\n"
        f"dataset_id: \"{dataset}\"\n"
        f"analysis_id: \"{analysis}\"\n"
        f"input_dir: \"raw_archive/{project}/{dataset}\"\n"
        f"output_dir: \"results/{project}/{dataset}/{analysis}/{version}\"\n"
        f"\n"
        f"# Database search\n"
        f"reference_fasta: \"references/human/FILL_IN.fasta\"\n"
        f"enzyme: \"Trypsin/P\"\n"
        f"missed_cleavages: 2\n"
        f"fdr_psm: 0.01\n"
        f"fdr_protein: 0.01\n"
        f"min_peptides_per_protein: 2\n"
        f"\n"
        f"# Quantification\n"
        f"label_type: \"LFQ\"\n"
        f"normalization: \"median\"\n"
        f"imputation: \"minprob\"\n"
        f"\n"
        f"# Execution\n"
        f"max_cpus: 16\n"
        f"max_memory: \"64.GB\"\n"
        f"max_time: \"24.h\"\n"
    )


# ── Directory creation ────────────────────────────────────────────────────────

def _mkdir(path: Path, dry_run: bool) -> None:
    if dry_run:
        print(f"  [DRY-RUN] mkdir -p {path}")
    else:
        path.mkdir(parents=True, exist_ok=True)


def _write(path: Path, content: str, dry_run: bool, force: bool) -> None:
    if path.exists() and not force:
        print(f"  [SKIP] {path} already exists (use --force to overwrite)")
        return
    if dry_run:
        print(f"  [DRY-RUN] write {path}")
    else:
        path.write_text(content)
        print(f"  [CREATE] {path}")


def create_top_level(base: Path, dry_run: bool) -> None:
    """Create the top-level directory skeleton if it does not exist."""
    print("\n=== Top-level directories ===")
    for rel in TOP_LEVEL_DIRS:
        _mkdir(base / rel, dry_run)


def create_analysis_tree(
    base: Path,
    project: str,
    dataset: str,
    analysis: str,
    version: str,
    dry_run: bool,
    force: bool,
) -> None:
    """Create the per-analysis directory tree and template files."""
    version_dir = base / "results" / project / dataset / analysis / version

    print(f"\n=== Analysis directory: {version_dir} ===")
    _mkdir(version_dir, dry_run)

    for sub in RESULT_SUBDIRS:
        sub_path = version_dir / sub
        _mkdir(sub_path, dry_run)
        _write(sub_path / ".gitkeep", "", dry_run, force)

    # Write mandatory template files
    print("\n=== Template files ===")
    _write(
        version_dir / "provenance.yaml",
        _provenance_template(project, dataset, analysis, version),
        dry_run,
        force,
    )
    _write(
        version_dir / "run_manifest.json",
        _manifest_template(project, dataset, analysis, version),
        dry_run,
        force,
    )
    _write(
        version_dir / "checksums.sha256",
        _checksums_template(project, dataset, analysis, version),
        dry_run,
        force,
    )
    _write(
        version_dir / "config_used.yaml",
        _config_template(project, dataset, analysis, version),
        dry_run,
        force,
    )

    # Create matching config directory
    config_dir = base / "configs" / project / dataset
    _mkdir(config_dir, dry_run)
    config_file = config_dir / f"{analysis}_{version}_config.yaml"
    _write(config_file, _config_template(project, dataset, analysis, version), dry_run, force)

    # Create matching raw_archive directory
    raw_dir = base / "raw_archive" / project / dataset
    _mkdir(raw_dir, dry_run)

    # Create matching log directories
    for log_sub in ("scheduler", "pipeline"):
        _mkdir(base / "logs" / log_sub / project, dry_run)

    # Create matching manifest directory
    _mkdir(base / "manifests" / project, dry_run)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create the standard HPC storage directory tree.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--project", required=True, help="Project ID (e.g. PROJECT001)")
    parser.add_argument("--dataset", required=True, help="Dataset ID (e.g. DATASET001)")
    parser.add_argument("--analysis", required=True, help="Analysis ID (e.g. ANALYSIS001)")
    parser.add_argument("--version", required=True, help="Pipeline version (e.g. v1.0.0)")
    parser.add_argument(
        "--base-dir",
        default=".",
        help="Base directory of the HPC storage root (default: current directory)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Print actions without modifying the filesystem (default: False)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Overwrite existing template files",
    )
    parser.add_argument(
        "--top-level-only",
        action="store_true",
        default=False,
        help="Only create the top-level directory skeleton (skip analysis tree)",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    # Validate IDs
    try:
        _validate_id("--project", args.project)
        _validate_id("--dataset", args.dataset)
        _validate_id("--analysis", args.analysis)
        _validate_version(args.version)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    base = Path(args.base_dir).resolve()

    if args.dry_run:
        print(f"DRY-RUN mode — no files will be written. Base: {base}")
    else:
        print(f"Creating HPC storage structure under: {base}")

    create_top_level(base, args.dry_run)

    if not args.top_level_only:
        create_analysis_tree(
            base,
            args.project,
            args.dataset,
            args.analysis,
            args.version,
            args.dry_run,
            args.force,
        )

    print("\nDone.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
