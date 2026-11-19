#!/usr/bin/env python3
"""
validate_results_tree.py
~~~~~~~~~~~~~~~~~~~~~~~~
Validate that a results analysis directory is fully compliant with the
HPC storage framework requirements.

Checks performed
----------------
1. Mandatory files exist: provenance.yaml, run_manifest.json,
   checksums.sha256, config_used.yaml
2. Required sub-directories exist: qc, summaries, tables, figures,
   exports, search, quant, reports
3. provenance.yaml contains all required fields
4. run_manifest.json is valid JSON with required top-level keys
5. checksums.sha256 is non-empty (has at least the header lines)
6. No temp/scratch files (*.tmp, *.temp, *.bak) mixed into results
7. Directory naming follows the expected hierarchy:
   results/<PROJECT>/<DATASET>/<ANALYSIS>/<VERSION>

Usage
-----
    # Validate a single analysis version directory
    python validate_results_tree.py \\
        --results-root results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

    # Scan all analyses under a project tree (recursive by default)
    python validate_results_tree.py \\
        --project-dir results/PROJECT001

    # Exit with non-zero code on any failure (useful for CI)
    python validate_results_tree.py \\
        --results-root results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0 \\
        --strict
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import NamedTuple

import yaml  # PyYAML

try:
    from .verify_release_integrity import verify_release_integrity
except ImportError:
    from verify_release_integrity import verify_release_integrity


# ── Constants ─────────────────────────────────────────────────────────────────

MANDATORY_FILES = [
    "provenance.yaml",
    "run_manifest.json",
    "checksums.sha256",
    "config_used.yaml",
]

REQUIRED_SUBDIRS = [
    "qc",
    "summaries",
    "tables",
    "figures",
    "exports",
    "search",
    "quant",
    "reports",
]

PROVENANCE_REQUIRED_FIELDS = [
    "schema_version",
    "project_id",
    "dataset_id",
    "analysis_id",
    "pipeline_version",
    "execution_timestamp",
    "operator",
    "scheduler_job_id",
    "software",
    "git_commit",
    "command",
    "inputs",
    "output_directory",
    "status",
]

MANIFEST_REQUIRED_KEYS = [
    "schema_version",
    "project_id",
    "dataset_id",
    "analysis_id",
    "pipeline_version",
    "analysis_directory",
    "files",
]

_ID_RE = re.compile(r"^[A-Z][A-Z0-9_]{2,31}$")
_VERSION_RE = re.compile(r"^v\d+\.\d+\.\d+$")

SCRATCH_PATTERNS = re.compile(r"\.(tmp|temp|bak|swp|DS_Store)$", re.IGNORECASE)


# ── Result tracking ───────────────────────────────────────────────────────────

class CheckResult(NamedTuple):
    passed: bool
    message: str


def _ok(msg: str) -> CheckResult:
    return CheckResult(True, msg)


def _fail(msg: str) -> CheckResult:
    return CheckResult(False, msg)


# ── Individual checks ─────────────────────────────────────────────────────────

def check_directory_naming(path: Path) -> list[CheckResult]:
    """Validate that the path depth matches results/<P>/<D>/<A>/<V>."""
    results: list[CheckResult] = []
    parts = path.parts

    # Find the 'results' anchor in the path
    try:
        results_idx = next(i for i, p in enumerate(parts) if p == "results")
    except StopIteration:
        results.append(_fail("Directory is not under a 'results/' parent."))
        return results

    tail = parts[results_idx + 1:]
    if len(tail) < 4:
        results.append(
            _fail(
                f"Path depth under 'results/' is {len(tail)}, expected at least 4 "
                "(project/dataset/analysis/version)."
            )
        )
        return results

    project, dataset, analysis, version = tail[:4]
    for label, value, regex in [
        ("project_id", project, _ID_RE),
        ("dataset_id", dataset, _ID_RE),
        ("analysis_id", analysis, _ID_RE),
    ]:
        if regex.match(value):
            results.append(_ok(f"{label} '{value}' is valid."))
        else:
            results.append(_fail(f"{label} '{value}' does not match naming convention."))

    if _VERSION_RE.match(version):
        results.append(_ok(f"pipeline_version '{version}' is valid."))
    else:
        results.append(_fail(f"pipeline_version '{version}' does not match vX.Y.Z."))

    return results


def check_mandatory_files(path: Path) -> list[CheckResult]:
    results: list[CheckResult] = []
    for fname in MANDATORY_FILES:
        fpath = path / fname
        if fpath.is_file():
            results.append(_ok(f"Mandatory file present: {fname}"))
        else:
            results.append(_fail(f"Missing mandatory file: {fname}"))
    return results


def check_required_subdirs(path: Path) -> list[CheckResult]:
    results: list[CheckResult] = []
    for sub in REQUIRED_SUBDIRS:
        subpath = path / sub
        if subpath.is_dir():
            results.append(_ok(f"Required sub-directory present: {sub}/"))
        else:
            results.append(_fail(f"Missing required sub-directory: {sub}/"))
    return results


def check_provenance_yaml(path: Path) -> list[CheckResult]:
    results: list[CheckResult] = []
    prov_file = path / "provenance.yaml"
    if not prov_file.is_file():
        return [_fail("provenance.yaml not found — skipping content checks.")]

    try:
        data = yaml.safe_load(prov_file.read_text())
    except yaml.YAMLError as exc:
        return [_fail(f"provenance.yaml is not valid YAML: {exc}")]

    if not isinstance(data, dict):
        return [_fail("provenance.yaml top-level must be a YAML mapping.")]

    for field in PROVENANCE_REQUIRED_FIELDS:
        if field in data and data[field] not in (None, "", "FILL_IN"):
            results.append(_ok(f"provenance.yaml field '{field}' is populated."))
        elif field in data:
            results.append(
                _fail(f"provenance.yaml field '{field}' exists but is empty or placeholder.")
            )
        else:
            results.append(_fail(f"provenance.yaml missing required field: '{field}'."))

    # Warn if status is not FINALIZED
    status = data.get("status", "")
    if status == "FINALIZED":
        results.append(_ok("provenance.yaml status is FINALIZED."))
    else:
        results.append(
            _fail(f"provenance.yaml status is '{status}' (expected 'FINALIZED').")
        )

    return results


def check_manifest_json(path: Path) -> list[CheckResult]:
    results: list[CheckResult] = []
    manifest_file = path / "run_manifest.json"
    if not manifest_file.is_file():
        return [_fail("run_manifest.json not found — skipping content checks.")]

    try:
        data = json.loads(manifest_file.read_text())
    except json.JSONDecodeError as exc:
        return [_fail(f"run_manifest.json is not valid JSON: {exc}")]

    if not isinstance(data, dict):
        return [_fail("run_manifest.json top-level must be a JSON object (mapping).")]

    for key in MANIFEST_REQUIRED_KEYS:
        if key in data:
            results.append(_ok(f"run_manifest.json key '{key}' present."))
        else:
            results.append(_fail(f"run_manifest.json missing key: '{key}'."))

    file_count = len(data.get("files", []))
    if file_count > 0:
        results.append(_ok(f"run_manifest.json lists {file_count} file(s)."))
    else:
        results.append(
            _fail("run_manifest.json has an empty 'files' list — populate after run.")
        )

    return results


def check_checksums_file(path: Path) -> list[CheckResult]:
    results: list[CheckResult] = []
    chk_file = path / "checksums.sha256"
    if not chk_file.is_file():
        return [_fail("checksums.sha256 not found.")]

    lines = [
        ln for ln in chk_file.read_text().splitlines()
        if ln.strip() and not ln.startswith("#")
    ]
    if lines:
        results.append(_ok(f"checksums.sha256 contains {len(lines)} checksum entry(ies)."))
    else:
        results.append(
            _fail("checksums.sha256 has no checksum entries (only header/comments).")
        )
    return results



def check_release_integrity(path: Path) -> list[CheckResult]:
    """Verify file content and manifest completeness."""
    problems = verify_release_integrity(path)

    if problems:
        return [
            _fail(f"Release integrity: {problem}")
            for problem in problems
        ]

    return [
        _ok("All release files match the SHA-256 manifest.")
    ]


def check_no_scratch_files(path: Path) -> list[CheckResult]:
    """Ensure no temp/scratch files are mixed into the results tree."""
    results: list[CheckResult] = []
    scratch_files = [
        f for f in path.rglob("*") if f.is_file() and SCRATCH_PATTERNS.search(f.name)
    ]
    if scratch_files:
        for sf in scratch_files:
            results.append(_fail(f"Scratch/temp file found in results: {sf.relative_to(path)}"))
    else:
        results.append(_ok("No scratch/temp files found in results tree."))
    return results


# ── Validator orchestration ───────────────────────────────────────────────────

def validate_analysis_dir(path: Path) -> tuple[int, int]:
    """Run all checks on a single analysis version directory.

    Returns (passed_count, failed_count).
    """
    print(f"\n{'=' * 70}")
    print(f"Validating: {path}")
    print("=" * 70)

    all_results: list[CheckResult] = []
    all_results += check_directory_naming(path)
    all_results += check_mandatory_files(path)
    all_results += check_required_subdirs(path)
    all_results += check_provenance_yaml(path)
    all_results += check_manifest_json(path)
    all_results += check_checksums_file(path)
    all_results += check_release_integrity(path)
    all_results += check_no_scratch_files(path)

    passed = sum(1 for r in all_results if r.passed)
    failed = sum(1 for r in all_results if not r.passed)

    for result in all_results:
        prefix = "  ✓" if result.passed else "  ✗"
        print(f"{prefix}  {result.message}")

    print(f"\nResult: {passed} passed, {failed} failed.")
    return passed, failed


def find_analysis_dirs(project_dir: Path) -> list[Path]:
    """Walk a project directory and find all <analysis>/<version> leaves."""
    # Expect: project_dir/<dataset>/<analysis>/<version>/
    dirs = []
    for dataset_dir in sorted(project_dir.iterdir()):
        if not dataset_dir.is_dir() or dataset_dir.name.startswith("."):
            continue
        for analysis_dir in sorted(dataset_dir.iterdir()):
            if not analysis_dir.is_dir() or analysis_dir.name.startswith("."):
                continue
            for version_dir in sorted(analysis_dir.iterdir()):
                if version_dir.is_dir() and not version_dir.name.startswith("."):
                    dirs.append(version_dir)
    return dirs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Validate HPC results directory compliance.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--results-root",
        help="Path to a single analysis version directory to validate "
             "(e.g. results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0)",
    )
    group.add_argument(
        "--project-dir",
        help="Path to a project directory — recursively validates all analyses.",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        default=False,
        help="Exit with code 1 if any check fails.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    total_passed = 0
    total_failed = 0

    if args.results_root:
        target = Path(args.results_root).resolve()
        if not target.is_dir():
            print(f"ERROR: '{target}' is not a directory.", file=sys.stderr)
            return 1
        p, f = validate_analysis_dir(target)
        total_passed, total_failed = p, f
    else:
        project_dir = Path(args.project_dir).resolve()
        if not project_dir.is_dir():
            print(f"ERROR: '{project_dir}' is not a directory.", file=sys.stderr)
            return 1
        dirs = find_analysis_dirs(project_dir)
        if not dirs:
            print("No analysis directories found.", file=sys.stderr)
            return 1
        for d in dirs:
            p, f = validate_analysis_dir(d)
            total_passed += p
            total_failed += f

    print(f"\n{'=' * 70}")
    print(f"TOTAL: {total_passed} passed, {total_failed} failed.")
    print("=" * 70)

    if args.strict and total_failed > 0:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
