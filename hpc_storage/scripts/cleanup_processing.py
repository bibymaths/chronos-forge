#!/usr/bin/env python3
"""
cleanup_processing.py
~~~~~~~~~~~~~~~~~~~~~
Remove completed job directories from processing/ that are older than
a specified number of days.  Protects results/ and metadata/ directories.

Defaults to DRY-RUN mode.  Pass --force to perform actual deletion.

Usage
-----
    # Dry-run: list what would be deleted (default)
    python cleanup_processing.py --processing-dir processing/ --days 7

    # Force delete (irreversible)
    python cleanup_processing.py --processing-dir processing/ --days 7 --force

    # Also purge scratch/ unconditionally (force required)
    python cleanup_processing.py --processing-dir processing/ --days 0 \\
        --include-scratch --force

Safety
------
- Refuses to delete anything outside the --processing-dir path.
- Refuses to delete directories that contain a 'PROTECTED' sentinel file.
- Refuses to delete without --force (dry-run by default).
- Prints a summary of what was (or would be) deleted.
"""

from __future__ import annotations

import argparse
import shutil
import sys
import time
from pathlib import Path

# Sentinel filename: if a job directory contains this file it will not be deleted.
PROTECTED_SENTINEL = "PROTECTED"

# Sub-directories under processing/ that contain per-job working dirs
JOB_SUBDIRS = ("job_runs",)
# Sub-directories that can be purged entirely (when --include-scratch is set)
SCRATCH_SUBDIRS = ("scratch", "staging")


def _is_old_enough(path: Path, min_age_days: int) -> bool:
    """Return True if path's mtime is older than min_age_days."""
    mtime = path.stat().st_mtime
    age_seconds = time.time() - mtime
    return age_seconds >= min_age_days * 86400


def _is_protected(path: Path) -> bool:
    """Return True if the directory contains a PROTECTED sentinel file."""
    return (path / PROTECTED_SENTINEL).is_file()


def _is_under(path: Path, parent: Path) -> bool:
    """Return True if path is strictly under parent (safety check)."""
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def collect_job_dirs(processing_dir: Path, min_age_days: int) -> list[Path]:
    """Walk job_runs/ and return directories old enough to delete."""
    targets = []
    for sub in JOB_SUBDIRS:
        base = processing_dir / sub
        if not base.is_dir():
            continue
        # job_runs/<project_id>/<analysis_id>_<job_id>/
        for project_dir in sorted(base.iterdir()):
            if not project_dir.is_dir():
                continue
            for job_dir in sorted(project_dir.iterdir()):
                if not job_dir.is_dir():
                    continue
                if _is_protected(job_dir):
                    print(f"  [PROTECTED] {job_dir} — skipping")
                    continue
                if _is_old_enough(job_dir, min_age_days):
                    targets.append(job_dir)
    return targets


def collect_scratch_dirs(processing_dir: Path) -> list[Path]:
    """Return all immediate children of scratch/ and staging/ directories."""
    targets = []
    for sub in SCRATCH_SUBDIRS:
        base = processing_dir / sub
        if not base.is_dir():
            continue
        for item in sorted(base.iterdir()):
            if _is_protected(item):
                print(f"  [PROTECTED] {item} — skipping")
                continue
            targets.append(item)
    return targets


def delete_targets(
    targets: list[Path],
    processing_dir: Path,
    dry_run: bool,
) -> tuple[int, int]:
    """Delete each target.  Returns (deleted_count, failed_count)."""
    deleted = 0
    failed = 0
    for target in targets:
        if not _is_under(target, processing_dir):
            print(f"  [SAFETY] Refusing to delete {target} — outside processing_dir!")
            failed += 1
            continue
        if dry_run:
            print(f"  [DRY-RUN] Would remove: {target}")
        else:
            try:
                if target.is_dir():
                    shutil.rmtree(target)
                else:
                    target.unlink()
                print(f"  [DELETED] {target}")
                deleted += 1
            except OSError as exc:
                print(f"  [ERROR] Could not delete {target}: {exc}", file=sys.stderr)
                failed += 1
    return deleted, failed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Clean up completed job directories in processing/.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--processing-dir",
        required=True,
        help="Path to the processing/ directory",
    )
    parser.add_argument(
        "--days",
        type=int,
        default=7,
        help="Delete job directories older than this many days (default: 7)",
    )
    parser.add_argument(
        "--include-scratch",
        action="store_true",
        default=False,
        help="Also purge contents of scratch/ and staging/ (no age filter)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Actually delete files. Without this flag, only a dry-run is performed.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    processing_dir = Path(args.processing_dir).resolve()
    if not processing_dir.is_dir():
        print(f"ERROR: '{processing_dir}' is not a directory.", file=sys.stderr)
        return 1

    dry_run = not args.force
    if dry_run:
        print("DRY-RUN mode — pass --force to perform actual deletion.\n")

    # Collect job directories to clean
    print(f"Scanning job_runs/ for directories older than {args.days} day(s)...")
    job_targets = collect_job_dirs(processing_dir, args.days)
    print(f"  Found {len(job_targets)} job directory(ies) to clean.")

    scratch_targets: list[Path] = []
    if args.include_scratch:
        print("Scanning scratch/ and staging/...")
        scratch_targets = collect_scratch_dirs(processing_dir)
        print(f"  Found {len(scratch_targets)} scratch item(s) to clean.")

    all_targets = job_targets + scratch_targets
    if not all_targets:
        print("Nothing to clean.")
        return 0

    deleted, failed = delete_targets(all_targets, processing_dir, dry_run)

    skipped = len(all_targets) - deleted - failed
    print(f"\nSummary: {deleted} deleted, {failed} failed, {skipped} skipped.")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
