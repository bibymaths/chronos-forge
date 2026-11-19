"""Atomic, no-replace publication of an already-assembled ChronosForge analysis.

Linux-only: requires renameat2(RENAME_NOREPLACE) and flock. Publication
is atomic for the *directory name*, not a cross-filesystem transaction.
The external digest ledger must be protected/backed up independently.
"""
from __future__ import annotations

import argparse
import ctypes
import errno
import fcntl
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import yaml

try:
    from .generate_manifest import generate_manifest, write_checksums_file
    from .validate_results_tree import (
        check_checksums_file,
        check_mandatory_files,
        check_manifest_json,
        check_no_scratch_files,
        check_provenance_yaml,
        check_required_subdirs,
        validate_analysis_dir,
    )
    from .verify_release_integrity import verify_release_integrity
except ImportError:  # direct execution via python hpc_storage/scripts/finalize_release.py
    from generate_manifest import generate_manifest, write_checksums_file
    from validate_results_tree import (
        check_checksums_file,
        check_mandatory_files,
        check_manifest_json,
        check_no_scratch_files,
        check_provenance_yaml,
        check_required_subdirs,
        validate_analysis_dir,
    )
    from verify_release_integrity import verify_release_integrity


_ID = re.compile(r"[A-Z][A-Z0-9_]{2,31}\Z")
_VERSION = re.compile(r"v\d+\.\d+\.\d+\Z")
_SCHEMA = "chronos-forge-release-ledger-v1"
_AT_FDCWD = -100
_RENAME_NOREPLACE = 1


def _digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _release_identity(destination: Path) -> tuple[str, str, str, str]:
    # Exact suffix: results/PROJECT/DATASET/ANALYSIS/vX.Y.Z
    version = destination.name
    analysis = destination.parent.name
    dataset = destination.parent.parent.name
    project = destination.parent.parent.parent.name
    if destination.parent.parent.parent.parent.name != "results":
        raise ValueError("Destination must end with results/PROJECT/DATASET/ANALYSIS/vX.Y.Z")
    if not all(_ID.fullmatch(s) for s in (project, dataset, analysis)):
        raise ValueError("Invalid project/dataset/analysis identifier")
    if not _VERSION.fullmatch(version):
        raise ValueError("Version must be vMAJOR.MINOR.PATCH")
    return project, dataset, analysis, version


def _ledger_path(destination: Path, ledger_dir: Path) -> Path:
    project, dataset, analysis, version = _release_identity(destination)
    return ledger_dir / f"{project}__{dataset}__{analysis}__{version}.json"


def _within(path: Path, parent: Path) -> bool:
    return path == parent or parent in path.parents


def _check_locations(source: Path, dest: Path, ledger_dir: Path) -> None:
    if not source.is_dir() or source.is_symlink():
        raise ValueError("Source must be an existing, non-symlink directory")
    if source.name != dest.name:
        raise ValueError("Source version name must equal destination version")
    if _within(source, dest) or _within(dest, source):
        raise ValueError("Source and destination cannot overlap")
    if _within(ledger_dir, source) or _within(ledger_dir, dest):
        raise ValueError("Ledger must be outside the source and released result")
    if _within(source, ledger_dir) or _within(dest, ledger_dir):
        raise ValueError("Ledger cannot contain the source or destination")
    for entry in source.rglob("*"):
        if entry.is_symlink():
            raise ValueError(f"Source contains a symlink: {entry.relative_to(source)}")
        if not entry.is_file() and not entry.is_dir():
            raise ValueError(f"Unsupported source file type: {entry.relative_to(source)}")
        if entry.is_file() and entry.parent != source and entry.name in {"run_manifest.json", "checksums.sha256"}:
            raise ValueError(f"Nested metadata filename excluded by current manifest generator: {entry.relative_to(source)}")


@contextmanager
def _lock(lock_path: Path):
    # Cooperative per-version lock. A no-replace kernel rename separately
    # guarantees that an existing release cannot be overwritten on Linux.
    with lock_path.open("a+b") as fd:
        fcntl.flock(fd, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fd, fcntl.LOCK_UN)


def _rename_noreplace(source: Path, dest: Path) -> None:
    fn = getattr(ctypes.CDLL(None, use_errno=True), "renameat2", None)
    if fn is None:
        raise RuntimeError("renameat2 unavailable; refusing non-atomic fallback")
    fn.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
    fn.restype = ctypes.c_int
    if fn(_AT_FDCWD, os.fsencode(source), _AT_FDCWD, os.fsencode(dest), _RENAME_NOREPLACE):
        err = ctypes.get_errno()
        raise OSError(err, os.strerror(err), str(dest))


def _write_ledger_exclusive(path: Path, payload: dict) -> None:
    raw = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(raw)
            f.flush()
            os.fsync(f.fileno())
    except BaseException:
        path.unlink(missing_ok=True)
        raise


def _preflight_staged(stage: Path) -> None:
    checks = (
        check_mandatory_files, check_required_subdirs, check_provenance_yaml,
        check_manifest_json, check_checksums_file, check_no_scratch_files,
    )
    failures = [item.message for check in checks for item in check(stage) if not item.passed]
    failures.extend(verify_release_integrity(stage))
    if failures:
        raise ValueError("Staged analysis validation failed:\n" + "\n".join(failures))


def _make_candidate(stage: Path, dest: Path) -> None:
    provenance_path = stage / "provenance.yaml"
    if not provenance_path.is_file():
        raise ValueError("Missing provenance.yaml in source")
    data = yaml.safe_load(provenance_path.read_text())
    if not isinstance(data, dict):
        raise ValueError("provenance.yaml must be a mapping")
    project, dataset, analysis, version = _release_identity(dest)
    for key, value in zip(("project_id", "dataset_id", "analysis_id", "pipeline_version"),
                          (project, dataset, analysis, version)):
        if data.get(key) != value:
            raise ValueError(f"Provenance {key} disagrees with destination: {data.get(key)!r}")
    # Do not publish template placeholders as actual execution provenance.
    for key in ("operator", "git_commit", "command", "execution_timestamp"):
        value = data.get(key)
        if not isinstance(value, str) or not value.strip() or "FILL_IN" in value or "${" in value:
            raise ValueError(f"Unresolved provenance value: {key}")
    data["output_directory"] = str(dest)
    data["status"] = "FINALIZED"
    data["finalized_at"] = datetime.now(timezone.utc).isoformat()
    provenance_path.write_text(yaml.safe_dump(data, sort_keys=False))
    manifest, entries = generate_manifest(stage, exclude_dirs=set())
    # Verify all bytes against a temporary, stage-relative manifest first.
    stage_manifest = dict(manifest)
    (stage / "run_manifest.json").write_text(json.dumps(stage_manifest, indent=2) + "\n")
    write_checksums_file(stage / "checksums.sha256", entries)
    _preflight_staged(stage)

    # The final manifest must name the destination, not the transient stage.
    manifest.update({
        "project_id": project, "dataset_id": dataset,
        "analysis_id": analysis, "pipeline_version": version,
        "analysis_directory": str(dest),
    })
    (stage / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    # Change only the human-readable header, never the checksum entries.
    checks = stage / "checksums.sha256"
    lines = checks.read_text().splitlines()
    if lines and lines[0].startswith("# SHA-256 checksums for "):
        lines[0] = f"# SHA-256 checksums for {dest}"
        checks.write_text("\n".join(lines) + "\n")


def publish(source: Path, destination: Path, ledger_dir: Path) -> Path:
    source_arg = Path(source).absolute()
    if source_arg.is_symlink():
        raise ValueError("Source directory must not be a symlink")
    source = source_arg.resolve()
    dest = Path(destination).absolute()
    ledger_dir = Path(ledger_dir).absolute()
    _release_identity(dest)
    _check_locations(source, dest, ledger_dir)
    dest.parent.mkdir(parents=True, exist_ok=True)
    ledger_dir.mkdir(parents=True, exist_ok=True)
    dest = dest.resolve(strict=False)
    ledger_dir = ledger_dir.resolve(strict=False)
    _check_locations(source, dest, ledger_dir)
    ledger = _ledger_path(dest, ledger_dir)
    lock = dest.parent / f".{dest.name}.publish.lock"
    with _lock(lock):
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(f"Release already exists: {dest}")
        if ledger.exists() or ledger.is_symlink():
            raise FileExistsError(f"External digest record already exists: {ledger}")
        stage = Path(tempfile.mkdtemp(prefix=f".{dest.name}.staging-", dir=dest.parent))
        published = False
        made_ledger = False
        try:
            shutil.copytree(source, stage, dirs_exist_ok=True, copy_function=shutil.copy2)
            _make_candidate(stage, dest)
            data = yaml.safe_load((stage / "provenance.yaml").read_text())
            ledger_record = {
                "schema": _SCHEMA,
                "destination": str(dest),
                "created_at": datetime.now(timezone.utc).isoformat(),
                "git_commit": data.get("git_commit"),
                "manifest_sha256": _digest(stage / "run_manifest.json"),
                "checksums_sha256": _digest(stage / "checksums.sha256"),
            }
            _write_ledger_exclusive(ledger, ledger_record)
            made_ledger = True
            _rename_noreplace(stage, dest)
            published = True
            issues = verify_published(dest, ledger_dir)
            passed, failures = validate_analysis_dir(dest)
            if issues or failures:
                raise RuntimeError("Published data failed post-publish verification: "
                                   + "; ".join(issues) + f"; validator failures={failures}")
            return ledger
        except BaseException:
            if not published:
                if made_ledger:
                    ledger.unlink(missing_ok=True)
                shutil.rmtree(stage, ignore_errors=True)
            # After publication, leave both directory and ledger for inspection.
            raise


def verify_published(destination: Path, ledger_dir: Path) -> list[str]:
    dest = Path(destination).resolve(strict=False)
    ledger_dir = Path(ledger_dir).resolve(strict=False)
    ledger_path = _ledger_path(dest, ledger_dir)
    problems = verify_release_integrity(dest)
    try:
        record = json.loads(ledger_path.read_text())
    except (OSError, ValueError) as exc:
        return problems + [f"Cannot read external release ledger: {exc}"]
    if not isinstance(record, dict) or record.get("schema") != _SCHEMA:
        return problems + ["Invalid release ledger schema"]
    if record.get("destination") != str(dest):
        problems.append("Ledger destination does not match")
    for filename, key in (("run_manifest.json", "manifest_sha256"),
                          ("checksums.sha256", "checksums_sha256")):
        try:
            actual = _digest(dest / filename)
        except OSError as exc:
            problems.append(f"Cannot hash {filename}: {exc}")
            continue
        if record.get(key) != actual:
            problems.append(f"External ledger digest mismatch: {filename}")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pub = commands.add_parser("publish", help="Stage, verify, atomically publish, anchor digests")
    pub.add_argument("--source", type=Path, required=True)
    pub.add_argument("--destination", type=Path, required=True)
    pub.add_argument("--ledger-dir", type=Path, required=True)
    ver = commands.add_parser("verify", help="Verify published release against external digest ledger")
    ver.add_argument("--destination", type=Path, required=True)
    ver.add_argument("--ledger-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "publish":
            ledger = publish(args.source, args.destination, args.ledger_dir)
            print(f"PUBLISHED: {args.destination}\nEXTERNAL LEDGER: {ledger}")
            return 0
        problems = verify_published(args.destination, args.ledger_dir)
        if problems:
            for issue in problems:
                print(f"ERROR: {issue}", file=sys.stderr)
            return 1
        passed, failures = validate_analysis_dir(Path(args.destination))
        if failures:
            print(f"ERROR: Structural validator reported {failures} failure(s)", file=sys.stderr)
            return 1
        print(f"VERIFIED: {args.destination} ({passed} structural checks passed)")
        return 0
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
