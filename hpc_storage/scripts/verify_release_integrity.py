"""Independent integrity checks for a versioned ChronosForge release."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path


_DIGEST_RE = re.compile(r"[0-9a-f]{64}\Z")
_CHECKSUM_RE = re.compile(r"([0-9a-f]{64})  (.+)\Z")
_SELF_REFERENTIAL = {"run_manifest.json", "checksums.sha256"}


def _safe_path(raw: object) -> bool:
    if not isinstance(raw, str) or not raw or raw.startswith("/"):
        return False
    if "\\" in raw or "\n" in raw or "\r" in raw:
        return False
    return all(part not in {"", ".", ".."} for part in raw.split("/"))


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_release_integrity(analysis_dir: Path) -> list[str]:
    """Return integrity violations, or an empty list for a valid release.

    The manifest and checksum file are deliberately not self-checksummed.
    Store a trusted manifest digest outside the release for tamper evidence.
    """
    root = Path(analysis_dir)
    errors: list[str] = []

    if root.is_symlink() or not root.is_dir():
        return [f"Invalid release directory: {root}"]
    root = root.resolve()

    actual: dict[str, Path] = {}
    for file_path in root.rglob("*"):
        rel = file_path.relative_to(root).as_posix()
        if file_path.is_symlink():
            errors.append(f"Symbolic link not allowed: {rel}")
        elif file_path.is_file():
            if file_path.name not in _SELF_REFERENTIAL and file_path.name != ".gitkeep":
                actual[rel] = file_path
        elif not file_path.is_dir():
            errors.append(f"Unsupported filesystem entry: {rel}")

    try:
        manifest = json.loads((root / "run_manifest.json").read_text())
    except (OSError, ValueError) as exc:
        return errors + [f"Cannot read run_manifest.json: {exc}"]
    if not isinstance(manifest, dict) or not isinstance(manifest.get("files"), list):
        return errors + ["Manifest must contain a files list"]

    if manifest.get("analysis_directory") != str(root):
        errors.append("Manifest analysis_directory does not match release directory")

    expected_names = (
        "project_id", "dataset_id", "analysis_id", "pipeline_version"
    )
    expected_values = (
        root.parent.parent.parent.name, root.parent.parent.name,
        root.parent.name, root.name,
    )
    for key, expected in zip(expected_names, expected_values):
        if manifest.get(key) != expected:
            errors.append(f"Manifest {key} does not match directory name")

    declared: dict[str, tuple[int, str]] = {}
    for index, entry in enumerate(manifest["files"]):
        if not isinstance(entry, dict):
            errors.append(f"Invalid manifest entry at index {index}")
            continue
        rel, digest, size = entry.get("path"), entry.get("sha256"), entry.get("size_bytes")
        if not _safe_path(rel) or rel in _SELF_REFERENTIAL or rel.endswith("/.gitkeep") or rel == ".gitkeep":
            errors.append(f"Unsafe or excluded manifest path: {rel!r}")
            continue
        if rel in declared:
            errors.append(f"Duplicate manifest path: {rel}")
            continue
        if not isinstance(digest, str) or not _DIGEST_RE.fullmatch(digest):
            errors.append(f"Invalid manifest SHA-256 for {rel}")
            continue
        if type(size) is not int or size < 0:
            errors.append(f"Invalid manifest size for {rel}")
            continue
        declared[rel] = (size, digest)

    if not declared:
        errors.append("Manifest has no valid file entries")

    if manifest.get("total_files") != len(declared):
        errors.append("Manifest total_files does not match file entries")
    if manifest.get("total_size_bytes") != sum(size for size, _ in declared.values()):
        errors.append("Manifest total_size_bytes does not match file entries")

    for rel in sorted(set(declared) - set(actual)):
        errors.append(f"Manifest file missing from disk: {rel}")
    for rel in sorted(set(actual) - set(declared)):
        errors.append(f"Unregistered release file: {rel}")

    for rel in sorted(set(declared) & set(actual)):
        size, expected_digest = declared[rel]
        if actual[rel].stat().st_size != size:
            errors.append(f"File size mismatch: {rel}")
        if _hash_file(actual[rel]) != expected_digest:
            errors.append(f"SHA-256 mismatch: {rel}")

    try:
        lines = (root / "checksums.sha256").read_text().splitlines()
    except OSError as exc:
        return errors + [f"Cannot read checksums.sha256: {exc}"]

    listed: dict[str, str] = {}
    for line_number, line in enumerate(lines, start=1):
        if not line.strip() or line.startswith("#"):
            continue
        match = _CHECKSUM_RE.fullmatch(line)
        if not match:
            errors.append(f"Invalid checksums.sha256 line {line_number}")
            continue
        digest, rel = match.groups()
        if not _safe_path(rel) or rel in _SELF_REFERENTIAL:
            errors.append(f"Unsafe checksum path at line {line_number}")
            continue
        if rel in listed:
            errors.append(f"Duplicate checksum path: {rel}")
        listed[rel] = digest

    if set(listed) != set(declared):
        errors.append("Checksum file paths differ from manifest paths")
    for rel in sorted(set(listed) & set(declared)):
        if listed[rel] != declared[rel][1]:
            errors.append(f"Checksum file differs from manifest: {rel}")

    return errors
