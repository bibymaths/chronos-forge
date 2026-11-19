"""Atomic release publishing and independent digest-ledger regression tests."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
import yaml

from hpc_storage.scripts.finalize_release import publish, verify_published


@pytest.fixture
def candidate(tmp_path):
    source = tmp_path / "working" / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v0.1.0"
    for folder in ("qc", "summaries", "tables", "figures", "exports", "search", "quant", "reports"):
        (source / folder).mkdir(parents=True)
    (source / "tables" / "data.tsv").write_text("feature\tvalue\nP25963\t1.0\n")
    (source / "config_used.yaml").write_text("pipeline_version: v0.1.0\n")
    (source / "provenance.yaml").write_text(yaml.safe_dump({
        "schema_version": "1.0", "project_id": "PROJECT001",
        "dataset_id": "DATASET001", "analysis_id": "ANALYSIS001",
        "pipeline_version": "v0.1.0", "execution_timestamp": "2026-11-20T00:00:00Z",
        "operator": "integration-test", "scheduler_job_id": "NOT_APPLICABLE",
        "software": {"python": "3.12", "execution_mode": "synthetic"},
        "git_commit": "a" * 40, "command": "synthetic fixture",
        "inputs": {"synthetic": True}, "output_directory": str(source),
        "status": "RUNNING",
    }))
    # Existing templates are re-created and verified during publishing.
    (source / "run_manifest.json").write_text("{}")
    (source / "checksums.sha256").write_text("# placeholder\n")
    dest = tmp_path / "published" / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v0.1.0"
    ledger = tmp_path / "published" / "manifests" / "release_digests"
    return source, dest, ledger


def test_publish_verifiable_and_source_unchanged(candidate):
    source, dest, ledger_dir = candidate
    record = publish(source, dest, ledger_dir)
    assert dest.is_dir()
    assert record.exists()
    assert verify_published(dest, ledger_dir) == []
    assert yaml.safe_load((source / "provenance.yaml").read_text())["status"] == "RUNNING"
    assert yaml.safe_load((dest / "provenance.yaml").read_text())["status"] == "FINALIZED"
    info = json.loads(record.read_text())
    assert info["manifest_sha256"] == hashlib.sha256((dest / "run_manifest.json").read_bytes()).hexdigest()
    assert info["checksums_sha256"] == hashlib.sha256((dest / "checksums.sha256").read_bytes()).hexdigest()
    assert not list(dest.parent.glob(".v0.1.0.staging-*"))


def test_cannot_overwrite_published_version(candidate):
    source, dest, ledger_dir = candidate
    publish(source, dest, ledger_dir)
    digest = hashlib.sha256((dest / "run_manifest.json").read_bytes()).hexdigest()
    with pytest.raises(FileExistsError):
        publish(source, dest, ledger_dir)
    assert hashlib.sha256((dest / "run_manifest.json").read_bytes()).hexdigest() == digest


def test_modified_data_fails_verification(candidate):
    source, dest, ledger_dir = candidate
    publish(source, dest, ledger_dir)
    (dest / "tables" / "data.tsv").write_text("tampered\n")
    assert any("SHA-256 mismatch" in p for p in verify_published(dest, ledger_dir))


def test_modified_manifest_detected_even_if_rechecksummed(candidate):
    source, dest, ledger_dir = candidate
    publish(source, dest, ledger_dir)
    target = dest / "tables" / "data.tsv"
    target.write_text("tampered\n")
    manifest_path = dest / "run_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    for item in manifest["files"]:
        if item["path"] == "tables/data.tsv":
            item["sha256"] = digest
            item["size_bytes"] = target.stat().st_size
    manifest["total_size_bytes"] = sum(item["size_bytes"] for item in manifest["files"])
    manifest_path.write_text(json.dumps(manifest))
    checksum = dest / "checksums.sha256"
    lines = checksum.read_text().splitlines()
    checksum.write_text("\n".join(
        (f"{digest}  tables/data.tsv" if line.endswith("  tables/data.tsv") else line)
        for line in lines
    ) + "\n")
    problems = verify_published(dest, ledger_dir)
    assert any("External ledger digest mismatch" in p for p in problems)


def test_missing_external_ledger_fails_closed(candidate):
    source, dest, ledger_dir = candidate
    ledger = publish(source, dest, ledger_dir)
    ledger.unlink()
    assert any("external release ledger" in p for p in verify_published(dest, ledger_dir))
    with pytest.raises(FileExistsError):
        publish(source, dest, ledger_dir)


def test_symlink_source_content_rejected(candidate, tmp_path):
    source, dest, ledger_dir = candidate
    outside = tmp_path / "outside.txt"
    outside.write_text("outside\n")
    (source / "tables" / "outside.txt").symlink_to(outside)
    with pytest.raises(ValueError, match="symlink"):
        publish(source, dest, ledger_dir)
    assert not dest.exists()


def test_ledger_cannot_be_inside_release(candidate):
    source, dest, _ = candidate
    with pytest.raises(ValueError, match="Ledger"):
        publish(source, dest, dest / "meta")


def test_preflight_rejects_incomplete_metadata(candidate):
    source, dest, ledger_dir = candidate
    (source / "provenance.yaml").unlink()
    with pytest.raises(ValueError, match="Missing provenance"):
        publish(source, dest, ledger_dir)
    assert not dest.exists()


def test_version_mismatch_rejected(candidate):
    source, dest, ledger_dir = candidate
    with pytest.raises(ValueError, match="version"):
        publish(source, dest.with_name("v0.2.0"), ledger_dir)


def test_symlink_source_directory_rejected(candidate, tmp_path):
    source, dest, ledger_dir = candidate
    shortcut = tmp_path / "source_link"
    shortcut.symlink_to(source, target_is_directory=True)
    with pytest.raises(ValueError, match="symlink"):
        publish(shortcut, dest, ledger_dir)


def test_nested_manifest_is_rejected_instead_of_silently_untracked(candidate):
    source, dest, ledger_dir = candidate
    (source / "tables" / "run_manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="Nested metadata"):
        publish(source, dest, ledger_dir)


def test_unresolved_provenance_refused(candidate):
    source, dest, ledger_dir = candidate
    path = source / "provenance.yaml"
    data = yaml.safe_load(path.read_text())
    data["git_commit"] = "FILL_IN"
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match="Unresolved provenance"):
        publish(source, dest, ledger_dir)
