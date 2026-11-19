"""
tests/test_hpc_storage.py
~~~~~~~~~~~~~~~~~~~~~~~~~
Tests for the HPC storage framework scripts.

All tests are self-contained and use tmp_path fixtures — no HPC cluster needed.
"""

from __future__ import annotations

import csv
import json
import sys
import textwrap
from pathlib import Path

import pytest
import yaml

# Make hpc_storage/scripts importable
ROOT = Path(__file__).resolve().parent.parent
HPC_SCRIPTS = ROOT / "hpc_storage" / "scripts"
sys.path.insert(0, str(HPC_SCRIPTS))

import create_project_structure as cps
import cleanup_processing as cup
import generate_manifest as gm
import register_dataset as rd
import collect_provenance as cp
import validate_results_tree as vrt


# ═══════════════════════════════════════════════════════════════════════════
# create_project_structure
# ═══════════════════════════════════════════════════════════════════════════

class TestValidation:
    def test_valid_id(self):
        cps._validate_id("x", "PROJECT001")

    def test_invalid_id_lowercase(self):
        with pytest.raises(ValueError):
            cps._validate_id("x", "project001")

    def test_invalid_id_space(self):
        with pytest.raises(ValueError):
            cps._validate_id("x", "PROJECT 001")

    def test_invalid_id_hyphen(self):
        with pytest.raises(ValueError):
            cps._validate_id("x", "PROJECT-001")

    def test_invalid_id_too_short(self):
        with pytest.raises(ValueError):
            cps._validate_id("x", "AB")

    def test_valid_version(self):
        cps._validate_version("v1.0.0")
        cps._validate_version("v2.3.14")

    def test_invalid_version_no_v(self):
        with pytest.raises(ValueError):
            cps._validate_version("1.0.0")

    def test_invalid_version_extra(self):
        with pytest.raises(ValueError):
            cps._validate_version("v1.0")


class TestCreateStructure:
    def test_top_level_dirs_created(self, tmp_path):
        cps.create_top_level(tmp_path, dry_run=False)
        assert (tmp_path / "raw_archive").is_dir()
        assert (tmp_path / "processing" / "scratch").is_dir()
        assert (tmp_path / "results").is_dir()
        assert (tmp_path / "metadata").is_dir()
        assert (tmp_path / "logs" / "scheduler").is_dir()
        assert (tmp_path / "logs" / "pipeline").is_dir()

    def test_analysis_tree_created(self, tmp_path):
        cps.create_top_level(tmp_path, dry_run=False)
        cps.create_analysis_tree(
            tmp_path, "PROJECT001", "DATASET001", "ANALYSIS001", "v1.0.0",
            dry_run=False, force=False
        )
        version_dir = tmp_path / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v1.0.0"
        assert version_dir.is_dir()
        for sub in cps.RESULT_SUBDIRS:
            assert (version_dir / sub).is_dir(), f"Missing sub-dir: {sub}"

    def test_mandatory_template_files_created(self, tmp_path):
        cps.create_top_level(tmp_path, dry_run=False)
        cps.create_analysis_tree(
            tmp_path, "PROJECT001", "DATASET001", "ANALYSIS001", "v1.0.0",
            dry_run=False, force=False
        )
        version_dir = tmp_path / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v1.0.0"
        for fname in ["provenance.yaml", "run_manifest.json", "checksums.sha256", "config_used.yaml"]:
            assert (version_dir / fname).is_file(), f"Missing: {fname}"

    def test_dry_run_creates_nothing(self, tmp_path):
        cps.create_top_level(tmp_path, dry_run=True)
        # tmp_path itself exists but no subdirs should be created
        assert not (tmp_path / "raw_archive").exists()

    def test_provenance_template_contains_ids(self, tmp_path):
        content = cps._provenance_template("PROJ001", "DSET001", "ANAL001", "v2.0.0")
        assert "PROJ001" in content
        assert "DSET001" in content
        assert "ANAL001" in content
        assert "v2.0.0" in content

    def test_manifest_template_is_valid_json(self, tmp_path):
        content = cps._manifest_template("PROJ001", "DSET001", "ANAL001", "v1.0.0")
        data = json.loads(content)
        assert data["project_id"] == "PROJ001"
        assert data["total_files"] == 0

    def test_no_overwrite_without_force(self, tmp_path):
        cps.create_top_level(tmp_path, dry_run=False)
        cps.create_analysis_tree(
            tmp_path, "PROJECT001", "DATASET001", "ANALYSIS001", "v1.0.0",
            dry_run=False, force=False
        )
        version_dir = tmp_path / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v1.0.0"
        prov = version_dir / "provenance.yaml"
        original = prov.read_text()
        prov.write_text("MODIFIED")
        # Re-create without force → should not overwrite
        cps.create_analysis_tree(
            tmp_path, "PROJECT001", "DATASET001", "ANALYSIS001", "v1.0.0",
            dry_run=False, force=False
        )
        assert prov.read_text() == "MODIFIED"

    def test_force_overwrites(self, tmp_path):
        cps.create_top_level(tmp_path, dry_run=False)
        cps.create_analysis_tree(
            tmp_path, "PROJECT001", "DATASET001", "ANALYSIS001", "v1.0.0",
            dry_run=False, force=False
        )
        version_dir = tmp_path / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v1.0.0"
        prov = version_dir / "provenance.yaml"
        prov.write_text("MODIFIED")
        cps.create_analysis_tree(
            tmp_path, "PROJECT001", "DATASET001", "ANALYSIS001", "v1.0.0",
            dry_run=False, force=True
        )
        assert prov.read_text() != "MODIFIED"


# ═══════════════════════════════════════════════════════════════════════════
# generate_manifest
# ═══════════════════════════════════════════════════════════════════════════

def _make_analysis_dir(base: Path) -> Path:
    """Create a minimal compliant analysis directory for testing."""
    adir = base / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v1.0.0"
    for sub in ["qc", "tables", "figures", "reports"]:
        (adir / sub).mkdir(parents=True, exist_ok=True)
    (adir / "tables" / "data.tsv").write_text("protein\tintensity\nP12345\t1.0\n")
    (adir / "figures" / "volcano.pdf").write_bytes(b"%PDF-1.4 fake")
    (adir / "qc" / "multiqc.html").write_text("<html>QC</html>")
    return adir


class TestGenerateManifest:
    def test_manifest_written_to_analysis_dir(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        manifest, entries = gm.generate_manifest(adir, exclude_dirs=set())
        assert manifest["total_files"] == 3
        assert manifest["total_size_bytes"] > 0
        assert len(entries) == 3

    def test_sha256_entries_are_64_hex_chars(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        _, entries = gm.generate_manifest(adir, exclude_dirs=set())
        for digest, _ in entries:
            assert len(digest) == 64
            assert all(c in "0123456789abcdef" for c in digest)

    def test_categories_mapped_correctly(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        manifest, _ = gm.generate_manifest(adir, exclude_dirs=set())
        categories = {f["path"].split("/")[0] for f in manifest["files"]}
        assert "tables" in categories
        assert "figures" in categories
        assert "qc" in categories

    def test_checksums_file_written(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        _, entries = gm.generate_manifest(adir, exclude_dirs=set())
        chk = adir / "checksums.sha256"
        gm.write_checksums_file(chk, entries)
        assert chk.is_file()
        content = chk.read_text()
        assert "sha256sum --check" in content
        for digest, path in entries:
            assert digest in content

    def test_gitkeep_excluded(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        (adir / "qc" / ".gitkeep").write_text("")
        manifest, entries = gm.generate_manifest(adir, exclude_dirs=set())
        paths = [e[1] for e in entries]
        assert not any(".gitkeep" in p for p in paths)

    def test_exclude_dir_matches_relative_path_only(self, tmp_path):
        """exclude_dir should not accidentally skip files when a parent path segment matches."""
        # Build a path like /tmp/pytest-xxx/results/PROJECT001/...
        # The 'tmp' component is in the absolute path.
        # With the old bug, --exclude-dir tmp would skip all files under /tmp/.
        adir = _make_analysis_dir(tmp_path)
        # Sanity: "tmp" is likely in tmp_path.parts (e.g. /tmp/pytest-of-runner/...)
        assert any("tmp" in p.lower() for p in str(tmp_path).split("/"))
        # With exclude_dirs={"tmp"} and the fix, no files should be skipped
        # because 'tmp' is not a relative sub-directory of adir.
        manifest, entries = gm.generate_manifest(adir, exclude_dirs={"tmp"})
        assert len(entries) == 3  # same count as without exclusion

    def test_exclude_dir_removes_matching_subdir(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        manifest, entries = gm.generate_manifest(adir, exclude_dirs={"qc"})
        paths = [e[1] for e in entries]
        assert not any(p.startswith("qc/") or p == "qc" for p in paths)

    def test_project_id_inferred_from_path(self, tmp_path):
        adir = _make_analysis_dir(tmp_path)
        manifest, _ = gm.generate_manifest(adir, exclude_dirs=set())
        assert manifest["project_id"] == "PROJECT001"
        assert manifest["dataset_id"] == "DATASET001"
        assert manifest["analysis_id"] == "ANALYSIS001"
        assert manifest["pipeline_version"] == "v1.0.0"


# ═══════════════════════════════════════════════════════════════════════════
# validate_results_tree
# ═══════════════════════════════════════════════════════════════════════════

def _make_compliant_dir(base: Path, status: str = "FINALIZED") -> Path:
    """Create a fully compliant analysis directory."""
    adir = base / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "v1.0.0"
    for sub in vrt.REQUIRED_SUBDIRS:
        (adir / sub).mkdir(parents=True, exist_ok=True)

    prov = {
        "schema_version": "1.0",
        "project_id": "PROJECT001",
        "dataset_id": "DATASET001",
        "analysis_id": "ANALYSIS001",
        "pipeline_version": "v1.0.0",
        "execution_timestamp": "2024-01-01T00:00:00Z",
        "operator": "testuser",
        "scheduler_job_id": "99999",
        "software": {"nextflow": "23.10.0"},
        "git_commit": "abc123",
        "command": "nextflow run ...",
        "inputs": {"raw_files": []},
        "output_directory": str(adir),
        "status": status,
    }
    (adir / "provenance.yaml").write_text(yaml.dump(prov))


    # Create a real result file.
    (adir / "tables" / "data.tsv").write_text(
        "feature\tvalue\nP12345\t1.0\n"
    )

    # Write configuration before generating checksums.
    (adir / "config_used.yaml").write_text(
        "pipeline_version: v1.0.0\n"
    )

    # Generate real hashes, sizes, and file-count totals.
    manifest, entries = gm.generate_manifest(
        adir, exclude_dirs=set()
    )

    (adir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2)
    )

    gm.write_checksums_file(
        adir / "checksums.sha256", entries
    )

    return adir


class TestValidateResultsTree:
    def test_compliant_dir_all_pass(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        passed, failed = vrt.validate_analysis_dir(adir)
        assert failed == 0
        assert passed > 0

    def test_missing_provenance_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        (adir / "provenance.yaml").unlink()
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_missing_manifest_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        (adir / "run_manifest.json").unlink()
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_missing_subdir_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        import shutil
        shutil.rmtree(adir / "qc")
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_scratch_file_in_results_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        (adir / "tables" / "temp_output.tmp").write_text("scratch")
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_running_status_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path, status="RUNNING")
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_invalid_manifest_json_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        (adir / "run_manifest.json").write_text("{invalid json")
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_manifest_json_list_not_dict_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        (adir / "run_manifest.json").write_text("[1, 2, 3]")
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_invalid_provenance_yaml_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        (adir / "provenance.yaml").write_text(": invalid: yaml: [")
        _, failed = vrt.validate_analysis_dir(adir)
        assert failed > 0

    def test_checksums_file_blank_lines_only_fails(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        # Write a checksums file that has the header comments but only blank data lines
        (adir / "checksums.sha256").write_text(
            "# SHA-256 checksums\n# Generated: 2024-01-01\n\n  \n"
        )
        results = vrt.check_checksums_file(adir)
        failures = [r for r in results if not r.passed]
        assert failures

    def test_directory_naming_valid(self, tmp_path):
        adir = _make_compliant_dir(tmp_path)
        results = vrt.check_directory_naming(adir)
        failures = [r for r in results if not r.passed]
        assert not failures

    def test_directory_naming_bad_version(self, tmp_path):
        adir = tmp_path / "results" / "PROJECT001" / "DATASET001" / "ANALYSIS001" / "bad_ver"
        adir.mkdir(parents=True)
        results = vrt.check_directory_naming(adir)
        failures = [r for r in results if not r.passed]
        assert any("pipeline_version" in f.message for f in failures)

    def test_find_analysis_dirs(self, tmp_path):
        _make_compliant_dir(tmp_path)
        project_dir = tmp_path / "results" / "PROJECT001"
        found = vrt.find_analysis_dirs(project_dir)
        assert len(found) == 1


# ═══════════════════════════════════════════════════════════════════════════
# register_dataset
# ═══════════════════════════════════════════════════════════════════════════

class TestRegisterDataset:
    def test_register_new_dataset(self, tmp_path):
        registry = tmp_path / "metadata" / "dataset_registry.csv"
        registry.parent.mkdir(parents=True)
        # Write header
        with registry.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rd.REGISTRY_FIELDS)
            writer.writeheader()

        rows = rd._read_registry(registry)
        assert not rd._dataset_exists(rows, "DATASET001", "HeLa_rep1")

        new_row = {
            "dataset_id": "DATASET001",
            "project_id": "PROJECT001",
            "sample_id": "HeLa_rep1",
            "condition": "T0",
            "replicate": "1",
            "raw_file_path": "raw_archive/PROJECT001/DATASET001/file.raw",
            "acquisition_batch": "BATCH001",
            "instrument": "Exploris",
            "processing_status": "REGISTERED",
            "analysis_id": "",
            "pipeline_version": "",
            "result_path": "",
            "last_updated": "2024-01-01T00:00:00Z",
        }
        rows.append(new_row)
        rd._write_registry(registry, rows)

        reloaded = rd._read_registry(registry)
        assert len(reloaded) == 1
        assert reloaded[0]["dataset_id"] == "DATASET001"

    def test_duplicate_detection(self, tmp_path):
        registry = tmp_path / "dataset_registry.csv"
        rows = [
            {k: "X" for k in rd.REGISTRY_FIELDS}
            | {"dataset_id": "DATASET001", "sample_id": "S1"}
        ]
        rd._write_registry(registry, rows)
        reloaded = rd._read_registry(registry)
        assert rd._dataset_exists(reloaded, "DATASET001", "S1")
        assert not rd._dataset_exists(reloaded, "DATASET001", "S2")

    def test_empty_registry_returns_empty_list(self, tmp_path):
        registry = tmp_path / "nonexistent.csv"
        assert rd._read_registry(registry) == []


# ═══════════════════════════════════════════════════════════════════════════
# collect_provenance
# ═══════════════════════════════════════════════════════════════════════════

def _make_prov_file(path: Path, project: str, dataset: str, analysis: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = {
        "schema_version": "1.0",
        "project_id": project,
        "dataset_id": dataset,
        "analysis_id": analysis,
        "pipeline_version": "v1.0.0",
        "execution_timestamp": "2024-01-01T00:00:00Z",
        "operator": "testuser",
        "status": "FINALIZED",
        "software": {"container_image": "mylab/img:v1"},
        "git_commit": "abc123",
        "inputs": {"config_file": "configs/x.yaml"},
        "output_directory": str(path.parent),
        "notes": "",
    }
    path.write_text(yaml.dump(data))


class TestCollectProvenance:
    def test_collects_multiple_provenance_files(self, tmp_path):
        _make_prov_file(
            tmp_path / "results" / "P001" / "D001" / "A001" / "v1.0.0" / "provenance.yaml",
            "P001", "D001", "A001"
        )
        _make_prov_file(
            tmp_path / "results" / "P001" / "D002" / "A001" / "v1.0.0" / "provenance.yaml",
            "P001", "D002", "A001"
        )
        project_dir = tmp_path / "results" / "P001"
        records = cp.collect_all_provenance(project_dir)
        assert len(records) == 2

    def test_project_index_has_correct_total(self, tmp_path):
        _make_prov_file(
            tmp_path / "results" / "P001" / "D001" / "A001" / "v1.0.0" / "provenance.yaml",
            "P001", "D001", "A001"
        )
        project_dir = tmp_path / "results" / "P001"
        records = cp.collect_all_provenance(project_dir)
        index = cp.build_project_index(project_dir, records)
        assert index["total_analyses"] == 1
        assert index["project_id"] == "P001"
        assert index["analyses"][0]["analysis_id"] == "A001"

    def test_registry_updated_with_new_analyses(self, tmp_path):
        _make_prov_file(
            tmp_path / "results" / "P001" / "D001" / "A001" / "v1.0.0" / "provenance.yaml",
            "P001", "D001", "A001"
        )
        registry = tmp_path / "metadata" / "analysis_registry.csv"
        registry.parent.mkdir(parents=True)
        with registry.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=cp.ANALYSIS_FIELDS)
            writer.writeheader()

        records = cp.collect_all_provenance(tmp_path / "results" / "P001")
        cp.update_analysis_registry(registry, records)
        reloaded = cp._read_registry(registry)
        assert len(reloaded) == 1
        assert reloaded[0]["analysis_id"] == "A001"

    def test_no_duplicate_in_registry(self, tmp_path):
        _make_prov_file(
            tmp_path / "results" / "P001" / "D001" / "A001" / "v1.0.0" / "provenance.yaml",
            "P001", "D001", "A001"
        )
        registry = tmp_path / "metadata" / "analysis_registry.csv"
        registry.parent.mkdir(parents=True)
        with registry.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=cp.ANALYSIS_FIELDS)
            writer.writeheader()

        records = cp.collect_all_provenance(tmp_path / "results" / "P001")
        cp.update_analysis_registry(registry, records)
        # Run again — should not add duplicate
        cp.update_analysis_registry(registry, records)
        reloaded = cp._read_registry(registry)
        assert len(reloaded) == 1

    def test_non_dict_provenance_is_skipped(self, tmp_path):
        prov_file = tmp_path / "results" / "P001" / "D001" / "A001" / "v1.0.0" / "provenance.yaml"
        prov_file.parent.mkdir(parents=True, exist_ok=True)
        # Write a YAML list instead of a mapping
        prov_file.write_text("- item1\n- item2\n")
        records = cp.collect_all_provenance(tmp_path / "results" / "P001")
        assert len(records) == 0


# ═══════════════════════════════════════════════════════════════════════════
# cleanup_processing
# ═══════════════════════════════════════════════════════════════════════════

class TestCleanupProcessing:
    def _make_job_dir(self, base: Path, name: str, age_days: int = 10) -> Path:
        job_dir = base / "job_runs" / "PROJECT001" / name
        job_dir.mkdir(parents=True, exist_ok=True)
        (job_dir / "work.txt").write_text("temp")
        # Backdate mtime
        import time
        mtime = time.time() - age_days * 86400
        import os
        os.utime(job_dir, (mtime, mtime))
        return job_dir

    def test_old_job_dir_collected(self, tmp_path):
        self._make_job_dir(tmp_path, "ANALYSIS001_99999", age_days=10)
        targets = cup.collect_job_dirs(tmp_path, min_age_days=7)
        assert len(targets) == 1

    def test_recent_job_dir_not_collected(self, tmp_path):
        self._make_job_dir(tmp_path, "ANALYSIS001_11111", age_days=2)
        targets = cup.collect_job_dirs(tmp_path, min_age_days=7)
        assert len(targets) == 0

    def test_protected_dir_skipped(self, tmp_path):
        job_dir = self._make_job_dir(tmp_path, "ANALYSIS001_22222", age_days=10)
        (job_dir / cup.PROTECTED_SENTINEL).write_text("")
        targets = cup.collect_job_dirs(tmp_path, min_age_days=7)
        assert len(targets) == 0

    def test_dry_run_does_not_delete(self, tmp_path):
        job_dir = self._make_job_dir(tmp_path, "ANALYSIS001_33333", age_days=10)
        deleted, failed = cup.delete_targets([job_dir], tmp_path, dry_run=True)
        assert deleted == 0
        assert job_dir.is_dir()

    def test_force_deletes_dir(self, tmp_path):
        job_dir = self._make_job_dir(tmp_path, "ANALYSIS001_44444", age_days=10)
        deleted, failed = cup.delete_targets([job_dir], tmp_path, dry_run=False)
        assert deleted == 1
        assert not job_dir.exists()

    def test_refuses_to_delete_outside_processing_dir(self, tmp_path):
        outside = tmp_path.parent / "results"
        outside.mkdir(exist_ok=True)
        deleted, failed = cup.delete_targets([outside], tmp_path, dry_run=False)
        assert failed == 1
        assert outside.exists()

    def test_scratch_dirs_collected(self, tmp_path):
        scratch = tmp_path / "scratch" / "tmpfile123"
        scratch.mkdir(parents=True)
        targets = cup.collect_scratch_dirs(tmp_path)
        assert len(targets) == 1

    def test_is_under(self, tmp_path):
        child = tmp_path / "a" / "b"
        child.mkdir(parents=True)
        assert cup._is_under(child, tmp_path)
        assert not cup._is_under(tmp_path.parent, tmp_path)
