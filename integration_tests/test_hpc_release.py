"""Validate a versioned, checksummed synthetic multi-omics release."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

from apps.api.scripts.ingest_study import prepare_study_dir

ROOT = Path(__file__).resolve().parents[1]


def run(*args, cwd=ROOT, check=True):
    return subprocess.run(
        [str(a) for a in args],
        cwd=cwd,
        text=True,
        capture_output=True,
        timeout=120,
        check=check,
    )


def test_hpc_release_lifecycle(tmp_path):
    base = tmp_path / "hpc_storage"
    analysis = (
        base / "results" / "PROJECT001" / "DATASET001"
        / "ANALYSIS001" / "v0.1.0"
    )

    scripts = ROOT / "hpc_storage" / "scripts"

    # 1. Create the standard versioned directory tree.
    run(
        sys.executable, scripts / "create_project_structure.py",
        "--project", "PROJECT001",
        "--dataset", "DATASET001",
        "--analysis", "ANALYSIS001",
        "--version", "v0.1.0",
        "--base-dir", base,
    )

    assert analysis.is_dir()
    assert (analysis / "exports").is_dir()
    assert (analysis / "tables").is_dir()

    # 2. Construct synthetic, layer-specific matrices.
    source = tmp_path / "sources"

    for layer, features, tp in [
        ("ms", ["P25963", "TEST_PROTEIN_2"], "T60"),
        ("rna", ["P25963", "O00221"], "T6h"),
    ]:
        folder = source / layer
        folder.mkdir(parents=True)

        idx = pd.Index(features, name="feature_id")

        pd.DataFrame({
            "logFC_T0": [0.0, 0.0],
            f"logFC_{tp}": [1.0, -0.5],
        }, index=idx).to_csv(
            folder / f"{layer}_logFC_matrix.csv"
        )

        pd.DataFrame({
            "padj_T0": [1.0, 1.0],
            f"padj_{tp}": [0.01, 0.2],
        }, index=idx).to_csv(
            folder / f"{layer}_padj_matrix.csv"
        )

    # 3. Publish through the existing study assembler.
    study = prepare_study_dir(
        study_id="TEST_COMBINED001",
        outdir=analysis / "exports" / "studies",
        ms_dir=source / "ms",
        rna_dir=source / "rna",
    )

    assert (study / "study.json").is_file()

    combined = pd.read_csv(
        study / "combined" / "logFC_matrix.csv",
        index_col="feature_id",
    )

    assert combined.shape == (4, 4)
    assert combined.index.is_unique
    assert "ms:P25963" in combined.index
    assert "rna:P25963" in combined.index

    # 4. Record accurate provenance and configuration.
    git_sha = run("git", "rev-parse", "HEAD").stdout.strip()
    assert len(git_sha) == 40

    provenance_path = analysis / "provenance.yaml"
    provenance = yaml.safe_load(provenance_path.read_text())

    provenance.update({
        "operator": "integration-test",
        "scheduler": "local",
        "scheduler_job_id": "NOT_APPLICABLE",
        "hpc_cluster": "NOT_APPLICABLE",
        "compute_node": "NOT_APPLICABLE",
        "software": {
            "python": sys.version.split()[0],
            "execution_mode": "synthetic",
            "container_image": "NOT_APPLICABLE",
        },
        "git_commit": git_sha,
        "git_branch": "NOT_APPLICABLE",
        "command": "pytest integration_tests/test_hpc_release.py",
        "inputs": {
            "raw_files": [],
            "synthetic": True,
            "scientific_processing_executed": False,
        },
        "output_directory": str(analysis),
        "status": "FINALIZED",
        "notes": "Synthetic integration test; no scientific processing.",
    })

    provenance_path.write_text(
        yaml.safe_dump(provenance, sort_keys=False)
    )

    (analysis / "config_used.yaml").write_text(
        yaml.safe_dump({
            "project_id": "PROJECT001",
            "dataset_id": "DATASET001",
            "analysis_id": "ANALYSIS001",
            "pipeline_version": "v0.1.0",
            "test_mode": True,
            "scientific_processing": False,
        })
    )

    # 5. Generate the actual SHA-256 manifest and checksum file.
    run(
        sys.executable, scripts / "generate_manifest.py",
        "--analysis-dir", analysis,
    )

    manifest = json.loads(
        (analysis / "run_manifest.json").read_text()
    )

    assert manifest["project_id"] == "PROJECT001"
    assert manifest["dataset_id"] == "DATASET001"
    assert manifest["analysis_id"] == "ANALYSIS001"
    assert manifest["pipeline_version"] == "v0.1.0"

    entries = manifest["files"]
    assert entries

    paths = {entry["path"] for entry in entries}
    assert "provenance.yaml" in paths
    assert "config_used.yaml" in paths
    assert any(p.endswith("combined/logFC_matrix.csv") for p in paths)

    # Independently verify manifest hashes and file sizes.
    for entry in entries:
        file_path = analysis / entry["path"]
        assert file_path.is_file()
        assert file_path.stat().st_size == entry["size_bytes"]
        assert hashlib.sha256(
            file_path.read_bytes()
        ).hexdigest() == entry["sha256"]

    # Verify the standard GNU SHA-256 checksum file.
    verify = run(
        "sha256sum", "--check", "checksums.sha256",
        cwd=analysis,
    )
    assert verify.returncode == 0

    # 6. Exercise the existing structural validator.
    result = run(
        sys.executable, scripts / "validate_results_tree.py",
        "--results-root", analysis,
        "--strict",
    )
    assert result.returncode == 0, result.stdout + result.stderr

    # 7. Collect project-level provenance and register analysis.
    registry = base / "metadata" / "analysis_registry.csv"
    index = base / "results" / "PROJECT001" / "project_index.json"

    run(
        sys.executable, scripts / "collect_provenance.py",
        "--project-dir", base / "results" / "PROJECT001",
        "--output", index,
        "--update-registry", registry,
    )

    project_index = json.loads(index.read_text())
    assert project_index["total_analyses"] == 1
    assert project_index["analyses"][0]["status"] == "FINALIZED"

    with registry.open(newline="") as fh:
        records = list(csv.DictReader(fh))
    assert len(records) == 1
    assert records[0]["git_commit"] == git_sha

    # 8. Negative test: corrupted data must fail SHA-256 verification.
    target = study / "ms" / "logFC_matrix.csv"
    target.write_bytes(target.read_bytes() + b"\nCORRUPTED\n")

    corrupted = run(
        "sha256sum", "--check", "checksums.sha256",
        cwd=analysis,
        check=False,
    )
    assert corrupted.returncode != 0
    assert "FAILED" in corrupted.stdout
