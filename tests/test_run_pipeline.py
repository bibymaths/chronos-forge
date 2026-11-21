"""Orchestration-level tests for run_pipeline.sh (never executes a real phase)."""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _run(tmp_path, *args):
    env = {**os.environ, "LOG_DIR": str(tmp_path), "PYTHON_BIN": sys.executable}
    return subprocess.run(
        ["bash", "run_pipeline.sh", *args],
        cwd=ROOT, env=env, capture_output=True, text=True, timeout=60,
    )


def test_phospho_layer_hard_error(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "phospho", "--dry-run")
    assert r.returncode == 2
    assert "no validated site-level (phosphosite) statistical route" in r.stderr
    assert "[DRY-RUN]" not in r.stdout


def test_protein_dry_run_wiring(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "protein",
             "--ms-time-unit", "minutes", "--dry-run")
    assert r.returncode == 0, r.stderr
    out = r.stdout
    for needle in ("ingest_study.py", "--protein-dir", "--rna-dir", "--layer_json",
                   f"--outdir {ROOT}/results", "--time-unit minutes"):
        assert needle in out, needle
    assert "uniprot_to_ensembl.tsv" not in out
    assert f"mkdir -p {ROOT}/results/clean/protein" in out
    assert f"mkdir -p {ROOT}/results/clean/rna" in out
    assert f"--outdir {ROOT}/results/db_local" in out
    assert f"--outdir {ROOT}/results/studies" in out


def test_real_mode_requires_ms_time_unit(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "protein", "--dry-run")
    assert r.returncode != 0
    assert "--ms-time-unit" in r.stderr


def test_real_mode_time_unit_not_needed_when_phase4_skipped(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "protein",
             "--skip-phases", "1,2,3,4,5", "--dry-run")
    assert r.returncode == 0, r.stderr


def test_invalid_time_unit_and_mode_rejected(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein",
             "--ms-time-unit", "weeks", "--dry-run")
    assert r.returncode != 0
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein",
             "--execution-mode", "bogus", "--dry-run")
    assert r.returncode != 0


def test_synthetic_mode_without_time_unit_ok(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein",
             "--execution-mode", "synthetic", "--dry-run")
    assert r.returncode == 0, r.stderr
    assert "--execution-mode synthetic" in r.stdout
