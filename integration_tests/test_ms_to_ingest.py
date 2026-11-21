"""Container-free MS -> ETL -> local ingestion integration test."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "ms_pipeline" / "tests" / "fixtures" / "ms"


def run_command(args, env=None):
    result = subprocess.run(
        [str(arg) for arg in args],
        cwd=ROOT,
        env=env,
        text=True,
        capture_output=True,
        timeout=240,
        check=False,
    )
    assert result.returncode == 0, (
        f"Command failed: {args}\n"
        f"STDOUT:\n{result.stdout}\n"
        f"STDERR:\n{result.stderr}"
    )


def test_ms_to_etl_to_local_ingestion(tmp_path):
    # Stage 1: Execute actual Nextflow orchestration with stubs.
    output = tmp_path / "results"
    work = tmp_path / "work"

    run_command([
        "nextflow", "run", ROOT / "ms_pipeline" / "main.nf",
        "-profile", "test,integration_test",
        "-stub-run",
        "-work-dir", work,
        "--raw_dir", FIXTURE,
        "--fasta", FIXTURE / "human_small.fasta",
        "--annotation", FIXTURE / "annotation.csv",
        "--contrasts", FIXTURE / "contrasts.csv",
        "--outdir", output,
        "--phospho", "true",
    ])

    fold_changes = output / "ms" / "fold_changes.csv"
    assert fold_changes.is_file()

    df = pd.read_csv(fold_changes)
    assert len(df) == 2
    assert set(df["ProteinName"]) == {
        "TEST_PROTEIN_1", "TEST_PROTEIN_2"
    }

    # Stage 2: Execute real Python ETL.
    clean_dir = output / "clean"
    clean_dir.mkdir(parents=True)
    prefix = clean_dir / "ms_protein"

    run_command([
        sys.executable, ROOT / "etl" / "clean_to_timeseries.py",
        "--mode", "ms",
        "--input", fold_changes,
        "--baseline", "T0",
        "--study_type", "protein",
        "--out_prefix", prefix,
    ])

    lfc_file = clean_dir / "ms_protein_logFC_matrix.csv"
    padj_file = clean_dir / "ms_protein_padj_matrix.csv"

    lfc = pd.read_csv(lfc_file, index_col="feature_id")
    padj = pd.read_csv(padj_file, index_col="feature_id")

    assert list(lfc.columns) == ["logFC_T0", "logFC_T60"]
    assert list(padj.columns) == ["padj_T0", "padj_T60"]
    assert lfc.index.equals(padj.index)

    assert (lfc["logFC_T0"] == 0.0).all()
    assert (padj["padj_T0"] == 1.0).all()

    layer_json = json.loads((clean_dir / "ms_protein_layer.json").read_text())
    assert layer_json["layer_id"] == "protein"
    assert layer_json["timepoints"] == ["T0", "T60"]
    assert layer_json["execution_mode"] == "synthetic"

    assert lfc.loc["TEST_PROTEIN_1", "logFC_T60"] == pytest.approx(1.0)
    assert lfc.loc["TEST_PROTEIN_2", "logFC_T60"] == pytest.approx(-0.4)
    assert padj.loc["TEST_PROTEIN_1", "padj_T60"] == pytest.approx(0.01)
    assert padj.loc["TEST_PROTEIN_2", "padj_T60"] == pytest.approx(0.20)

    # Stage 3: Execute real local ingestion, never remote API.
    env = os.environ.copy()
    env.pop("API_BASE_URL", None)
    env.pop("API_TOKEN", None)
    env["PYTHONPATH"] = str(ROOT)

    studies_dir = output / "studies"

    run_command([
        sys.executable, ROOT / "etl" / "db_write.py",
        "--lfc_matrix", lfc_file,
        "--padj_matrix", padj_file,
        "--study_id", "TEST001",
        "--layer", "protein",
        "--organism", "Homo sapiens",
        "--outdir", studies_dir,
    ], env=env)

    study_dir = studies_dir / "TEST001" / "protein"
    meta = json.loads((study_dir / "layer.json").read_text())
    assert not (study_dir / "meta.json").exists()

    assert meta["layer_id"] == "protein"
    assert meta["timepoints"] == ["T0", "T60"]
    assert meta["execution_mode"] == "synthetic"

    pd.testing.assert_frame_equal(
        lfc,
        pd.read_csv(study_dir / "logFC_matrix.csv", index_col="feature_id"),
    )
    pd.testing.assert_frame_equal(
        padj,
        pd.read_csv(study_dir / "padj_matrix.csv", index_col="feature_id"),
    )
