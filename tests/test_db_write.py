#!/usr/bin/env python3
"""Tests for etl/db_write.py.

Covers:
  1. Happy-path local write (no API).
  2. Index mismatch raises ValueError.
  3. Timepoint column mismatch raises ValueError.
  4. API POST via HTTP mock using the ``responses`` library.
  5. API_BASE_URL set but API_TOKEN missing exits with an error.
"""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent

import sys
sys.path.insert(0, str(ROOT))
from etl.db_write import _post_to_api, _write_local, main
from etl.clean_to_timeseries import ms_to_matrix


# -- fixtures ----------------------------------------------------------


@pytest.fixture()
def matrix_pair(tmp_path):
    """Return (lfc_path, padj_path) for a small valid MS matrix pair."""
    rng = np.random.default_rng(seed=42)
    proteins = ["P25963", "Q04864", "O00221", "Q13489", "Q13794"]
    rows = [
        {
            "ProteinName": p,
            "Label": "TNF_T60 vs TNF_T0",
            "logFC": float(rng.uniform(-2, 2)),
            "adj.pvalue": float(rng.uniform(0, 0.1)),
            "issue": "",
        }
        for p in proteins
    ]
    csv_path = tmp_path / "fold_changes.csv"
    pd.DataFrame(rows).to_csv(csv_path, index=False)
    ms_to_matrix(
        csv_path=str(csv_path),
        baseline="T0",
        out_prefix=str(tmp_path / "ms"),
        study_type="protein",
    )
    lfc_path = tmp_path / "ms_logFC_matrix.csv"
    padj_path = tmp_path / "ms_padj_matrix.csv"
    return lfc_path, padj_path


# -- local write -------------------------------------------------------


class TestLocalWrite:
    def test_happy_path_creates_files(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        outdir = tmp_path / "studies"
        main([
            "--lfc_matrix", str(lfc_path),
            "--padj_matrix", str(padj_path),
            "--study_id", "STUDY001",
            "--layer", "protein",
            "--outdir", str(outdir),
        ])
        layer_dir = outdir / "STUDY001" / "protein"
        assert (layer_dir / "logFC_matrix.csv").is_file()
        assert (layer_dir / "padj_matrix.csv").is_file()
        assert (layer_dir / "meta.json").is_file()

    def test_meta_json_contents(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        outdir = tmp_path / "studies"
        main([
            "--lfc_matrix", str(lfc_path),
            "--padj_matrix", str(padj_path),
            "--study_id", "STUDY001",
            "--layer", "protein",
            "--outdir", str(outdir),
        ])
        meta = json.loads(
            (outdir / "STUDY001" / "protein" / "meta.json").read_text()
        )
        assert meta["study_id"] == "STUDY001"
        assert meta["layer"] == "protein"
        assert meta["features"] == 5
        assert "T0" in meta["timepoints"]
        assert "T60" in meta["timepoints"]

    def test_written_logfc_matrix_readable(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        outdir = tmp_path / "studies"
        main([
            "--lfc_matrix", str(lfc_path),
            "--padj_matrix", str(padj_path),
            "--study_id", "STUDY001",
            "--layer", "protein",
            "--outdir", str(outdir),
        ])
        df = pd.read_csv(
            outdir / "STUDY001" / "protein" / "logFC_matrix.csv", index_col=0
        )
        assert df.index.name == "feature_id"
        assert len(df) == 5


# -- alignment validation ----------------------------------------------


class TestAlignmentValidation:
    def test_index_mismatch_raises(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        # Tamper the padj index
        df = pd.read_csv(padj_path, index_col=0)
        df.index = pd.Index([f"X_{i}" for i in range(len(df))], name="feature_id")
        df.to_csv(padj_path)
        with pytest.raises(ValueError, match="index mismatch"):
            main([
                "--lfc_matrix", str(lfc_path),
                "--padj_matrix", str(padj_path),
                "--study_id", "BAD",
                "--layer", "protein",
            ])

    def test_timepoint_column_mismatch_raises(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        # Tamper the padj columns
        df = pd.read_csv(padj_path, index_col=0)
        df.columns = [f"padj_XTRA{i}" for i in range(len(df.columns))]
        df.to_csv(padj_path)
        with pytest.raises(ValueError, match="[Tt]imepoint column mismatch"):
            main([
                "--lfc_matrix", str(lfc_path),
                "--padj_matrix", str(padj_path),
                "--study_id", "BAD",
                "--layer", "protein",
            ])

    def test_missing_lfc_file_raises(self, tmp_path, matrix_pair):
        _, padj_path = matrix_pair
        with pytest.raises((FileNotFoundError, ValueError)):
            main([
                "--lfc_matrix", str(tmp_path / "nonexistent_logFC_matrix.csv"),
                "--padj_matrix", str(padj_path),
                "--study_id", "BAD",
                "--layer", "protein",
            ])


# -- API POST ----------------------------------------------------------


class TestApiPost:
    def test_post_success(self, tmp_path, matrix_pair, monkeypatch):
        """A 201 response from the API completes without error."""
        import responses as resp_lib

        lfc_path, padj_path = matrix_pair
        url = "http://test-api/api/v1/studies/STUDY001/layers/protein"

        monkeypatch.setenv("API_BASE_URL", "http://test-api")
        monkeypatch.setenv("API_TOKEN", "tok123")

        with resp_lib.RequestsMock() as rsps:
            rsps.add(resp_lib.POST, url, json={"ok": True}, status=201)
            main([
                "--lfc_matrix", str(lfc_path),
                "--padj_matrix", str(padj_path),
                "--study_id", "STUDY001",
                "--layer", "protein",
            ])
            assert len(rsps.calls) == 1
            body = json.loads(rsps.calls[0].request.body)
            assert body["study_id"] == "STUDY001"
            assert body["layer"] == "protein"
            assert "T0" in body["timepoints"]

    def test_post_failure_raises(self, tmp_path, matrix_pair, monkeypatch):
        """A non-2xx response raises RuntimeError."""
        import responses as resp_lib

        lfc_path, padj_path = matrix_pair
        url = "http://test-api/api/v1/studies/STUDY001/layers/protein"

        monkeypatch.setenv("API_BASE_URL", "http://test-api")
        monkeypatch.setenv("API_TOKEN", "tok123")

        with resp_lib.RequestsMock() as rsps:
            rsps.add(resp_lib.POST, url, json={"error": "forbidden"}, status=403)
            with pytest.raises(RuntimeError, match="403"):
                main([
                    "--lfc_matrix", str(lfc_path),
                    "--padj_matrix", str(padj_path),
                    "--study_id", "STUDY001",
                    "--layer", "protein",
                ])

    def test_missing_api_token_exits(self, tmp_path, matrix_pair, monkeypatch):
        """API_BASE_URL set but API_TOKEN missing must call sys.exit."""
        lfc_path, padj_path = matrix_pair
        monkeypatch.setenv("API_BASE_URL", "http://test-api")
        monkeypatch.delenv("API_TOKEN", raising=False)
        with pytest.raises(SystemExit):
            main([
                "--lfc_matrix", str(lfc_path),
                "--padj_matrix", str(padj_path),
                "--study_id", "STUDY001",
                "--layer", "protein",
            ])
