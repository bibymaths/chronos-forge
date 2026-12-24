#!/usr/bin/env python3
"""Tests for etl/db_write.py.

Covers:
  1. Local write of a schema-2.0 layer dir (no API).
  2. Index mismatch raises ValueError.
  3. Timepoint column mismatch raises ValueError.
  4. API POST via HTTP mock using the ``responses`` library (legacy opt-in only).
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
from apps.api.contracts.bundle import bundle_paths_for, read_layer_dir
from apps.api.contracts.layers import ContractError
from etl.db_write import _post_to_api, _write_local, build_layer_payload, main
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
        out_prefix=str(tmp_path / "protein"),
        study_type="protein",
    )
    lfc_path = tmp_path / "protein_logFC_matrix.csv"
    padj_path = tmp_path / "protein_padj_matrix.csv"
    return lfc_path, padj_path


# -- local write -------------------------------------------------------


def _args(lfc_path, padj_path, outdir=None, layer="protein", extra=()):
    a = ["--lfc_matrix", str(lfc_path), "--padj_matrix", str(padj_path),
         "--study_id", "STUDY001", "--layer", layer]
    if outdir is not None:
        a += ["--outdir", str(outdir)]
    return a + list(extra)


class TestLocalWrite:
    def test_local_writes_v2_layer_dir(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        outdir = tmp_path / "studies"
        main(_args(lfc_path, padj_path, outdir))
        d = outdir / "STUDY001" / "protein"
        for n in ("logFC_matrix.csv", "padj_matrix.csv", "feature_metadata.tsv", "layer.json"):
            assert (d / n).is_file()
        assert not (d / "meta.json").exists()
        meta = json.loads((d / "layer.json").read_text())
        assert meta["layer_id"] == "protein"
        assert "T60" in meta["timepoints"]

    def test_local_refuses_existing_layer_dir(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        outdir = tmp_path / "studies"
        main(_args(lfc_path, padj_path, outdir))
        with pytest.raises(FileExistsError):
            main(_args(lfc_path, padj_path, outdir))

    def test_layer_mismatch_rejected(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        with pytest.raises(ContractError, match="layer"):
            main(_args(lfc_path, padj_path, tmp_path / "s", layer="rna"))
        assert not (tmp_path / "s").exists()

    def test_organism_mismatch_rejected(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        with pytest.raises(ContractError, match="organism"):
            main(_args(lfc_path, padj_path, tmp_path / "s", extra=["--organism", "Mus musculus"]))
        main(_args(lfc_path, padj_path, tmp_path / "s", extra=["--organism", "Homo sapiens"]))

    def test_missing_sidecar_errors(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        bundle_paths_for(lfc_path)["feature_md"].unlink()
        with pytest.raises(FileNotFoundError, match="feature_metadata"):
            main(_args(lfc_path, padj_path, tmp_path / "s"))

    def test_explicit_sidecar_paths(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        p = bundle_paths_for(lfc_path)
        main(_args(lfc_path, padj_path, tmp_path / "s", extra=[
            "--layer_json", str(p["meta"]), "--feature_metadata", str(p["feature_md"])]))
        assert (tmp_path / "s" / "STUDY001" / "protein" / "layer.json").is_file()


class TestPayload:
    def test_nan_to_none_and_strict_json(self, tmp_path, matrix_pair):
        lfc_path, padj_path = matrix_pair
        outdir = tmp_path / "studies"
        main(_args(lfc_path, padj_path, outdir))
        b = read_layer_dir(outdir / "STUDY001" / "protein")
        padj = b.padj.copy()
        padj.iloc[0, 1] = np.nan
        b2 = type(b)(b.meta, b.lfc, padj, b.feature_md)
        payload = build_layer_payload(b2, "STUDY001")
        assert payload["schema_version"] == "2.0"
        assert payload["layer"] == "protein"
        assert payload["padj"][0][1] is None
        assert payload["features"] == list(b.lfc.index)
        assert [m["feature_id"] for m in payload["feature_metadata"]] == payload["features"]
        json.dumps(payload, allow_nan=False)


# -- API POST ----------------------------------------------------------


def test_http_upload_refused_without_opt_in(tmp_path, matrix_pair, monkeypatch):
    """chronosptm has no POST layer endpoint, so API mode needs an explicit opt-in."""
    lfc_path, padj_path = matrix_pair
    monkeypatch.setenv("API_BASE_URL", "http://test-api")
    monkeypatch.setenv("API_TOKEN", "tok123")
    monkeypatch.delenv("CHRONOSFORGE_LEGACY_UPLOAD", raising=False)
    with pytest.raises(SystemExit, match="does not exist in chronosptm"):
        main(_args(lfc_path, padj_path))


class TestApiPost:
    @pytest.fixture(autouse=True)
    def _legacy_upload_opt_in(self, monkeypatch):
        monkeypatch.setenv("CHRONOSFORGE_LEGACY_UPLOAD", "1")

    def test_post_success(self, tmp_path, matrix_pair, monkeypatch):
        """A 201 response from the API completes without error."""
        import responses as resp_lib

        lfc_path, padj_path = matrix_pair
        url = "http://test-api/api/v1/studies/STUDY001/layers/protein"

        monkeypatch.setenv("API_BASE_URL", "http://test-api")
        monkeypatch.setenv("API_TOKEN", "tok123")

        with resp_lib.RequestsMock() as rsps:
            rsps.add(resp_lib.POST, url, json={"ok": True}, status=201)
            main(_args(lfc_path, padj_path))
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


    def test_payload_parity(self, tmp_path, matrix_pair, monkeypatch):
        import responses as resp_lib

        lfc_path, padj_path = matrix_pair
        monkeypatch.delenv("API_BASE_URL", raising=False)
        monkeypatch.delenv("API_TOKEN", raising=False)
        main(_args(lfc_path, padj_path, tmp_path / "A"))
        expected = build_layer_payload(
            read_layer_dir(tmp_path / "A" / "STUDY001" / "protein"), "STUDY001")

        monkeypatch.setenv("API_BASE_URL", "http://test-api")
        monkeypatch.setenv("API_TOKEN", "tok123")
        with resp_lib.RequestsMock() as rsps:
            rsps.add(resp_lib.POST, "http://test-api/api/v1/studies/STUDY001/layers/protein",
                     json={"ok": True}, status=200)
            main(_args(lfc_path, padj_path))
            req = rsps.calls[0].request
            assert req.headers["Authorization"] == "Bearer tok123"
            assert json.loads(req.body) == expected

    def test_nan_serialised_as_null(self, tmp_path, matrix_pair, monkeypatch):
        import responses as resp_lib

        lfc_path, padj_path = matrix_pair
        df = pd.read_csv(padj_path, index_col=0)
        df.iloc[0, 1] = np.nan
        df.to_csv(padj_path)
        monkeypatch.setenv("API_BASE_URL", "http://test-api")
        monkeypatch.setenv("API_TOKEN", "tok123")
        with resp_lib.RequestsMock() as rsps:
            rsps.add(resp_lib.POST, "http://test-api/api/v1/studies/STUDY001/layers/protein",
                     json={"ok": True}, status=201)
            main(_args(lfc_path, padj_path))
            body = rsps.calls[0].request.body
            body = body.decode() if isinstance(body, bytes) else body
            def _reject(c):
                raise AssertionError(f"non-JSON constant {c}")
            parsed = json.loads(body, parse_constant=_reject)  # bare NaN/Infinity would raise
            assert parsed["padj"][0][1] is None
            assert "null" in body


# -- final fix wave C2 -------------------------------------------------


def test_docstring_path_matches_etl_layout():
    import etl.db_write as dbw
    assert "results/clean/protein/protein_logFC_matrix.csv" in dbw.__doc__
    assert "ms_protein" not in dbw.__doc__


def test_explicit_sidecars_with_nonstandard_names(tmp_path, matrix_pair):
    import shutil
    lfc_path, padj_path = matrix_pair
    src = bundle_paths_for(lfc_path)
    d = tmp_path / "renamed"
    d.mkdir()
    names = {"lfc": "a.csv", "padj": "b.csv", "feature_md": "c.tsv", "meta": "d.json"}
    for k, n in names.items():
        shutil.copy(src[k], d / n)
    main(["--lfc_matrix", str(d / "a.csv"), "--padj_matrix", str(d / "b.csv"),
          "--feature_metadata", str(d / "c.tsv"), "--layer_json", str(d / "d.json"),
          "--study_id", "S", "--layer", "protein", "--outdir", str(tmp_path / "out")])
    assert (tmp_path / "out" / "S" / "protein" / "layer.json").is_file()


def test_cli_value_error_exits_2(tmp_path, matrix_pair):
    import subprocess
    lfc_path, padj_path = matrix_pair
    odd = tmp_path / "odd.csv"
    odd.write_bytes(lfc_path.read_bytes())
    env = {k: v for k, v in os.environ.items() if k not in ("API_BASE_URL", "API_TOKEN")}
    r = subprocess.run([sys.executable, str(ROOT / "etl" / "db_write.py"), "--lfc_matrix", str(odd),
                        "--padj_matrix", str(padj_path), "--study_id", "S", "--layer", "protein",
                        "--outdir", str(tmp_path / "o")], capture_output=True, text=True, env=env)
    assert r.returncode == 2 and r.stderr.startswith("error:"), r.stderr
