#!/usr/bin/env python3
"""Phase 5 tests — validate study directory preparation and ingestion.

All tests use synthetic matrix fixtures generated from Phase 4 helpers,
so they run unconditionally without requiring actual pipeline results.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
IDMAP_PATH = ROOT / "data" / "idmap" / "ensembl_to_uniprot.tsv"

import sys
sys.path.insert(0, str(ROOT))
from etl.clean_to_timeseries import ms_to_matrix, rna_to_matrix
from apps.api.scripts.ingest_study import (
    prepare_study_dir,
    validate_matrix,
    _find_matrix_pair,
    main,
)


# ── synthetic fixture helpers ────────────────────────────────────────


@pytest.fixture()
def ms_matrices_dir(tmp_path):
    """Generate synthetic MS matrices via Phase 4 ETL and return their directory."""
    proteins = ["P25963", "Q04864", "O00221", "Q13489", "Q13794"]
    rows = [
        {
            "ProteinName": prot,
            "Label": "TNF_T60 vs TNF_T0",
            "logFC": np.random.uniform(-2, 2),
            "adj.pvalue": np.random.uniform(0, 0.1),
            "issue": "",
        }
        for prot in proteins
    ]
    csv_path = tmp_path / "fold_changes.csv"
    pd.DataFrame(rows).to_csv(csv_path, index=False)

    out_dir = tmp_path / "ms_out"
    out_dir.mkdir()
    prefix = str(out_dir / "ms")
    ms_to_matrix(
        csv_path=str(csv_path),
        baseline="T0",
        out_prefix=prefix,
        study_type="protein",
    )
    return out_dir


@pytest.fixture()
def rna_matrices_dir(tmp_path):
    """Generate synthetic RNA matrices via Phase 4 ETL and return their directory."""
    idmap = pd.read_csv(IDMAP_PATH, sep="\t")
    gene_ids = list(dict.fromkeys(idmap["ensembl_gene_id"]))
    extra = [f"ENSG_UNKNOWN_{i:04d}" for i in range(20)]
    all_genes = gene_ids + extra

    contrast_dir = tmp_path / "deseq2"
    contrast_dir.mkdir()
    pd.DataFrame({
        "gene_id": all_genes,
        "log2FoldChange": np.random.uniform(-3, 3, len(all_genes)),
        "padj": np.random.uniform(0, 0.5, len(all_genes)),
    }).to_csv(contrast_dir / "T6h_vs_T0.deseq2.results.tsv", sep="\t", index=False)

    out_dir = tmp_path / "rna_out"
    out_dir.mkdir()
    prefix = str(out_dir / "rna")
    rna_to_matrix(
        contrast_dir=str(contrast_dir),
        idmap_path=str(IDMAP_PATH),
        baseline="T0",
        out_prefix=prefix,
    )
    return out_dir


@pytest.fixture()
def study_root(tmp_path, ms_matrices_dir, rna_matrices_dir):
    """Run full ingestion and return the study root directory."""
    outdir = tmp_path / "studies"
    return prepare_study_dir(
        study_id="test_study",
        outdir=outdir,
        ms_dir=ms_matrices_dir,
        rna_dir=rna_matrices_dir,
    )


# ── tests ────────────────────────────────────────────────────────────


class TestStudyDirectoryStructure:
    """The study directory must have the expected layout."""

    def test_study_root_exists(self, study_root):
        assert study_root.is_dir()

    def test_manifest_exists(self, study_root):
        assert (study_root / "study.json").is_file()

    def test_ms_layer_exists(self, study_root):
        assert (study_root / "ms" / "logFC_matrix.csv").is_file()
        assert (study_root / "ms" / "padj_matrix.csv").is_file()

    def test_rna_layer_exists(self, study_root):
        assert (study_root / "rna" / "logFC_matrix.csv").is_file()
        assert (study_root / "rna" / "padj_matrix.csv").is_file()

    def test_combined_layer_exists(self, study_root):
        assert (study_root / "combined" / "logFC_matrix.csv").is_file()
        assert (study_root / "combined" / "padj_matrix.csv").is_file()


class TestManifest:
    """study.json must contain correct metadata."""

    def test_manifest_is_valid_json(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        assert isinstance(data, dict)

    def test_manifest_study_id(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        assert data["study_id"] == "test_study"

    def test_manifest_has_created_timestamp(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        assert "created" in data
        assert len(data["created"]) > 0

    def test_manifest_has_layers(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        assert "ms" in data["layers"]
        assert "rna" in data["layers"]

    def test_manifest_layer_has_features(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        assert data["layers"]["ms"]["features"] == 5  # 5 proteins in fixture
        assert data["layers"]["rna"]["features"] > 0

    def test_manifest_layer_has_timepoints(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        assert "T0" in data["layers"]["ms"]["timepoints"]
        assert "T60" in data["layers"]["ms"]["timepoints"]

    def test_manifest_combined_count(self, study_root):
        data = json.loads((study_root / "study.json").read_text())
        ms_n = data["layers"]["ms"]["features"]
        rna_n = data["layers"]["rna"]["features"]
        assert data["combined"]["features"] == ms_n + rna_n


class TestMatrixValidation:
    """validate_matrix must accept good matrices and reject bad ones."""

    def test_valid_logfc(self, ms_matrices_dir):
        logfc_path = sorted(ms_matrices_dir.glob("*_logFC_matrix.csv"))[0]
        df = validate_matrix(logfc_path)
        assert df.index.name == "feature_id"

    def test_empty_matrix_raises(self, tmp_path):
        p = tmp_path / "empty_logFC_matrix.csv"
        pd.DataFrame(columns=["logFC_T0"]).to_csv(p, index_label="feature_id")
        with pytest.raises(ValueError, match="empty"):
            validate_matrix(p)

    def test_wrong_index_name_raises(self, tmp_path):
        p = tmp_path / "bad_logFC_matrix.csv"
        df = pd.DataFrame({"logFC_T0": [1.0]}, index=pd.Index(["P1"], name="protein"))
        df.to_csv(p)
        with pytest.raises(ValueError, match="feature_id"):
            validate_matrix(p)

    def test_bad_column_prefix_raises(self, tmp_path):
        p = tmp_path / "bad_logFC_matrix.csv"
        df = pd.DataFrame({"wrong_T0": [1.0]}, index=pd.Index(["P1"], name="feature_id"))
        df.to_csv(p)
        with pytest.raises(ValueError, match="Unexpected columns"):
            validate_matrix(p)

    def test_duplicate_features_raises(self, tmp_path):
        p = tmp_path / "dup_logFC_matrix.csv"
        df = pd.DataFrame(
            {"logFC_T0": [1.0, 2.0]},
            index=pd.Index(["P1", "P1"], name="feature_id"),
        )
        df.to_csv(p)
        with pytest.raises(ValueError, match="Duplicate"):
            validate_matrix(p)


class TestCombinedMatrix:
    """The combined matrix must merge MS and RNA features."""

    def test_combined_has_all_features(self, study_root):
        ms_lfc = pd.read_csv(study_root / "ms" / "logFC_matrix.csv", index_col=0)
        rna_lfc = pd.read_csv(study_root / "rna" / "logFC_matrix.csv", index_col=0)
        combined = pd.read_csv(study_root / "combined" / "logFC_matrix.csv", index_col=0)
        assert len(combined) == len(ms_lfc) + len(rna_lfc)

    def test_combined_columns_are_prefixed(self, study_root):
        combined = pd.read_csv(study_root / "combined" / "logFC_matrix.csv", index_col=0)
        for col in combined.columns:
            assert col.startswith("ms:") or col.startswith("rna:"), (
                f"Column '{col}' not prefixed with layer name"
            )

    def test_combined_feature_ids_are_prefixed(self, study_root):
        combined = pd.read_csv(study_root / "combined" / "logFC_matrix.csv", index_col=0)
        for fid in combined.index:
            assert fid.startswith("ms:") or fid.startswith("rna:"), (
                f"feature_id '{fid}' not prefixed with layer name"
            )

    def test_combined_index_is_unique(self, study_root):
        combined = pd.read_csv(study_root / "combined" / "logFC_matrix.csv", index_col=0)
        assert not combined.index.duplicated().any(), (
            "Combined logFC matrix has duplicate feature_ids"
        )


class TestAlignmentCheck:
    """prepare_study_dir must raise when logFC and padj matrices are misaligned."""

    def test_index_mismatch_raises(self, tmp_path, ms_matrices_dir):
        # Copy matrices to an isolated directory before tampering
        import shutil
        isolated = tmp_path / "isolated_ms"
        shutil.copytree(ms_matrices_dir, isolated)
        src = sorted(isolated.glob("*_padj_matrix.csv"))[0]
        df = pd.read_csv(src, index_col=0)
        df.index = pd.Index(
            [f"X_{i}" for i in range(len(df))], name="feature_id"
        )
        df.to_csv(src)
        with pytest.raises(ValueError, match="Index mismatch"):
            prepare_study_dir(
                study_id="bad_align",
                outdir=tmp_path / "studies",
                ms_dir=isolated,
            )

    def test_column_mismatch_raises(self, tmp_path, ms_matrices_dir):
        # Copy matrices to an isolated directory before tampering
        import shutil
        isolated = tmp_path / "isolated_ms"
        shutil.copytree(ms_matrices_dir, isolated)
        src = sorted(isolated.glob("*_padj_matrix.csv"))[0]
        df = pd.read_csv(src, index_col=0)
        df.columns = [f"padj_XTRA{i}" for i in range(len(df.columns))]
        df.to_csv(src)
        with pytest.raises(ValueError, match="Column mismatch"):
            prepare_study_dir(
                study_id="bad_cols",
                outdir=tmp_path / "studies",
                ms_dir=isolated,
            )


class TestFindMatrixPair:
    """_find_matrix_pair must locate or reject file pairs."""

    def test_missing_logfc_raises(self, tmp_path):
        (tmp_path / "x_padj_matrix.csv").touch()
        with pytest.raises(FileNotFoundError, match="logFC"):
            _find_matrix_pair(tmp_path)

    def test_missing_padj_raises(self, tmp_path):
        (tmp_path / "x_logFC_matrix.csv").touch()
        with pytest.raises(FileNotFoundError, match="padj"):
            _find_matrix_pair(tmp_path)

    def test_multiple_logfc_raises(self, tmp_path):
        (tmp_path / "a_logFC_matrix.csv").touch()
        (tmp_path / "b_logFC_matrix.csv").touch()
        (tmp_path / "x_padj_matrix.csv").touch()
        with pytest.raises(FileNotFoundError, match="Multiple"):
            _find_matrix_pair(tmp_path)

    def test_multiple_padj_raises(self, tmp_path):
        (tmp_path / "x_logFC_matrix.csv").touch()
        (tmp_path / "a_padj_matrix.csv").touch()
        (tmp_path / "b_padj_matrix.csv").touch()
        with pytest.raises(FileNotFoundError, match="Multiple"):
            _find_matrix_pair(tmp_path)


class TestSingleLayerIngestion:
    """Ingestion must work with only MS or only RNA."""

    def test_ms_only(self, tmp_path, ms_matrices_dir):
        outdir = tmp_path / "studies"
        root = prepare_study_dir(
            study_id="ms_only",
            outdir=outdir,
            ms_dir=ms_matrices_dir,
        )
        assert (root / "ms" / "logFC_matrix.csv").is_file()
        assert not (root / "rna" / "logFC_matrix.csv").exists()
        data = json.loads((root / "study.json").read_text())
        assert "ms" in data["layers"]
        assert "rna" not in data["layers"]

    def test_rna_only(self, tmp_path, rna_matrices_dir):
        outdir = tmp_path / "studies"
        root = prepare_study_dir(
            study_id="rna_only",
            outdir=outdir,
            rna_dir=rna_matrices_dir,
        )
        assert (root / "rna" / "logFC_matrix.csv").is_file()
        assert not (root / "ms" / "logFC_matrix.csv").exists()

    def test_no_layers_raises(self, tmp_path):
        with pytest.raises(ValueError, match="At least one"):
            prepare_study_dir(
                study_id="empty",
                outdir=tmp_path / "studies",
            )


class TestCLI:
    """The CLI entry point must work end-to-end."""

    def test_main_creates_study(self, tmp_path, ms_matrices_dir, rna_matrices_dir):
        outdir = tmp_path / "cli_studies"
        root = main([
            "--study_id", "cli_test",
            "--ms_dir", str(ms_matrices_dir),
            "--rna_dir", str(rna_matrices_dir),
            "--outdir", str(outdir),
        ])
        assert root.is_dir()
        assert (root / "study.json").is_file()
