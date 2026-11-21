"""Synthetic MS + RNA -> combined-study integration tests."""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from apps.api.scripts.ingest_study import prepare_study_dir

ROOT = Path(__file__).resolve().parents[1]
MS_FIXTURE = ROOT / "ms_pipeline/tests/fixtures/ms"
IDMAP = ROOT / "data/idmap/ensembl_to_uniprot.tsv"


def execute(*args):
    result = subprocess.run(
        [str(arg) for arg in args],
        cwd=ROOT,
        text=True,
        capture_output=True,
        timeout=240,
        check=False,
    )
    assert result.returncode == 0, (
        f"Command failed: {args}\n"
        f"stdout:\n{result.stdout}\n"
        f"stderr:\n{result.stderr}"
    )


def test_combined_ms_rna_study(tmp_path):
    # Phase 2: real Nextflow orchestration, scientific stubs.
    nf_out = tmp_path / "nextflow"
    execute(
        "nextflow", "run", ROOT / "ms_pipeline/main.nf",
        "-profile", "test,integration_test",
        "-stub-run",
        "-work-dir", tmp_path / "work",
        "--raw_dir", MS_FIXTURE,
        "--fasta", MS_FIXTURE / "human_small.fasta",
        "--annotation", MS_FIXTURE / "annotation.csv",
        "--contrasts", MS_FIXTURE / "contrasts.csv",
        "--outdir", nf_out,
        "--phospho", "true",
    )
    ms_csv = nf_out / "ms/fold_changes.csv"
    assert ms_csv.is_file()

    # Phase 4A: actual MS ETL.
    ms_dir = tmp_path / "ms_matrices"
    ms_dir.mkdir()

    execute(
        sys.executable, ROOT / "etl/clean_to_timeseries.py",
        "--mode", "ms",
        "--input", ms_csv,
        "--baseline", "T0",
        "--study_type", "protein",
        "--out_prefix", ms_dir / "protein",
    )

    # Synthetic DESeq2 output contract for Phase 3.
    deseq_dir = tmp_path / "deseq2"
    deseq_dir.mkdir()

    pd.DataFrame({
        "gene_id": [
            "ENSG00000100906",
            "ENSG00000109320",
            "ENSG_TEST_UNMAPPED",
        ],
        "log2FoldChange": [1.25, -0.75, 0.5],
        "padj": [0.01, 0.20, 0.05],
    }).to_csv(
        deseq_dir / "T6h_vs_T0.deseq2.results.tsv",
        sep="\t",
        index=False,
    )

    # Phase 4B: actual RNA ETL, including identifier mapping.
    rna_dir = tmp_path / "rna_matrices"
    rna_dir.mkdir()

    execute(
        sys.executable, ROOT / "etl/clean_to_timeseries.py",
        "--mode", "rna",
        "--input", deseq_dir,
        "--idmap", IDMAP,
        "--baseline", "T0",
        "--out_prefix", rna_dir / "rna",
    )

    # Phase 5: run the actual combined-study assembler.
    study_parent = tmp_path / "studies"
    execute(
        sys.executable, ROOT / "apps/api/scripts/ingest_study.py",
        "--study_id", "TEST_COMBINED001",
        "--ms_dir", ms_dir,
        "--rna_dir", rna_dir,
        "--outdir", study_parent,
    )

    study = study_parent / "TEST_COMBINED001"
    manifest = json.loads((study / "study.json").read_text())

    assert manifest["study_id"] == "TEST_COMBINED001"
    assert set(manifest["layers"]) == {"ms", "rna"}
    assert manifest["layers"]["ms"]["features"] == 2
    assert manifest["layers"]["rna"]["features"] == 3
    assert manifest["combined"]["features"] == 5

    assert set(manifest["layers"]["ms"]["timepoints"]) == {
        "T0", "T60"
    }
    assert set(manifest["layers"]["rna"]["timepoints"]) == {
        "T0", "T6h"
    }

    combined_lfc = pd.read_csv(
        study / "combined/logFC_matrix.csv",
        index_col="feature_id",
    )
    combined_padj = pd.read_csv(
        study / "combined/padj_matrix.csv",
        index_col="feature_id",
    )

    assert combined_lfc.shape == (5, 4)
    assert combined_padj.shape == (5, 4)
    assert combined_lfc.index.is_unique
    assert combined_lfc.index.equals(combined_padj.index)

    assert set(combined_lfc.index) == {
        "ms:TEST_PROTEIN_1",
        "ms:TEST_PROTEIN_2",
        "rna:ENSG00000100906",
        "rna:ENSG00000109320",
        "rna:ENSG_TEST_UNMAPPED",
    }

    assert combined_lfc.loc[
        "ms:TEST_PROTEIN_1", "ms:logFC_T60"
    ] == pytest.approx(1.0)

    assert combined_lfc.loc[
        "rna:ENSG00000100906", "rna:logFC_T6h"
    ] == pytest.approx(1.25)

    assert combined_padj.loc[
        "rna:ENSG00000109320", "rna:padj_T6h"
    ] == pytest.approx(0.20)

    # Missing cross-layer measurements must stay missing.
    assert pd.isna(combined_lfc.loc[
        "ms:TEST_PROTEIN_1", "rna:logFC_T6h"
    ])
    assert pd.isna(combined_lfc.loc[
        "rna:ENSG00000100906", "ms:logFC_T60"
    ])

    # Ensure the per-layer matrices survived ingestion unchanged.
    for layer, source, prefix in [
        ("ms", ms_dir, "protein"),
        ("rna", rna_dir, "rna"),
    ]:
        for kind in ("logFC", "padj"):
            original = pd.read_csv(
                source / f"{prefix}_{kind}_matrix.csv",
                index_col="feature_id",
            )
            ingested = pd.read_csv(
                study / layer / f"{kind}_matrix.csv",
                index_col="feature_id",
            )
            pd.testing.assert_frame_equal(original, ingested)


def test_shared_identifier_remains_layer_specific(tmp_path):
    # The same UniProt identifier in MS and RNA
    # must not cause an accidental feature collision.
    for layer in ("ms", "rna"):
        folder = tmp_path / f"{layer}_input"
        folder.mkdir()

        for kind, value in [("logFC", 1.0), ("padj", 0.05)]:
            pd.DataFrame(
                {f"{kind}_T60": [value]},
                index=pd.Index(["P25963"], name="feature_id"),
            ).to_csv(folder / f"{layer}_{kind}_matrix.csv")

    study = prepare_study_dir(
        study_id="TEST_COLLISION001",
        outdir=tmp_path / "collision_studies",
        ms_dir=tmp_path / "ms_input",
        rna_dir=tmp_path / "rna_input",
    )

    combined = pd.read_csv(
        study / "combined/logFC_matrix.csv",
        index_col="feature_id",
    )

    assert len(combined) == 2
    assert combined.index.is_unique
    assert set(combined.index) == {
        "ms:P25963",
        "rna:P25963",
    }
