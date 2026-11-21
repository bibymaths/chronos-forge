"""Synthetic MS + RNA -> combined-study integration tests."""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from apps.api.contracts.bundle import LayerBundle, write_bundle
from apps.api.scripts.ingest_study import prepare_study_dir
from tests.contract_fixtures import good_layer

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
        "--protein-dir", ms_dir,
        "--rna-dir", rna_dir,
        "--outdir", study_parent,
    )

    study = study_parent / "TEST_COMBINED001"
    manifest = json.loads((study / "study.json").read_text())

    assert manifest["study_id"] == "TEST_COMBINED001"
    assert set(manifest["layers"]) == {"protein", "rna"}
    assert manifest["layers"]["protein"]["features"] == 2
    assert manifest["layers"]["rna"]["features"] == 3
    assert manifest["combined"]["features"] == 5

    assert set(manifest["layers"]["protein"]["timepoints"]) == {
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
        "protein:TEST_PROTEIN_1",
        "protein:TEST_PROTEIN_2",
        "rna:ENSG00000100906",
        "rna:ENSG00000109320",
        "rna:ENSG_TEST_UNMAPPED",
    }

    assert combined_lfc.loc[
        "protein:TEST_PROTEIN_1", "protein:logFC_T60"
    ] == pytest.approx(1.0)

    assert combined_lfc.loc[
        "rna:ENSG00000100906", "rna:logFC_T6h"
    ] == pytest.approx(1.25)

    assert combined_padj.loc[
        "rna:ENSG00000109320", "rna:padj_T6h"
    ] == pytest.approx(0.20)

    # Missing cross-layer measurements must stay missing.
    assert pd.isna(combined_lfc.loc[
        "protein:TEST_PROTEIN_1", "rna:logFC_T6h"
    ])
    assert pd.isna(combined_lfc.loc[
        "rna:ENSG00000100906", "protein:logFC_T60"
    ])

    # Ensure the per-layer matrices survived ingestion unchanged.
    for layer, source, prefix in [
        ("protein", ms_dir, "protein"),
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


def _single_bundle(layer, fid, out, **md):
    """Valid one-feature bundle for `layer`, written via write_bundle."""
    meta, lfc, padj, feature_md = good_layer(layer)
    lfc, padj, feature_md = lfc.iloc[:1], padj.iloc[:1], feature_md.iloc[:1].copy()
    for frame in (lfc, padj, feature_md):
        frame.index = pd.Index([fid], name="feature_id")
    feature_md["source_id"] = fid
    for k, v in md.items():
        feature_md[k] = v
    write_bundle(LayerBundle(meta, lfc, padj, feature_md), out)
    return out.parent


def test_shared_identifier_remains_layer_specific(tmp_path):
    # A protein accession and an RNA gene whose crosswalk is that accession
    # must not collide in the combined view.
    pdir = _single_bundle("protein", "P25963", tmp_path / "p" / "protein",
                          protein_ids="P25963")
    rdir = _single_bundle("rna", "ENSG00000100906", tmp_path / "r" / "rna",
                          ensembl_gene_id="ENSG00000100906",
                          uniprot_crosswalk="P25963", crosswalk_status="unique")
    study = prepare_study_dir(
        study_id="TEST_COLLISION001",
        outdir=tmp_path / "collision_studies",
        protein_dir=pdir,
        rna_dir=rdir,
    )
    combined = pd.read_csv(study / "combined/logFC_matrix.csv", index_col="feature_id")
    assert len(combined) == 2
    assert combined.index.is_unique
    assert set(combined.index) == {"protein:P25963", "rna:ENSG00000100906"}


def test_three_layer_study_from_stubs(tmp_path):
    # Orchestration/contract test only: every number below is a Nextflow stub
    # or synthetic fixture, not MSstats/MSstatsPTM/DESeq2 output.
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
        "--phospho_route", "msstatsptm",
    )
    protein_csv = nf_out / "ms/fold_changes.csv"
    site_csv = nf_out / "phospho/phospho_site_unadjusted.csv"
    assert protein_csv.is_file()
    assert site_csv.is_file()
    # No global profiling inputs -> no protein-adjusted estimate.
    assert not (nf_out / "phospho/phospho_site_adjusted.csv").exists()

    protein_dir = tmp_path / "protein_matrices"
    protein_dir.mkdir()
    execute(
        sys.executable, ROOT / "etl/clean_to_timeseries.py",
        "--mode", "ms",
        "--input", protein_csv,
        "--baseline", "T0",
        "--study_type", "protein",
        "--out_prefix", protein_dir / "protein",
    )

    phospho_dir = tmp_path / "phospho_matrices"
    phospho_dir.mkdir()
    execute(
        sys.executable, ROOT / "etl/clean_to_timeseries.py",
        "--mode", "phospho_site",
        "--estimand", "unadjusted",
        "--input", site_csv,
        "--baseline", "T0",
        "--out_prefix", phospho_dir / "phospho",
    )

    deseq_dir = tmp_path / "deseq2"
    deseq_dir.mkdir()
    pd.DataFrame({
        "gene_id": ["ENSG00000100906", "ENSG00000109320"],
        "log2FoldChange": [1.25, -0.75],
        "padj": [0.01, 0.20],
    }).to_csv(deseq_dir / "T6h_vs_T0.deseq2.results.tsv", sep="\t", index=False)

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

    study_parent = tmp_path / "studies"
    execute(
        sys.executable, ROOT / "apps/api/scripts/ingest_study.py",
        "--study_id", "TEST_THREE_LAYER001",
        "--protein-dir", protein_dir,
        "--phospho-dir", phospho_dir,
        "--rna-dir", rna_dir,
        "--outdir", study_parent,
    )

    study = study_parent / "TEST_THREE_LAYER001"
    manifest = json.loads((study / "study.json").read_text())
    assert set(manifest["layers"]) == {"protein", "phospho", "rna"}

    # B7: the per-row rejected-features file travels with the phospho layer.
    assert (study / "phospho/rejected_features.tsv").read_bytes() == \
        (phospho_dir / "phospho_rejected_features.tsv").read_bytes()
    assert manifest["layers"]["phospho"]["scientific_validation"] == "not_validated"

    for layer_json in (phospho_dir / "phospho_layer.json", study / "phospho/layer.json"):
        phospho_meta = json.loads(layer_json.read_text())
        assert phospho_meta["scientific_validation"] == "not_validated"
        assert phospho_meta["estimand"] == "site_abundance_unadjusted"

    combined = pd.read_csv(study / "combined/logFC_matrix.csv", index_col="feature_id")
    assert combined.index.is_unique
    protein_ids = {i.split(":", 1)[1] for i in combined.index if i.startswith("protein:")}
    phospho_ids = {i.split(":", 1)[1] for i in combined.index if i.startswith("phospho:")}
    assert protein_ids and phospho_ids
    assert protein_ids.isdisjoint(phospho_ids)
    assert {"Q04206_S536", "P25963_S32_S36"} <= phospho_ids
