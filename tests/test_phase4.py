#!/usr/bin/env python3
"""Phase 4 tests — validate ETL cleaning script and time series matrix output.

All tests use synthetic fixture data so they run unconditionally without
requiring actual pipeline results.
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
IDMAP_PATH = ROOT / "data" / "idmap" / "ensembl_to_uniprot.tsv"

# ── synthetic fixture helpers ────────────────────────────────────────

import sys
sys.path.insert(0, str(ROOT))
from apps.api.contracts.layers import ContractError
from etl.clean_to_timeseries import ms_to_matrix, parse_time_value, rna_to_matrix


@pytest.fixture()
def ms_csv(tmp_path):
    """Create a synthetic MSstats fold-change CSV."""
    rows = []
    proteins = ["P25963", "Q04864", "O00221", "Q13489", "Q13794"]
    for prot in proteins:
        rows.append({
            "ProteinName": prot,
            "Label": "TNF_T60 vs TNF_T0",
            "logFC": np.random.uniform(-2, 2),
            "adj.pvalue": np.random.uniform(0, 0.1),
            "issue": "",
        })
    df = pd.DataFrame(rows)
    p = tmp_path / "fold_changes.csv"
    df.to_csv(p, index=False)
    return p


@pytest.fixture()
def rna_contrast_dir(tmp_path):
    """Create a synthetic DESeq2 results directory with one contrast file."""
    idmap = pd.read_csv(IDMAP_PATH, sep="\t")
    gene_ids = list(dict.fromkeys(idmap["ensembl_gene_id"]))
    # Add some unmapped genes too
    extra = [f"ENSG_UNKNOWN_{i:04d}" for i in range(20)]
    all_genes = gene_ids + extra

    contrast_dir = tmp_path / "deseq2"
    contrast_dir.mkdir()

    df = pd.DataFrame({
        "gene_id": all_genes,
        "log2FoldChange": np.random.uniform(-3, 3, len(all_genes)),
        "padj": np.random.uniform(0, 0.5, len(all_genes)),
    })
    out = contrast_dir / "T6h_vs_T0.deseq2.results.tsv"
    df.to_csv(out, sep="\t", index=False)
    return contrast_dir


@pytest.fixture()
def ms_matrices(ms_csv, tmp_path):
    """Run ms_to_matrix and return (lfc, paj) DataFrames."""
    prefix = str(tmp_path / "ms_out")
    with pytest.warns(UserWarning, match="ignored"):
        b = ms_to_matrix(
            csv_path=str(ms_csv),
            idmap_path=str(IDMAP_PATH),
            baseline="T0",
            out_prefix=prefix,
            study_type="protein",
        )
    return b.lfc, b.padj


@pytest.fixture()
def rna_matrices(rna_contrast_dir, tmp_path):
    """Run rna_to_matrix and return (lfc, paj) DataFrames."""
    prefix = str(tmp_path / "rna_out")
    b = rna_to_matrix(
        contrast_dir=str(rna_contrast_dir),
        idmap_path=str(IDMAP_PATH),
        baseline="T0",
        out_prefix=prefix,
    )
    return b.lfc, b.padj


# ── tests ────────────────────────────────────────────────────────────


def test_ms_matrix_shape(ms_matrices):
    """MS logFC matrix has expected columns (logFC_T0, logFC_T60) and ProteinName index."""
    lfc, _ = ms_matrices
    assert "logFC_T0" in lfc.columns, f"Missing logFC_T0; cols={list(lfc.columns)}"
    assert "logFC_T60" in lfc.columns, f"Missing logFC_T60; cols={list(lfc.columns)}"
    assert lfc.index.name == "feature_id"
    assert len(lfc) == 5  # 5 proteins in fixture


def test_rna_matrix_shape(rna_matrices):
    """RNA logFC matrix has expected columns (logFC_T0, logFC_T6h)."""
    lfc, _ = rna_matrices
    assert "logFC_T0" in lfc.columns, f"Missing logFC_T0; cols={list(lfc.columns)}"
    assert "logFC_T6h" in lfc.columns, f"Missing logFC_T6h; cols={list(lfc.columns)}"
    assert lfc.index.name == "feature_id"
    assert len(lfc) > 0


def test_t0_column_is_zero(ms_matrices, rna_matrices):
    """All values in logFC_T0 must be 0.0."""
    for label, (lfc, _) in [("MS", ms_matrices), ("RNA", rna_matrices)]:
        assert (lfc["logFC_T0"] == 0.0).all(), (
            f"{label}: logFC_T0 contains non-zero values"
        )


def test_padj_t0_is_one(ms_matrices, rna_matrices):
    """All values in padj_T0 must be 1.0."""
    for label, (_, paj) in [("MS", ms_matrices), ("RNA", rna_matrices)]:
        assert (paj["padj_T0"] == 1.0).all(), (
            f"{label}: padj_T0 contains non-1.0 values"
        )


def test_no_duplicate_feature_ids(ms_matrices, rna_matrices):
    """Matrix index must be unique (no duplicate feature_ids)."""
    for label, (lfc, paj) in [("MS", ms_matrices), ("RNA", rna_matrices)]:
        assert lfc.index.is_unique, f"{label}: logFC matrix has duplicate feature_ids"
        assert paj.index.is_unique, f"{label}: padj matrix has duplicate feature_ids"


def _write_deseq(tmp_path, rows, name="T6h_vs_T0.deseq2.results.tsv"):
    d = tmp_path / "deseq_case"
    d.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(d / name, sep="\t", index=False)
    return d


def _rna(d, **kw):
    return rna_to_matrix(str(d), str(IDMAP_PATH), "T0", None, **kw)


def test_rna_feature_ids_are_source_ensembl(rna_contrast_dir, rna_matrices):
    lfc, _ = rna_matrices
    src = pd.read_csv(rna_contrast_dir / "T6h_vs_T0.deseq2.results.tsv", sep="\t")
    assert set(lfc.index) == set(src["gene_id"])


def test_rna_crosswalk_in_metadata(rna_contrast_dir):
    b = _rna(rna_contrast_dir)
    fmd = b.feature_md
    assert fmd.loc["ENSG00000100906", "uniprot_crosswalk"] == "P25963"
    assert fmd.loc["ENSG00000100906", "gene_symbol"] == "NFKBIA"
    assert fmd.loc["ENSG00000100906", "mapping_status"] == "primary_id"
    assert fmd.loc["ENSG00000100906", "id_namespace"] == "ensembl_gene"
    assert b.meta.statistical_method == "DESeq2 (nf-core/differentialabundance)"
    assert b.meta.lfc_shrinkage == "unknown"


def test_shared_uniprot_flagged_not_collapsed(tmp_path):
    # INVENTED identifiers: two invented genes that share one invented
    # accession. (This test used to rely on data/idmap pairing NFKB2 with
    # Q04864, which is REL; that row was false and has been removed.)
    idmap = tmp_path / "invented_idmap.tsv"
    idmap.write_text(
        "ensembl_gene_id\tuniprot_id\tgene_symbol\n"
        "ENSG_INVENTED_0001\tINVENTED_ACC1\tINVENTEDA\n"
        "ENSG_INVENTED_0002\tINVENTED_ACC1\tINVENTEDB\n"
    )
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG_INVENTED_0001", "ENSG_INVENTED_0002"],
        "log2FoldChange": [1.5, -2.5], "padj": [0.01, 0.02]})
    b = rna_to_matrix(str(d), str(idmap), "T0", None)
    assert list(b.lfc.index) == ["ENSG_INVENTED_0001", "ENSG_INVENTED_0002"]
    assert b.lfc.loc["ENSG_INVENTED_0001", "logFC_T6h"] == 1.5
    assert b.lfc.loc["ENSG_INVENTED_0002", "logFC_T6h"] == -2.5
    assert (b.feature_md["shared_uniprot"] == "true").all()
    assert (b.feature_md["uniprot_crosswalk"] == "INVENTED_ACC1").all()


def test_rna_nan_padj_preserved(tmp_path):
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG00000100906", "ENSG00000109320"],
        "log2FoldChange": [1.0, 2.0], "padj": ["NA", 0.1]})
    b = _rna(d)
    assert np.isnan(b.padj.loc["ENSG00000100906", "padj_T6h"])
    assert b.padj.loc["ENSG00000109320", "padj_T6h"] == 0.1


def test_rna_duplicate_gene_rejected(tmp_path):
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG00000100906", "ENSG00000100906"],
        "log2FoldChange": [1.0, 2.0], "padj": [0.01, 0.02]})
    with pytest.raises(ValueError, match="Duplicate"):
        _rna(d)


def test_unmapped_gene_status_none(tmp_path):
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG_TEST_UNMAPPED"], "log2FoldChange": [0.5], "padj": [0.05]})
    b = _rna(d)
    row = b.feature_md.loc["ENSG_TEST_UNMAPPED"]
    assert row["crosswalk_status"] == "none"
    assert row["uniprot_crosswalk"] == "" and row["gene_symbol"] == ""
    assert row["shared_uniprot"] == "false"


def test_rna_contrast_reference_mismatch_rejected(tmp_path):
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG00000100906"], "log2FoldChange": [1.0], "padj": [0.01]},
        name="T6h_vs_T1.deseq2.results.tsv")
    with pytest.raises(ValueError, match="contrast reference"):
        _rna(d)


def test_ms_bad_csv_raises(tmp_path):
    """Passing a CSV without required columns must raise AssertionError."""
    bad = tmp_path / "bad.csv"
    pd.DataFrame({"col_a": [1], "col_b": [2]}).to_csv(bad, index=False)
    prefix = str(tmp_path / "bad_out")
    with pytest.raises(ValueError):
        ms_to_matrix(
            csv_path=str(bad),
            baseline="T0",
            out_prefix=prefix,
            study_type="protein",
        )


# ── three-layer protein bundle tests ─────────────────────────────────


def _write_ms(tmp_path, rows):
    p = tmp_path / "fc.csv"
    pd.DataFrame(rows).to_csv(p, index=False)
    return p


def _row(prot, label, lfc=1.0, padj=0.01, issue=""):
    return {"ProteinName": prot, "Label": label, "logFC": lfc, "adj.pvalue": padj, "issue": issue}


def test_ms_writes_four_sidecars(ms_csv, tmp_path):
    import json

    prefix = tmp_path / "out" / "ms"
    ms_to_matrix(str(ms_csv), baseline="T0", out_prefix=str(prefix))
    for suffix in ("_logFC_matrix.csv", "_padj_matrix.csv", "_feature_metadata.tsv", "_layer.json"):
        assert Path(f"{prefix}{suffix}").is_file(), suffix
    assert json.loads(Path(f"{prefix}_layer.json").read_text())["layer_id"] == "protein"


def test_ms_phospho_study_type_rejected(ms_csv, tmp_path):
    with pytest.raises(ValueError, match="protein-level MSstats output cannot be a phospho layer"):
        ms_to_matrix(str(ms_csv), study_type="phospho", out_prefix=str(tmp_path / "x"))


def test_ms_duplicate_rows_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0"), _row("P1", "T60_vs_T0", lfc=2.0)])
    with pytest.raises(ValueError, match="Duplicate"):
        ms_to_matrix(str(p))


def test_timepoints_numeric_order(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", f"T{t}_vs_T0") for t in (120, 30, 60)])
    b = ms_to_matrix(str(p))
    assert list(b.lfc.columns) == ["logFC_T0", "logFC_T30", "logFC_T60", "logFC_T120"]
    assert list(b.padj.columns) == ["padj_T0", "padj_T30", "padj_T60", "padj_T120"]


def test_mixed_units_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T6h_vs_T0"), _row("P1", "T30m_vs_T0")])
    with pytest.raises(ValueError, match="mixed time units"):
        ms_to_matrix(str(p))


def test_protein_group_kept_whole(tmp_path):
    p = _write_ms(tmp_path, [_row("P1;P2", "T60_vs_T0"), _row("P3", "T60_vs_T0")])
    b = ms_to_matrix(str(p))
    assert "P1;P2" in b.lfc.index
    assert b.feature_md.loc["P1;P2", "is_protein_group"] == "true"
    assert b.feature_md.loc["P1;P2", "mapping_status"] == "protein_group"
    assert b.feature_md.loc["P3", "is_protein_group"] == "false"
    assert b.feature_md.loc["P3", "mapping_status"] == "unique"


def test_real_mode_requires_time_unit(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0")])
    with pytest.raises(ContractError, match="time_unit"):
        ms_to_matrix(str(p), execution_mode="real", source_dataset="PXD000000",
                     organism="Homo sapiens", sample_enrichment="none")


def test_baseline_declared(ms_csv):
    b = ms_to_matrix(str(ms_csv))
    assert b.meta.baseline["logFC"] == "derived_zero"
    assert b.meta.execution_mode == "synthetic"
    assert b.meta.statistical_method == "MSstats::groupComparison"


def test_nan_padj_not_coerced(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0", padj=float("nan"))])
    b = ms_to_matrix(str(p))
    assert np.isnan(b.padj.loc["P1", "padj_T60"])


def test_issue_rows_excluded_and_counted(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0"), _row("P2", "T60_vs_T0", issue="oneConditionMissing")])
    b = ms_to_matrix(str(p))
    assert list(b.lfc.index) == ["P1"]
    assert b.meta.provenance["excluded_model_issues"] == 1


@pytest.mark.parametrize("tp,expected", [
    ("T60", (60.0, "minutes")),
    ("T6h", (6.0, "hours")),
    ("T30m", (30.0, "minutes")),
    ("T30min", (30.0, "minutes")),
    ("T2d", (2.0, "days")),
])
def test_parse_time_value(tp, expected):
    assert parse_time_value(tp, "minutes") == expected


def test_parse_time_value_bare_uses_default():
    assert parse_time_value("T60", "hours") == (60.0, "hours")


@pytest.mark.parametrize("bad", ["foo", "60", "Tx", "T6x"])
def test_parse_time_value_rejects(bad):
    with pytest.raises(ValueError, match="timepoint"):
        parse_time_value(bad, "minutes")


def test_conflicting_contrast_labels_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "TNF_T60 vs TNF_T0"), _row("P2", "IL1_T60 vs IL1_T0")])
    with pytest.raises(ValueError, match="conflicting contrast labels"):
        ms_to_matrix(str(p))


def test_contrast_reference_must_match_baseline(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T30")])
    with pytest.raises(ValueError, match="contrast reference"):
        ms_to_matrix(str(p), baseline="T0")


@pytest.mark.parametrize("label", ["TNF_T60 vs TNF_T0", "T60_vs_T0"])
def test_contrast_reference_accepted(tmp_path, label):
    p = _write_ms(tmp_path, [_row("P1", label)])
    assert "logFC_T60" in ms_to_matrix(str(p)).lfc.columns


def test_order_timepoints_bare_with_explicit_unit():
    from apps.api.contracts.timepoints import order_timepoints

    with pytest.raises(ValueError, match="mixed time units"):
        order_timepoints(["T0", "T60", "T6h"], "T0", "unknown")
    assert order_timepoints(["T0", "T60", "T6h"], "T0", "hours") == (
        ["T0", "T6h", "T60"], [0.0, 6.0, 60.0], "hours")


# ── final fix wave: A1/A2/A6 data-integrity ──────────────────────────


def test_ms_measured_contrast_at_baseline_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "TNF_T60 vs TNF_T0"), _row("P1", "TNF_T0 vs CTRL_T0")])
    with pytest.raises(ValueError, match="measured contrast at baseline timepoint") as ei:
        ms_to_matrix(str(p))
    assert "TNF_T0 vs CTRL_T0" in str(ei.value)


def test_rna_measured_contrast_at_baseline_rejected(tmp_path):
    rows = {"gene_id": ["ENSG00000100906"], "log2FoldChange": [1.0], "padj": [0.01]}
    _write_deseq(tmp_path, rows)
    d = _write_deseq(tmp_path, rows, name="TNF_T0_vs_T0.deseq2.results.tsv")
    with pytest.raises(ValueError, match="measured contrast at baseline timepoint") as ei:
        _rna(d)
    assert "TNF_T0_vs_T0" in str(ei.value)


def test_ms_all_rows_excluded_raises(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0", issue="oneConditionMissing")])
    with pytest.raises(ValueError, match="no rows"):
        ms_to_matrix(str(p))


def test_ms_dropped_timepoints_recorded(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0"),
                             _row("P1", "T120_vs_T0", issue="oneConditionMissing")])
    b = ms_to_matrix(str(p))
    assert list(b.lfc.columns) == ["logFC_T0", "logFC_T60"]
    assert b.meta.provenance["dropped_timepoints"] == ["T120"]


def test_ms_no_dropped_timepoints_recorded_empty(ms_csv):
    assert ms_to_matrix(str(ms_csv)).meta.provenance["dropped_timepoints"] == []


def test_ms_contrast_different_conditions_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "TNF_T60 vs CTRL_T0")])
    with pytest.raises(ValueError, match="contrast compares different conditions"):
        ms_to_matrix(str(p))


@pytest.mark.parametrize("label", ["TNF_T60 vs T0", "T60_vs_TNF_T0", "IL1_b_T60 vs IL1_b_T0"])
def test_ms_contrast_prefix_ok_when_not_both_or_equal(tmp_path, label):
    p = _write_ms(tmp_path, [_row("P1", label)])
    assert "logFC_T60" in ms_to_matrix(str(p)).lfc.columns


def test_ms_label_without_separator_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60")])
    with pytest.raises(ValueError, match="no contrast separator"):
        ms_to_matrix(str(p))


@pytest.mark.parametrize("a,b", [("T60", "T60m"), ("T1", "T1.0")])
def test_duplicate_physical_time_rejected(tmp_path, a, b):
    p = _write_ms(tmp_path, [_row("P1", f"{a}_vs_T0"), _row("P2", f"{b}_vs_T0")])
    with pytest.raises(ValueError, match="duplicate physical time"):
        ms_to_matrix(str(p), time_unit="minutes")



# ── final fix wave: B2 organism, B3 enrichment, B9 versioned Ensembl, C2 CLI ──

ETL = ROOT / "etl" / "clean_to_timeseries.py"


def test_real_mode_requires_organism(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0")])
    with pytest.raises(ValueError, match="organism"):
        ms_to_matrix(str(p), execution_mode="real", source_dataset="PXD1", time_unit="minutes",
                     sample_enrichment="none")
    assert ms_to_matrix(str(p)).meta.organism == "Homo sapiens"  # synthetic default


def test_cli_real_mode_requires_organism(tmp_path):
    import subprocess
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0")])
    base = [sys.executable, str(ETL), "--mode", "ms", "--input", str(p), "--out_prefix",
            str(tmp_path / "o"), "--execution-mode", "real", "--time-unit", "minutes",
            "--source-dataset", "PXD1", "--sample-enrichment", "none"]
    r = subprocess.run(base, capture_output=True, text=True)
    assert r.returncode == 2 and "--organism" in r.stderr
    r = subprocess.run(base + ["--organism", "Homo sapiens"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_ms_sample_enrichment_recorded(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0")])
    assert ms_to_matrix(str(p)).meta.provenance["sample_enrichment"] == "unknown"
    b = ms_to_matrix(str(p), sample_enrichment="phospho")
    assert b.meta.provenance["sample_enrichment"] == "phospho"
    with pytest.raises(ValueError, match="sample_enrichment"):
        ms_to_matrix(str(p), sample_enrichment="bogus")


def test_real_protein_from_enriched_samples_rejected(tmp_path):
    p = _write_ms(tmp_path, [_row("P1", "T60_vs_T0")])
    kw = dict(execution_mode="real", source_dataset="PXD1", time_unit="minutes", organism="Homo sapiens")
    for enr in ("phospho", "unknown"):
        with pytest.raises(ContractError, match="enriched"):
            ms_to_matrix(str(p), sample_enrichment=enr, **kw)
    assert ms_to_matrix(str(p), sample_enrichment="none", **kw).meta.execution_mode == "real"


def test_versioned_ensembl_crosswalk_and_count(tmp_path):
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG00000100906.12", "ENSG00000109320"],
        "log2FoldChange": [1.0, 2.0], "padj": [0.01, 0.02]})
    b = _rna(d)
    assert list(b.lfc.index) == ["ENSG00000100906.12", "ENSG00000109320"]  # primary id verbatim
    assert b.feature_md.loc["ENSG00000100906.12", "uniprot_crosswalk"] == "P25963"
    assert b.feature_md.loc["ENSG00000100906.12", "ensembl_gene_id"] == "ENSG00000100906.12"
    assert b.meta.provenance["versioned_gene_ids"] == 1


def test_real_rna_rejects_non_ensembl_ids(tmp_path):
    d = _write_deseq(tmp_path, {
        "gene_id": ["ENSG00000100906", "ENSG_TEST_UNMAPPED"],
        "log2FoldChange": [1.0, 2.0], "padj": [0.01, 0.02]})
    with pytest.raises(ContractError, match="Ensembl"):
        _rna(d, execution_mode="real", source_dataset="GSE1", organism="Homo sapiens")


def test_etl_cli_value_error_exits_2(tmp_path):
    import subprocess
    p = _write_ms(tmp_path, [_row("P1", "TNF_T0 vs CTRL_T0")])
    r = subprocess.run([sys.executable, str(ETL), "--mode", "ms", "--input", str(p),
                        "--out_prefix", str(tmp_path / "o")], capture_output=True, text=True)
    assert r.returncode == 2 and r.stderr.startswith("error:"), r.stderr
    assert "measured contrast at baseline timepoint" in r.stderr
