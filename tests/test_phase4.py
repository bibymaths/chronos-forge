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
    gene_ids = idmap["ensembl_gene_id"].tolist()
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
    lfc, paj = rna_to_matrix(
        contrast_dir=str(rna_contrast_dir),
        idmap_path=str(IDMAP_PATH),
        baseline="T0",
        out_prefix=prefix,
    )
    return lfc, paj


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


def test_idmap_applied_rna(rna_matrices):
    """At least 50% of RNA feature_ids should be UniProt format (e.g. P25963)."""
    lfc, _ = rna_matrices
    uniprot_re = re.compile(r"^[A-Z][A-Z0-9]{5}$")
    ids = lfc.index.tolist()
    n_uniprot = sum(1 for fid in ids if uniprot_re.match(str(fid)))
    ratio = n_uniprot / len(ids)
    assert ratio >= 0.50, (
        f"Only {ratio:.1%} of RNA feature_ids are UniProt format; expected ≥50%"
    )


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
        ms_to_matrix(str(p), execution_mode="real", source_dataset="PXD000000")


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
