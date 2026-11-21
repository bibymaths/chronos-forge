"""Tests for the MSstatsPTM -> phospho layer ETL (synthetic fixtures)."""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from etl.clean_to_timeseries import phospho_site_to_matrix  # noqa: E402

FIX = ROOT / "tests" / "fixtures" / "msstatsptm"
PTM = FIX / "ptm_model.csv"
ADJ = FIX / "adjusted_model.csv"


@pytest.fixture
def bundle(tmp_path):
    return phospho_site_to_matrix(PTM, "T0", tmp_path / "out", estimand="unadjusted")


def test_distinct_sites_kept(bundle):
    assert {"Q04206_S536", "Q04206_S468", "P25963_S32_S36", "P19838-2_S337"} <= set(bundle.lfc.index)
    assert "Q04206_K310" not in bundle.lfc.index


def test_multisite_multiplicity(bundle):
    fmd = bundle.feature_md
    assert fmd.loc["P25963_S32_S36", "multiplicity"] == "2"
    assert fmd.loc["P25963_S32_S36", "positions"] == "32;36"
    assert fmd.loc["P25963_S32_S36", "residues"] == "S;S"


def test_isoform_recorded(bundle):
    fmd = bundle.feature_md
    assert fmd.loc["P19838-2_S337", "isoform"] == "2"
    assert fmd.loc["P19838-2_S337", "protein_accession"] == "P19838"
    assert fmd.loc["Q04206_S536", "isoform"] == ""
    assert fmd.loc["Q04206_S536", "localization_class"] == "not_reported_by_source"
    assert fmd.loc["Q04206_S536", "localization_prob"] == ""
    assert fmd.loc["Q04206_S536", "mapping_status"] == "site_assigned_unfiltered_localization"


def test_rejections_written(tmp_path):
    b = phospho_site_to_matrix(PTM, "T0", tmp_path / "out", estimand="unadjusted")
    rej = pd.read_csv(tmp_path / "out_rejected_features.tsv", sep="\t", dtype=str)
    assert list(rej.columns) == ["source_site_id", "Label", "reason"]  # A4: one row per input row
    assert len(rej) == 2
    reasons = " | ".join(rej["reason"])
    assert "multiple proteins" in reasons and "residue" in reasons
    assert b.meta.provenance["rejected_features"] == 2


def test_hyphen_label_parsed(bundle):
    assert list(bundle.lfc.columns) == ["logFC_T0", "logFC_T60", "logFC_T120"]
    assert bundle.meta.source_contrast_labels["T60"] == "TNF_T60-TNF_T0"


def test_unadjusted_rejects_adjusted_input(tmp_path):
    with pytest.raises(ValueError, match="ADJUSTED.Model"):
        phospho_site_to_matrix(ADJ, "T0", estimand="unadjusted")


def test_adjusted_requires_global_protein(tmp_path):
    df = pd.read_csv(ADJ).drop(columns=["GlobalProtein"])
    p = tmp_path / "a.csv"
    df.to_csv(p, index=False)
    with pytest.raises(ValueError, match="GlobalProtein"):
        phospho_site_to_matrix(p, "T0", estimand="protein_adjusted")


def test_adjusted_rejects_non_adjusted_rows(tmp_path):
    b = phospho_site_to_matrix(ADJ, "T0", tmp_path / "out", estimand="protein_adjusted")
    assert b.meta.estimand == "site_abundance_protein_adjusted"
    assert "ADJUSTED.Model" in b.meta.statistical_method
    assert "P25963_S32_S36" not in b.lfc.index
    assert b.feature_md.loc["Q04206_S536", "global_protein"] == "Q04206"
    rej = pd.read_csv(tmp_path / "out_rejected_features.tsv", sep="\t", dtype=str)
    assert rej["reason"].tolist() == ["not protein-adjusted"]


def test_phospho_always_not_validated(bundle):
    assert bundle.meta.scientific_validation == "not_validated"
    assert bundle.meta.layer_id == "phospho"
    assert bundle.meta.estimand == "site_abundance_unadjusted"
    assert bundle.meta.statistical_method == "MSstatsPTM::groupComparisonPTM PTM.Model"


def test_protein_csv_not_accepted_as_phospho():
    with pytest.raises(ValueError, match="Protein.*log2FC|log2FC.*Protein"):
        phospho_site_to_matrix(ROOT / "tests/fixtures/ms_fold_changes_small.csv", "T0",
                               estimand="unadjusted")


def _ptm_csv(tmp_path, rows, name="c.csv"):
    cols = ["Protein", "Label", "log2FC", "adj.pvalue", "issue"]
    p = tmp_path / name
    pd.DataFrame(rows, columns=cols).to_csv(p, index=False)
    return p


def _site(prot, label="TNF_T60-TNF_T0", lfc=1.0, padj=0.01, issue=""):
    return [prot, label, lfc, padj, issue]


def test_colliding_canonical_keys_rejected_not_merged(tmp_path):
    # Different source strings for the same canonical key at different timepoints
    # must never be merged into one feature: every row of the key is rejected.
    p = _ptm_csv(tmp_path, [_site("P12345_S015"), _site("P12345_S15", "TNF_T120-TNF_T0"),
                            _site("Q04206_S536"), _site("Q04206_S536", "TNF_T120-TNF_T0")])
    b = phospho_site_to_matrix(p, "T0", tmp_path / "out", estimand="unadjusted")
    assert list(b.lfc.index) == ["Q04206_S536"]
    rej = pd.read_csv(tmp_path / "out_rejected_features.tsv", sep="\t", dtype=str)
    rows = rej[rej["reason"] == "multiple source ids for canonical key"]
    assert sorted(rows["source_site_id"]) == ["P12345_S015", "P12345_S15"]
    assert sorted(rows["Label"]) == ["TNF_T120-TNF_T0", "TNF_T60-TNF_T0"]


def test_colliding_canonical_keys_same_timepoint_rejected(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_S536"), _site("Q04206_S0536"), _site("P25963_S32")])
    b = phospho_site_to_matrix(p, "T0", estimand="unadjusted")
    assert list(b.lfc.index) == ["P25963_S32"]


def test_isoform_spelling_is_verbatim_distinct_keys(tmp_path):
    # Isoform suffixes are kept verbatim: "-02" and "-2" are distinct keys (not merged).
    p = _ptm_csv(tmp_path, [_site("P12345-02_S15"), _site("P12345-2_S15")])
    b = phospho_site_to_matrix(p, "T0", estimand="unadjusted")
    assert list(b.lfc.index) == ["P12345-02_S15", "P12345-2_S15"]
    assert b.feature_md.loc["P12345-02_S15", "isoform"] == "02"
    assert b.feature_md.loc["P12345-2_S15", "isoform"] == "2"


def test_rejected_file_is_per_row(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_K310"), _site("Q04206_K310", "TNF_T120-TNF_T0"),
                            _site("Q04206_S536"), _site("Q04206_S536", "TNF_T120-TNF_T0")])
    b = phospho_site_to_matrix(p, "T0", tmp_path / "out", estimand="unadjusted")
    rej = pd.read_csv(tmp_path / "out_rejected_features.tsv", sep="\t", dtype=str)
    assert list(rej.columns) == ["source_site_id", "Label", "reason"]
    assert rej["source_site_id"].tolist() == ["Q04206_K310", "Q04206_K310"]
    assert rej["Label"].tolist() == ["TNF_T60-TNF_T0", "TNF_T120-TNF_T0"]
    assert b.meta.provenance["rejected_rows"] == 2
    assert b.meta.provenance["rejected_features"] == 1


def test_phospho_measured_contrast_at_baseline_rejected(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_S536"), _site("Q04206_S468", "TNF_T0-TNF_T0")])
    with pytest.raises(ValueError, match="measured contrast at baseline timepoint") as ei:
        phospho_site_to_matrix(p, "T0", estimand="unadjusted")
    assert "TNF_T0-TNF_T0" in str(ei.value)


def test_phospho_all_rows_rejected_raises(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_K310"), _site("P1;P2_S5")])
    with pytest.raises(ValueError, match="no rows"):
        phospho_site_to_matrix(p, "T0", tmp_path / "out", estimand="unadjusted")


def test_phospho_dropped_timepoints_recorded(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_S536"), _site("Q04206_K310", "TNF_T120-TNF_T0")])
    b = phospho_site_to_matrix(p, "T0", estimand="unadjusted")
    assert list(b.lfc.columns) == ["logFC_T0", "logFC_T60"]
    assert b.meta.provenance["dropped_timepoints"] == ["T120"]


def test_phospho_label_without_separator_rejected(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_S536", "T60")])
    with pytest.raises(ValueError, match="no contrast separator"):
        phospho_site_to_matrix(p, "T0", estimand="unadjusted")


def test_phospho_contrast_different_conditions_rejected(tmp_path):
    p = _ptm_csv(tmp_path, [_site("Q04206_S536", "TNF_T60-CTRL_T0")])
    with pytest.raises(ValueError, match="contrast compares different conditions"):
        phospho_site_to_matrix(p, "T0", estimand="unadjusted")


def test_bad_estimand():
    with pytest.raises(ValueError, match="estimand"):
        phospho_site_to_matrix(PTM, "T0", estimand="bogus")


def test_wrong_baseline_reference(tmp_path):
    with pytest.raises(ValueError, match="baseline"):
        phospho_site_to_matrix(PTM, "T5", estimand="unadjusted")


def test_phospho_sample_enrichment_recorded(tmp_path):
    b = phospho_site_to_matrix(PTM, "T0", estimand="unadjusted")
    assert b.meta.provenance["sample_enrichment"] == "unknown"
    b = phospho_site_to_matrix(PTM, "T0", estimand="unadjusted", sample_enrichment="phospho")
    assert b.meta.provenance["sample_enrichment"] == "phospho"
