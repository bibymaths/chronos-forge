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
    assert fmd.loc["Q04206_S536", "mapping_status"] == "site_resolved"


def test_rejections_written(tmp_path):
    b = phospho_site_to_matrix(PTM, "T0", tmp_path / "out", estimand="unadjusted")
    rej = pd.read_csv(tmp_path / "out_rejected_features.tsv", sep="\t", dtype=str)
    assert list(rej.columns) == ["source_site_id", "reason"]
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


def test_colliding_canonical_keys_hit_duplicate_error(tmp_path):
    df = pd.read_csv(PTM).iloc[:1]
    df = pd.concat([df, df.assign(Protein="Q04206_S0536")])
    p = tmp_path / "c.csv"
    df.to_csv(p, index=False)
    with pytest.raises(ValueError, match="Duplicate"):
        phospho_site_to_matrix(p, "T0", estimand="unadjusted")


def test_bad_estimand():
    with pytest.raises(ValueError, match="estimand"):
        phospho_site_to_matrix(PTM, "T0", estimand="bogus")


def test_wrong_baseline_reference(tmp_path):
    with pytest.raises(ValueError, match="baseline"):
        phospho_site_to_matrix(PTM, "T5", estimand="unadjusted")
