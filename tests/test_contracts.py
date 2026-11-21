"""Tests for the schema-2.0 layer/study contract (apps/api/contracts)."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

from apps.api.contracts.layers import ContractError, LayerMeta, StudyMeta  # noqa: E402
from apps.api.contracts.validate import (  # noqa: E402
    require_valid, validate_layer, validate_layer_meta, validate_study,
)
from contract_fixtures import good_layer as _good  # noqa: E402


def _has(problems, text):
    return any(text in x for x in problems)


def _study(status="not_assessed", evidence=(), layers=("protein",)):
    return StudyMeta(
        schema_version="2.0", study_id="s1", created="2026-01-01T00:00:00Z",
        layers={k: {"path": k} for k in layers},
        integration={"status": status, "reason": "r", "evidence": list(evidence)},
        combined=None,
    )


@pytest.mark.parametrize("layer_id", ["protein", "phospho", "rna"])
def test_good_layer_has_no_problems(layer_id):
    assert validate_layer(*_good(layer_id)) == []


def test_meta_roundtrip():
    m = _good()[0]
    d = m.to_dict()
    assert LayerMeta.from_dict(d) == m
    with pytest.raises(ContractError):
        LayerMeta.from_dict({**d, "extra": 1})
    with pytest.raises(ContractError):
        LayerMeta.from_dict({k: v for k, v in d.items() if k != "organism"})


def test_study_roundtrip():
    s = _study()
    assert StudyMeta.from_dict(s.to_dict()) == s


def test_rejects_duplicate_ids():
    m, lfc, padj, fmd = _good()
    for df in (lfc, padj, fmd):
        df.index = ["P1", "P1"]
    assert _has(validate_layer(m, lfc, padj, fmd), "duplicate feature_id")


def test_rejects_index_order_mismatch():
    m, lfc, padj, fmd = _good()
    assert _has(validate_layer(m, lfc, padj.iloc[::-1], fmd), "index")


def test_rejects_fmd_index_mismatch():
    m, lfc, padj, fmd = _good()
    fmd = fmd.iloc[::-1]
    assert _has(validate_layer(m, lfc, padj, fmd), "index")


def test_rejects_timepoint_mismatch():
    m, lfc, padj, fmd = _good(timepoints=("T0", "T30"), time_values=(0.0, 30.0),
                              source_contrast_labels={"T0": None, "T30": "x"})
    assert _has(validate_layer(m, lfc, padj, fmd), "timepoints")


@pytest.mark.parametrize("bad", [1.5, -0.1, np.inf])
def test_rejects_padj_out_of_range(bad):
    m, lfc, padj, fmd = _good()
    padj.iloc[0, 1] = bad
    assert _has(validate_layer(m, lfc, padj, fmd), "padj")


def test_rejects_logfc_inf():
    m, lfc, padj, fmd = _good()
    lfc.iloc[0, 1] = np.inf
    assert _has(validate_layer(m, lfc, padj, fmd), "logFC")


def test_nan_padj_accepted_and_preserved():
    m, lfc, padj, fmd = _good()
    assert validate_layer(m, lfc, padj, fmd) == []
    assert np.isnan(padj.loc["P2;P3", "padj_T60"])
    assert np.isnan(lfc.loc["P2;P3", "logFC_T60"])


def test_rejects_bad_baseline_values():
    m, lfc, padj, fmd = _good()
    lfc["logFC_T0"] = [0.0, 0.3]
    assert _has(validate_layer(m, lfc, padj, fmd), "baseline")


def test_rejects_undeclared_baseline():
    m, *_ = _good()
    m.baseline["logFC"] = "observed"
    assert _has(validate_layer_meta(m), "baseline")


@pytest.mark.parametrize("over,text", [
    ({"statistical_method": "NOT_ESTABLISHED"}, "statistical_method"),
    ({"source_dataset": ""}, "source_dataset"),
    ({"source_dataset": "REQUIRED_SOURCE_ACCESSION"}, "source_dataset"),
    ({"time_unit": "unknown"}, "time_unit"),
])
def test_real_mode_rejects_placeholders(over, text):
    m, *_ = _good(execution_mode="real", **over)
    assert _has(validate_layer_meta(m), text)


def test_real_mode_good_has_no_problems():
    assert validate_layer_meta(_good(execution_mode="real")[0]) == []


def test_synthetic_mode_allows_unknown_time_unit():
    assert validate_layer_meta(_good(time_unit="unknown")[0]) == []


def test_phospho_cannot_be_validated():
    m, *_ = _good("phospho", scientific_validation="validated", validation_record="x")
    assert _has(validate_layer_meta(m), "phospho")


def test_validated_requires_record():
    m, *_ = _good(scientific_validation="validated", validation_record=None)
    assert _has(validate_layer_meta(m), "validation_record")
    m, *_ = _good(scientific_validation="validated", validation_record="doi:x")
    assert validate_layer_meta(m) == []


def test_phospho_requires_estimand():
    m, *_ = _good("phospho", estimand=None)
    assert _has(validate_layer_meta(m), "estimand")


def test_rna_requires_lfc_shrinkage():
    m, *_ = _good("rna", lfc_shrinkage=None)
    assert _has(validate_layer_meta(m), "lfc_shrinkage")


def test_bad_mapping_status():
    m, lfc, padj, fmd = _good()
    fmd.loc["P1", "mapping_status"] = "bogus"
    assert _has(validate_layer(m, lfc, padj, fmd), "mapping_status")


def test_study_compatible_requires_evidence():
    s = _study("compatible", evidence=[])
    assert _has(validate_study(s, {"protein": _good()[0]}), "evidence")


def test_study_compatible_rejects_mixed_time_units():
    s = _study("compatible", evidence=["x"], layers=("protein", "rna"))
    metas = {"protein": _good()[0], "rna": _good("rna", time_unit="hours")[0]}
    assert _has(validate_study(s, metas), "time_unit")


def test_study_not_assessed_ok():
    assert validate_study(_study(), {"protein": _good()[0]}) == []


def test_require_valid_raises_with_problems():
    require_valid([], "ctx")
    with pytest.raises(ContractError) as ei:
        require_valid(["a", "b"], "ctx")
    assert ei.value.problems == ["a", "b"]
    assert str(ei.value) == "ctx: a; b"


# ── final fix wave: A2 empty layers, A5 phospho key round-trip ───────


def test_rejects_zero_features():
    m, lfc, padj, fmd = _good()
    assert _has(validate_layer(m, lfc.iloc[:0], padj.iloc[:0], fmd.iloc[:0]), "no features")


def test_rejects_baseline_only_layer():
    m, lfc, padj, fmd = _good(timepoints=("T0",), time_values=(0.0,),
                              source_contrast_labels={"T0": None})
    assert _has(validate_layer(m, lfc[["logFC_T0"]], padj[["padj_T0"]], fmd), "non-baseline timepoint")


def _relabel(lfc, padj, fmd, ids):
    for df in (lfc, padj, fmd):
        df.index = pd.Index(ids, name="feature_id")


def test_phospho_rejects_plain_accession_ids():
    m, lfc, padj, fmd = _good("phospho")
    _relabel(lfc, padj, fmd, ["P12345", "Q9UHD8"])
    assert _has(validate_layer(m, lfc, padj, fmd), "not a canonical site key")


def test_phospho_rejects_non_canonical_feature_id():
    m, lfc, padj, fmd = _good("phospho")
    _relabel(lfc, padj, fmd, ["P12345_S015", "Q9UHD8_T28"])  # zero-padded: not canonical
    assert _has(validate_layer(m, lfc, padj, fmd), "not a canonical site key")


@pytest.mark.parametrize("col,val", [
    ("positions", "16"), ("residues", "T"), ("protein_accession", "Q99999"),
    ("isoform", "2"), ("multiplicity", "2"),
])
def test_phospho_feature_md_must_match_parsed_key(col, val):
    m, lfc, padj, fmd = _good("phospho")
    fmd.loc["P12345_S15", col] = val
    assert _has(validate_layer(m, lfc, padj, fmd), col)
