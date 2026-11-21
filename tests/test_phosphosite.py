"""Tests for phosphosite key parsing (apps/api/contracts/phosphosite.py)."""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from apps.api.contracts.phosphosite import (  # noqa: E402
    SiteKey, SiteRejection, parse_site_key,
)


def test_simple_site():
    k = parse_site_key("Q04206_S536")
    assert isinstance(k, SiteKey)
    assert k.feature_id == "Q04206_S536"
    assert k.multiplicity == 1


def test_zero_padding_stripped_source_preserved():
    k = parse_site_key("Q9UHD8_S028")
    assert k.feature_id == "Q9UHD8_S28"
    assert k.source_site_id == "Q9UHD8_S028"


def test_multi_site_sorted():
    k = parse_site_key("P09938_S22_S15")
    assert k.feature_id == "P09938_S15_S22"
    assert k.multiplicity == 2
    assert k.positions == (15, 22)


def test_isoform():
    k = parse_site_key("P12345-2_T20")
    assert k.isoform == "2"
    assert k.feature_id == "P12345-2_T20"


def test_distinct_sites_same_protein_distinct_keys():
    a, b = parse_site_key("Q04206_S15"), parse_site_key("Q04206_S22")
    assert a.feature_id != b.feature_id


@pytest.mark.parametrize("src,reason", [
    ("P1;P2_S15", "multiple proteins"),
    ("Q04206_K536", "residue"),
    ("Q04206_S0", "position"),
    ("Q04206_Sx", "position"),
    ("NOTANACC_S5", "accession"),
    ("Q04206", "no site"),
    ("Q04206_S15_S15", "duplicate site"),
])
def test_rejections(src, reason):
    r = parse_site_key(src)
    assert isinstance(r, SiteRejection)
    assert reason in r.reason
    assert r.source_site_id == src


def test_same_position_different_residue_rejected():
    r = parse_site_key("Q04206_S15_T15")
    assert isinstance(r, SiteRejection)
    assert "duplicate position" in r.reason


@pytest.mark.parametrize("src", ["Q04206_S15\n", "Q04206_S١٥", "Q04206\n_S15"])
def test_trailing_newline_and_non_ascii_digits_rejected(src):
    assert isinstance(parse_site_key(src), SiteRejection)
