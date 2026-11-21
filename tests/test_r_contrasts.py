"""R-side contrast checks (run with plain Rscript; MSstats/MSstatsPTM are not required:
the checks run before either package is loaded)."""

import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "ms_pipeline" / "bin"
pytestmark = pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")

GOOD = "Name,Numerator,Denominator\nT60_vs_T0,TNF_T60,TNF_T0\n"
BAD = [
    "Name,Numerator,Denominator\nT60_vs_T0,TNF_T120,TNF_T0\n",   # numerator time != Name
    "Name,Numerator,Denominator\nT60_vs_T0,TNF_T60,TNF_T30\n",   # denominator time != Name
    "Name,Numerator,Denominator\nT60,TNF_T60,TNF_T0\n",          # no _vs_ in Name
    "Name,Numerator,Denominator\nT0_vs_T60,TNF_T60,TNF_T0\n",    # sides swapped
]
MSG = "does not match the time tokens"


def _contrasts(tmp_path, text):
    p = tmp_path / "contrasts.csv"
    p.write_text(text)
    return p


def _msstats(tmp_path, contrasts):
    return subprocess.run(["Rscript", str(BIN / "msstats_compare.R"), str(tmp_path / "none.rds"),
                           str(contrasts), str(tmp_path / "out.csv")],
                          capture_output=True, text=True, timeout=120)


def _ptm(tmp_path, contrasts, extra=()):
    ev = tmp_path / "evidence.txt"
    ev.write_text("x\n1\n")
    ann = tmp_path / "annotation.csv"
    ann.write_text("Run,Condition,BioReplicate\nr1,TNF_T0,1\n")
    return subprocess.run(["Rscript", str(BIN / "msstatsptm_compare.R"), str(ev), str(ann),
                           str(tmp_path / "x.fasta"), str(contrasts), str(tmp_path), *map(str, extra)],
                          capture_output=True, text=True, timeout=120)


@pytest.mark.parametrize("text", BAD)
def test_msstats_compare_rejects_inconsistent_contrasts(tmp_path, text):
    r = _msstats(tmp_path, _contrasts(tmp_path, text))
    assert r.returncode != 0 and MSG in r.stderr, r.stderr


def test_msstats_compare_accepts_consistent_contrasts(tmp_path):
    r = _msstats(tmp_path, _contrasts(tmp_path, GOOD))
    assert r.returncode != 0  # fails later (no MSstats / no RDS), never on the contrast check
    assert MSG not in r.stderr, r.stderr


@pytest.mark.parametrize("text", BAD)
def test_msstatsptm_compare_rejects_inconsistent_contrasts(tmp_path, text):
    r = _ptm(tmp_path, _contrasts(tmp_path, text))
    assert r.returncode != 0 and MSG in r.stderr, r.stderr


def test_msstatsptm_compare_accepts_consistent_contrasts(tmp_path):
    r = _ptm(tmp_path, _contrasts(tmp_path, GOOD))
    assert r.returncode != 0
    assert MSG not in r.stderr, r.stderr


# ── B3: the global-profiling evidence must not be the PTM evidence ───


def _globals(tmp_path, evidence_text):
    g = tmp_path / "global_evidence.txt"
    g.write_text(evidence_text)
    pg = tmp_path / "pg.txt"
    pg.write_text("x\n1\n")
    ga = tmp_path / "global_annotation.csv"
    ga.write_text("Run,Condition,BioReplicate\nr1,TNF_T0,1\n")
    return [g, pg, ga]


def test_msstatsptm_rejects_global_evidence_identical_to_ptm(tmp_path):
    r = _ptm(tmp_path, _contrasts(tmp_path, GOOD), _globals(tmp_path, "x\n1\n"))
    assert r.returncode != 0 and "same file content" in r.stderr, r.stderr


def test_msstatsptm_accepts_distinct_global_evidence(tmp_path):
    r = _ptm(tmp_path, _contrasts(tmp_path, GOOD), _globals(tmp_path, "x\n2\n"))
    assert r.returncode != 0  # fails later (MSstatsPTM not installed)
    assert "same file content" not in r.stderr, r.stderr
