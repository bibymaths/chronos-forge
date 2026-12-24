"""Hand-off: mRNA long table, adopt(), exports(), release(). All data INVENTED."""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import pytest
import yaml
from conftest import make_study

from chronosforge import Raw
from chronosforge.design import read_design
from chronosforge.errors import NotReadyError, StepError, StudyError
from chronosforge.mrna import write_long_table
from chronosforge.ptmcurve import reads
from chronosforge.study import load_study

ROOT = Path(__file__).resolve().parents[2]
APPROVED = {'status = "pending"': 'status = "approved"'}

TPM = (
    "gene_id\tgene_name\tINV_0h_1\tINV_0h_2\tINV_6h_1\tINV_6h_2\tINV_extra\n"
    "ENSG_INV_1\tGENEA\t1\t2\t4\t8\t3\n"
    "ENSG_INV_2\tGENEB\t0\t0\t5\tNA\t3\n"
    "ENSG_INV_3\tDUP\t1\t1\t1\t1\t1\n"
    "ENSG_INV_4\tDUP\t2\t2\t2\t2\t2\n"
    "ENSG_INV_5\tNA\t1\t1\t1\t1\t1\n"
)


def mrna_design(tmp_path: Path):
    study = load_study(make_study(tmp_path))
    return read_design(study, "mrna")


def test_long_table_rules(tmp_path: Path):
    tpm = tmp_path / "salmon.merged.gene_tpm.tsv"
    tpm.write_text(TPM)
    report = write_long_table(tpm, mrna_design(tmp_path), tmp_path / "x")
    rows = list(csv.DictReader((tmp_path / "x/mrna_long.csv").open()))
    assert list(rows[0]) == [
        "site_id",
        "condition",
        "replicate",
        "time",
        "value",
        "value_type",
        "time_unit",
        "gene",
    ]
    a = [r for r in rows if r["site_id"] == "GENEA"]
    assert [float(r["value"]) for r in a] == [0.0, 1.0, 2.0, 3.0]
    assert {r["value_type"] for r in rows} == {"log2_intensity"}
    assert {r["time_unit"] for r in rows} == {"h"}
    b = [r for r in rows if r["site_id"] == "GENEB"]
    assert [r["value"] for r in b] == ["", "", f"{math.log2(5):.10g}", ""]  # 0 and NA missing
    assert report.zero_tpm == 2 and report.na_tpm == 1
    assert not any(r["site_id"] == "DUP" for r in rows)  # never merged
    assert report.left_out == {
        "ENSG_INV_3": "gene name on more than one row (not merged)",
        "ENSG_INV_4": "gene name on more than one row (not merged)",
        "ENSG_INV_5": "no gene name",
    }
    assert report.samples_left_out == ["INV_extra"]
    zero = (tmp_path / "x/mrna_zero_tpm.tsv").read_text().splitlines()
    assert zero == ["gene\ttime\ttime_unit\tsamples_with_tpm_0\tsamples", "GENEB\t0\th\t2\t2"]
    ids = (tmp_path / "x/mrna_gene_ids.tsv").read_text().splitlines()
    assert ids == ["site_id\tgene_id", "GENEA\tENSG_INV_1", "GENEB\tENSG_INV_2"]


def test_long_table_missing_sample_is_an_error(tmp_path: Path):
    tpm = tmp_path / "t.tsv"
    tpm.write_text("gene_id\tgene_name\tINV_0h_1\nENSG_INV_1\tGENEA\t1\n")
    with pytest.raises(StepError, match="not in the table"):
        write_long_table(tpm, mrna_design(tmp_path), tmp_path / "x")


def test_long_table_rejects_wrong_layout(tmp_path: Path):
    tpm = tmp_path / "t.tsv"
    tpm.write_text("gene\tINV_0h_1\nGENEA\t1\n")
    with pytest.raises(StepError, match="expected columns gene_id, gene_name"):
        write_long_table(tpm, mrna_design(tmp_path), tmp_path / "x")


# ── ptmcurve verdicts ────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "name,verdict",
    [
        ("STY_79.9663.tsv", "yes"),
        ("combined_site_STY_79.9663.tsv", "yes"),
        ("combined_site.tsv", "no"),
        ("combined_protein.tsv", "no"),
        ("Proteome_combined_protein.tsv", "no"),
        ("mrna_long.csv", "yes"),
        ("x.parquet", "planned"),
    ],
)
def test_ptmcurve_reads(name: str, verdict: str):
    assert reads(Path(name))[0] == verdict


# ── adopt ────────────────────────────────────────────────────────────────────


def write_site_table(path: Path, samples: list[str]) -> Path:
    cols = ["Index", "Gene", "Protein", "Peptide", "Best Localization Probability"]
    for s in samples:
        cols += [f"{s} Localization Probability", f"{s} Intensity", f"{s} MaxLFQ Intensity"]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(cols) + "\nINV_P1_S10\tGENEA\tINV_P1\tPEPTIDE\t0.99\n")
    return path


def test_adopt_records_and_marks_ready(tmp_path: Path):
    path = make_study(tmp_path, replace=APPROVED)
    write_site_table(tmp_path / "adopted/STY_79.9663.tsv", ["INV_A", "INV_B"])
    raw = Raw(path).adopt("phospho")
    e = raw.ledger.entry("adopt:phospho")
    assert e["status"] == "finished" and e["ready"] is True
    assert e["versions"] == {"FragPipe": "19.1 (INVENTED)"}
    assert e["table_samples_not_in_design"] == 1
    assert all(len(v) == 64 for v in e["input_sha256"].values())
    table = raw.exports()
    assert table.columns == ("layer", "file", "read by ptmcurve today", "study.data.add")
    row = next(iter(table))
    assert row["read by ptmcurve today"] == "yes"
    assert row["study.data.add"].startswith('study.data.add("phospho", "')
    assert any("unverified" in n for n in table.notes)
    assert any("ptmcurve" in n and "inspect" in n for n in table.notes)


def test_adopt_design_sample_must_be_in_table(tmp_path: Path):
    path = make_study(tmp_path, replace=APPROVED)
    write_site_table(tmp_path / "adopted/STY_79.9663.tsv", ["INV_B"])
    with pytest.raises(StudyError, match="not columns of"):
        Raw(path).adopt("phospho")


def test_adopt_protein_table_as_phospho_rejected(tmp_path: Path):
    path = make_study(tmp_path, replace=APPROVED)
    f = write_site_table(tmp_path / "adopted/combined_protein.tsv", ["INV_A"])
    with pytest.raises(StudyError, match="is a protein table"):
        Raw(path).adopt("phospho", f)


def test_adopt_checksum_mismatch(tmp_path: Path):
    path = make_study(
        tmp_path,
        replace={
            **APPROVED,
            'design = "design/adopted_design.csv"': (
                'design = "design/adopted_design.csv"\nsha256 = "' + "0" * 64 + '"'
            ),
        },
    )
    write_site_table(tmp_path / "adopted/STY_79.9663.tsv", ["INV_A"])
    with pytest.raises(StepError, match="differs"):
        Raw(path).adopt("phospho")


# ── release ──────────────────────────────────────────────────────────────────


RELEASE = """
[release]
root = "store/results"
ledger_dir = "ledger"
project = "INVENTED_P"
dataset = "INVENTED_D"
analysis = "INVENTED_A"
version = "v0.0.1"
"""


def adopt_only_study(tmp_path: Path) -> Path:
    path = make_study(tmp_path, replace=APPROVED)
    text = path.read_text()
    start = text.index("[layers.phospho]")
    end = text.index("[adopt.phospho]")
    text = text[:start] + text[end:] + RELEASE
    path.write_text(text)
    write_site_table(tmp_path / "adopted/STY_79.9663.tsv", ["INV_A"])
    return path


def test_release_refuses_unfinished(tmp_path: Path):
    raw = Raw(adopt_only_study(tmp_path))
    with pytest.raises(NotReadyError, match="no finished step"):
        raw.release()


def test_release_publishes_and_verifies(tmp_path: Path):
    raw = Raw(adopt_only_study(tmp_path)).adopt("phospho")
    raw.release()
    dest = tmp_path / "store/results/INVENTED_P/INVENTED_D/INVENTED_A/v0.0.1"
    assert dest.is_dir()
    prov = yaml.safe_load((dest / "provenance.yaml").read_text())
    assert prov["status"] == "FINALIZED"
    assert prov["scheduler_job_id"].startswith("none")
    assert "FILL_IN" not in (dest / "provenance.yaml").read_text()
    manifest = json.loads((dest / "run_manifest.json").read_text())
    names = {f["path"] for f in manifest["files"]}
    assert "tables/STY_79.9663.tsv" in names and "exports/adopted_design.csv" in names
    sys.path.insert(0, str(ROOT))
    from hpc_storage.scripts.finalize_release import verify_published

    assert verify_published(dest, tmp_path / "ledger") == []
    with pytest.raises(StepError, match="exists"):
        raw.release()  # never overwritten


def test_adopt_counts_kept_and_excluded_runs(tmp_path: Path):
    """Excluded design rows are counted by reason in the record, never dropped silently."""
    path = make_study(tmp_path, replace=APPROVED)
    (tmp_path / "design/adopted_design.csv").write_text(
        "sample,condition,replicate,time,time_unit,exclude\n"
        "INV_A,INVENTEDLIGAND,1,0,min,\n"
        "INV_B,OTHER,1,0,min,not in the INVENTED subset\n"
        "INV_C,OTHER,2,0,min,not in the INVENTED subset\n"
        "INV_D,OTHER,3,n/a,min,removed by the INVENTED authors\n"
    )
    write_site_table(tmp_path / "adopted/STY_79.9663.tsv", ["INV_A", "INV_B", "INV_C", "INV_D"])
    e = Raw(path).adopt("phospho").ledger.entry("adopt:phospho")
    assert e["design_kept"] == 1
    assert e["design_excluded"] == {
        "not in the INVENTED subset": 2,
        "removed by the INVENTED authors": 1,
    }
