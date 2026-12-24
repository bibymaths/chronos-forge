"""Study-file loading, validation and the screening gates (invented studies only)."""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

import pytest
from conftest import SDRF_HEADER, make_study, sdrf_rows

from chronosforge.design import read_design, sample_name
from chronosforge.errors import StudyError
from chronosforge.schema import FIELDS
from chronosforge.study import load_study
from chronosforge.timepoints import parse_time

ROOT = Path(__file__).resolve().parents[2]


def problems(path: Path) -> list[str]:
    with pytest.raises(StudyError) as err:
        load_study(path)
    return [str(p) for p in err.value.problems]


# ── timepoints ───────────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "label,unit,value,out_unit,converted",
    [
        ("T60", "min", 60, "min", None),
        ("T6h", "min", 360, "min", "h"),
        ("T6h", "h", 6, "h", None),
        ("10 min", "min", 10, "min", None),
        ("45 minute", "min", 45, "min", None),
        ("24 h", "min", 1440, "min", "h"),
        ("0", "min", 0, "min", None),
        ("2", "d", 48, "h", "d"),
        ("T2d", "h", 48, "h", "d"),
        ("30 s", "min", 0.5, "min", "s"),
    ],
)
def test_parse_time(label: str, unit: str, value: float, out_unit: str, converted: str | None):
    t = parse_time(label, unit)
    assert (t.value, t.unit, t.converted_from) == (value, out_unit, converted)


@pytest.mark.parametrize("label", ["T", "sixty", "10 m", "10 parsec", "-5"])
def test_parse_time_rejects(label: str):
    with pytest.raises(ValueError):
        parse_time(label, "min")


# The label forms of the legacy parser (apps/api/contracts/timepoints.py,
# removed on feat/retire-legacy): T<number>[h|m|min|d], bare T<number> in the
# declared unit, never a guessed unit.
@pytest.mark.parametrize(
    "label,unit,value,out_unit",
    [
        ("T60", "min", 60, "min"),
        ("T60", "h", 60, "h"),
        ("T6h", "h", 6, "h"),
        ("T30m", "min", 30, "min"),
        ("T30min", "h", 0.5, "h"),
        ("T2d", "d", 48, "h"),
        ("T0.5h", "min", 30, "min"),
    ],
)
def test_legacy_label_forms(label: str, unit: str, value: float, out_unit: str):
    t = parse_time(label, unit)
    assert (t.value, t.unit) == (value, out_unit)


@pytest.mark.parametrize("label", ["T", "Tx", "T6 hours later", "6hours?"])
def test_legacy_rejects(label: str):
    with pytest.raises(ValueError):
        parse_time(label, "min")


def test_t60_and_t6h_are_different_times():
    assert parse_time("T60", "min").value != parse_time("T6h", "min").value


# ── loading ──────────────────────────────────────────────────────────────────


def test_valid_invented_study_loads(study_path: Path):
    s = load_study(study_path)
    assert s.id == "invented_study"
    assert set(s.layers) == {"phospho", "protein", "mrna"}
    assert s.layers["phospho"].enrichment == "phospho"
    assert s.layers["protein"].enrichment == "none"
    assert s.layers["phospho"].design == study_path.parent / "design/phospho.sdrf.tsv"
    assert s.adopt["phospho"].tool == "FragPipe"


def test_every_problem_reported_at_once(tmp_path: Path):
    path = make_study(
        tmp_path,
        replace={
            'status = "pending"': 'status = "maybe"',
            'time_unit = "h"': 'time_unit = "fortnight"',
            "taxon = 9606": 'taxon = "human"',
        },
    )
    msgs = problems(path)
    assert any("status" in m and "allowed" in m for m in msgs)
    assert any("layers.mrna.time_unit" in m for m in msgs)
    assert any("organism.taxon" in m and "integer" in m for m in msgs)
    assert all(str(path) in m for m in msgs)  # each names the file


def test_missing_enrichment_is_an_error(tmp_path: Path):
    path = make_study(tmp_path, replace={'enrichment = "phospho"\n': ""})
    assert any("layers.phospho.enrichment" in m and "required" in m for m in problems(path))


def test_protein_layer_cannot_be_enriched(tmp_path: Path):
    path = make_study(tmp_path, replace={'enrichment = "none"': 'enrichment = "phospho"'})
    msgs = problems(path)
    assert any("never comes from enriched runs" in m for m in msgs)


def test_missing_time_unit_is_an_error(tmp_path: Path):
    path = make_study(tmp_path, replace={'time_unit = "h"\n': ""})
    assert any("layers.mrna.time_unit" in m and "required" in m for m in problems(path))


def test_missing_organism_is_an_error(tmp_path: Path):
    path = make_study(tmp_path, replace={'name = "Homo sapiens"\n': ""})
    assert any("organism.name" in m for m in problems(path))


def test_unknown_field_is_an_error(tmp_path: Path):
    path = make_study(tmp_path, replace={'title = "': 'titel = "x"\ntitle = "'})
    assert any("titel" in m and "not a known field" in m for m in problems(path))


def test_unpinned_release_rejected(tmp_path: Path):
    path = make_study(tmp_path, replace={'rnaseq = "3.28.0"': 'rnaseq = "3.14.0"'})
    assert any("pipelines.rnaseq" in m for m in problems(path))


def test_quantmsdiann_tag_needs_v(tmp_path: Path):
    path = make_study(tmp_path, replace={'quantmsdiann = "v2.3.0"': 'quantmsdiann = "2.3.0"'})
    assert any("pipelines.quantmsdiann" in m for m in problems(path))


def test_engine_must_match_acquisition(tmp_path: Path):
    text = make_study(tmp_path).read_text()
    text = text.replace(
        'engine = "fragpipe"\nraw_dir = "raw/phospho"\nacquisition = "DDA"',
        'engine = "quantmsdiann"\nraw_dir = "raw/phospho"\nacquisition = "DDA"',
    )
    path = make_study(tmp_path, toml=text)
    assert any("quantmsdiann is for DIA" in m for m in problems(path))


def test_fragpipe_path_required(tmp_path: Path):
    path = make_study(tmp_path, replace={'executable = "fragpipe/bin/fragpipe"\n': ""})
    assert any("fragpipe.executable" in m and "never downloads" in m for m in problems(path))


def test_id_must_match_file_name(tmp_path: Path):
    path = make_study(tmp_path, replace={'id = "invented_study"': 'id = "other"'})
    assert any("id" in m and "invented_study.toml" in m for m in problems(path))


def test_rejected_needs_reason(tmp_path: Path):
    path = make_study(tmp_path, replace={'status = "pending"': 'status = "rejected"'})
    assert any("rejection_reason" in m for m in problems(path))


# ── designs ──────────────────────────────────────────────────────────────────


def test_sdrf_design_reads_runs(study_path: Path):
    s = load_study(study_path)
    d = read_design(s, "phospho")
    assert len(d.runs) == 16
    r = d.runs[0]
    assert r.condition == "INVENTEDCELL1+INVENTEDLIGAND"
    assert r.enrichment == "phospho"
    assert {x.time for x in d.runs} == {0, 10, 45, 1440}
    assert any("converted h -> min" in n for n in d.notes)  # 24 h said so


def test_sdrf_enriched_run_in_protein_layer_rejected(tmp_path: Path):
    rows = sdrf_rows("no enrichment", "INVprot", ["0", "10 min"])
    rows[0][4] = "enrichment of phosphorylated Protein"
    path = make_study(tmp_path, protein_rows=rows)
    s = load_study(path)
    with pytest.raises(StudyError, match="different layers"):
        read_design(s, "protein")


def test_sdrf_unknown_enrichment_value_rejected(tmp_path: Path):
    rows = sdrf_rows("phosphopeptides please", "INVphos", ["0"])
    path = make_study(tmp_path, phospho_rows=rows)
    with pytest.raises(StudyError, match="not a known enrichment"):
        read_design(load_study(path), "phospho")


def test_sdrf_missing_column_named(tmp_path: Path):
    path = make_study(tmp_path)
    sdrf = path.parent / "design/phospho.sdrf.tsv"
    lines = sdrf.read_text().splitlines()
    i = SDRF_HEADER.index("factor value[time]")
    cut = ["\t".join(c for j, c in enumerate(line.split("\t")) if j != i) for line in lines]
    sdrf.write_text("\n".join(cut) + "\n")
    with pytest.raises(StudyError, match=r"factor value\[time\]: column is missing"):
        read_design(load_study(path), "phospho")


def test_sdrf_missing_time_value_named_with_row(tmp_path: Path):
    rows = sdrf_rows("enrichment of phosphorylated Protein", "INVphos", ["0", "10 min"])
    rows[2][6] = "soon"
    path = make_study(tmp_path, phospho_rows=rows)
    with pytest.raises(StudyError, match=r"row 4, factor value\[time\]"):
        read_design(load_study(path), "phospho")


def test_sdrf_exclusions_counted_with_reason(tmp_path: Path):
    rows = sdrf_rows("enrichment of phosphorylated Protein", "INVphos", ["0", "10 min"])
    stem = sample_name(rows[0][11])
    path = make_study(
        tmp_path,
        phospho_rows=rows,
        replace={
            'time_column = "factor value[time]"\n\n[layers.protein]': (
                f'time_column = "factor value[time]"\nexclude = {{ "{stem}" = "INVENTED reason" }}'
                "\n\n[layers.protein]"
            )
        },
    )
    d = read_design(load_study(path), "phospho")
    assert d.excluded == {stem: "INVENTED reason"}
    assert len(d.runs) == len(rows) - 1


def test_duplicate_runs_rejected(tmp_path: Path):
    rows = sdrf_rows("enrichment of phosphorylated Protein", "INVphos", ["0"])
    rows[1][10] = rows[0][10]  # same technical replicate
    path = make_study(tmp_path, phospho_rows=rows)
    with pytest.raises(StudyError, match="same condition, replicate, time"):
        read_design(load_study(path), "phospho")


def test_single_replicate_is_a_warning(tmp_path: Path):
    rows = sdrf_rows("enrichment of phosphorylated Protein", "INVphos", ["0"], reps=1)
    path = make_study(tmp_path, phospho_rows=rows)
    d = read_design(load_study(path), "phospho")
    assert any("fewer than 2" in w for w in d.warnings)


def test_samplesheet_reads_and_converts_days(tmp_path: Path):
    csv = (
        "sample,condition,replicate,time,strandedness,run_accession\n"
        "A1,INV,1,0,auto,SRR0000001\nA2,INV,2,0,auto,SRR0000002\n"
        "B1,INV,1,2 d,auto,SRR0000003\nB2,INV,2,2 d,auto,SRR0000004\n"
    )
    path = make_study(tmp_path, mrna_csv=csv)
    d = read_design(load_study(path), "mrna")
    assert [r.time for r in d.runs] == [0, 0, 48, 48]
    assert any("converted d -> h" in n for n in d.notes)


def test_samplesheet_duplicate_sample_rejected(tmp_path: Path):
    csv = (
        "sample,condition,replicate,time,strandedness,fastq_1\n"
        "A,INV,1,0,auto,a.fq.gz\nA,INV,2,0,auto,b.fq.gz\n"
    )
    path = make_study(tmp_path, mrna_csv=csv)
    with pytest.raises(StudyError, match="would merge rows"):
        read_design(load_study(path), "mrna")


def test_samplesheet_missing_replicate_named(tmp_path: Path):
    csv = "sample,condition,replicate,time,strandedness,fastq_1\nA,INV,,0,auto,a.fq.gz\n"
    path = make_study(tmp_path, mrna_csv=csv)
    with pytest.raises(StudyError, match="row 2, replicate: is empty"):
        read_design(load_study(path), "mrna")


# ── template and reference docs cover the schema ─────────────────────────────


def test_template_parses_and_names_every_field():
    template = (ROOT / "studies/_template.toml").read_text()
    tomllib.loads(template)
    flat = re.sub(r"#\s*", "", template)
    for f in FIELDS:
        leaf = f.key.split(".")[-1]
        assert leaf in flat, f"studies/_template.toml does not mention {f.key}"


def test_reference_doc_names_every_field():
    doc = (ROOT / "docs/study-file.md").read_text()
    for f in FIELDS:
        assert f"`{f.key}`" in doc, f"docs/study-file.md does not document {f.key}"
