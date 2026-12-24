"""Raw's steps on invented studies. No pipeline is downloaded or run: the only
commands executed are short local Python one-liners standing in for a tool."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
from conftest import make_study

from chronosforge import Raw
from chronosforge.engines import Plan
from chronosforge.engines import fetch as fetch_engine
from chronosforge.engines import fragpipe as fragpipe_engine
from chronosforge.engines import quantms as quantms_engine
from chronosforge.engines.nextflow import param_args
from chronosforge.errors import StepError, StudyError
from chronosforge.runner import Command

APPROVED = {'status = "pending"': 'status = "approved"'}


def install_fake_fragpipe(root: Path, phospho_mass: bool = True) -> None:
    """An INVENTED stand-in for a FragPipe installation (not FragPipe)."""
    (root / "fragpipe/bin").mkdir(parents=True)
    (root / "fragpipe/workflows").mkdir(parents=True)
    exe = root / "fragpipe/bin/fragpipe"
    exe.write_text("#!/bin/sh\necho INVENTED fragpipe stand-in\n")
    exe.chmod(0o755)
    mods = "msfragger.INVENTED_var_mods=79.966,STY" if phospho_mass else "x=1"
    (root / "fragpipe/workflows/LFQ-phospho.workflow").write_text(f"# INVENTED\n{mods}\n")
    (root / "fragpipe/workflows/LFQ-MBR.workflow").write_text("# INVENTED\nx=1\n")


def files_under(p: Path) -> list[Path]:
    return sorted(x for x in p.rglob("*") if x.is_file()) if p.exists() else []


# ── dry runs ─────────────────────────────────────────────────────────────────


def test_dry_run_writes_nothing(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    path = make_study(tmp_path)
    install_fake_fragpipe(tmp_path)
    before = files_under(tmp_path)
    raw = Raw(path, dry_run=True)
    assert raw.fetch() is raw
    assert raw.phospho() is raw
    assert raw.protein() is raw
    raw.mrna()
    raw.adopt("phospho")
    assert files_under(tmp_path) == before
    err = capsys.readouterr().err
    assert "pridepy" not in err
    assert "files/checksum/PXD000000" in err
    assert "$ aria2c -i" in err
    assert "-j 2 -x 6 -s 6 -k 1M -c" in err
    assert "--headless --workflow" in err
    assert "nextflow run nf-core/rnaseq -r 3.28.0 -profile mamba" in err


def test_pending_study_runs_only_dry(tmp_path: Path):
    raw = Raw(make_study(tmp_path))
    with pytest.raises(StepError, match="pending"):
        raw.phospho()


def test_rejected_study_never_runs(tmp_path: Path):
    path = make_study(
        tmp_path,
        replace={'status = "pending"': 'status = "rejected"\nrejection_reason = "INVENTED"'},
    )
    with pytest.raises(StepError, match="rejected"):
        Raw(path, dry_run=True).phospho()


# ── FragPipe ─────────────────────────────────────────────────────────────────


def test_fragpipe_plan(tmp_path: Path):
    path = make_study(tmp_path)
    install_fake_fragpipe(tmp_path)
    raw = Raw(path)
    layer = raw.study.layers["phospho"]
    plan = fragpipe_engine.plan(raw.study, layer, raw.design("phospho"), raw.outdir, False)
    manifest = next(w for w in plan.writes if w.path.suffix == ".fp-manifest").text
    first = manifest.splitlines()[0].split("\t")
    assert first[0].endswith("INVphos_t0_r1_tech1.d")
    assert first[1:] == ["INVphos_t0_r1_tech1", "", "DDA"]
    workflow = next(w for w in plan.writes if w.path.suffix == ".workflow").text
    assert workflow.rstrip().endswith(f"database.db-path={raw.study.references['protein_fasta']}")
    unzip = [c for c in plan.commands if "zipfile" in c.argv]
    assert len(unzip) == 16
    fp = plan.commands[-1].argv
    assert fp[1:3] == ("--headless", "--workflow") and "--resume" not in fp
    assert "--resume" in plan.resume().__getitem__(-1).argv  # type: ignore[union-attr]
    assert plan.blockers == []


def test_fragpipe_experiment_names_follow_fragpipe():
    assert fragpipe_engine.experiment_name("a-b c.d_1") == "a_b_c_d_1"


def test_fragpipe_phospho_workflow_must_have_phospho(tmp_path: Path):
    path = make_study(tmp_path)
    install_fake_fragpipe(tmp_path, phospho_mass=False)
    raw = Raw(path)
    plan = fragpipe_engine.plan(
        raw.study, raw.study.layers["phospho"], raw.design("phospho"), raw.outdir, False
    )
    assert any("no phospho modification" in b for b in plan.blockers)


def test_fragpipe_missing_install_is_a_blocker_not_a_download(tmp_path: Path):
    raw = Raw(make_study(tmp_path))
    plan = fragpipe_engine.plan(
        raw.study, raw.study.layers["protein"], raw.design("protein"), raw.outdir, False
    )
    assert any("never" in b and "downloads" in b for b in plan.blockers)


# ── quantms / quantmsdiann ───────────────────────────────────────────────────


def _quantms_study(tmp_path: Path, engine: str, profile: str = "mamba") -> Raw:
    text = make_study(tmp_path).read_text()
    text = text.replace('engine = "fragpipe"', f'engine = "{engine}"')
    text = text.replace('profile = "mamba"', f'profile = "{profile}"')
    if engine == "quantmsdiann":
        text = text.replace('acquisition = "DDA"', 'acquisition = "DIA"')
        text = text.replace("phospho.sdrf.tsv", "phospho_dia.sdrf.tsv")
    path = make_study(tmp_path, toml=text)
    if engine == "quantmsdiann":
        sdrf = (tmp_path / "design/phospho.sdrf.tsv").read_text()
        sdrf = sdrf.replace("Data-dependent", "Data-independent")
        (tmp_path / "design/phospho_dia.sdrf.tsv").write_text(sdrf)
    return Raw(path)


def test_quantms_phospho_params_and_no_conda(tmp_path: Path):
    raw = _quantms_study(tmp_path, "quantms")
    plan = quantms_engine.plan(
        raw.study, raw.study.layers["phospho"], raw.design("phospho"), raw.outdir, False, []
    )
    argv = plan.commands[0].argv
    assert argv[:6] == ("nextflow", "run", "bigbio/quantms", "-r", "1.10.0", "-profile")
    assert plan.params["enable_mod_localization"] is True
    assert "Phospho (S)" in plan.params["variable_mods"]
    assert plan.params["onsite_target_modifications"] == "Phospho(S),Phospho(T),Phospho(Y)"
    assert plan.params["local_input_type"] == "d"
    assert any("no conda or mamba profile" in b for b in plan.blockers)


def test_quantms_protein_has_no_localisation(tmp_path: Path):
    raw = _quantms_study(tmp_path, "quantms", profile="apptainer")
    plan = quantms_engine.plan(
        raw.study, raw.study.layers["protein"], raw.design("protein"), raw.outdir, False, []
    )
    assert "enable_mod_localization" not in plan.params
    assert any("no working container engine" in b for b in plan.blockers)
    ok = quantms_engine.plan(
        raw.study,
        raw.study.layers["protein"],
        raw.design("protein"),
        raw.outdir,
        False,
        ["apptainer"],
    )
    assert ok.blockers == []


def test_quantms_phospho_override_without_phospho_rejected(tmp_path: Path):
    text = make_study(tmp_path).read_text().replace('engine = "fragpipe"', 'engine = "quantms"')
    text += '\n[params.quantms]\nvariable_mods = "Oxidation (M)"\n'
    raw = Raw(make_study(tmp_path, toml=text))
    with pytest.raises(StudyError, match="no phospho modification"):
        quantms_engine.plan(
            raw.study, raw.study.layers["phospho"], raw.design("phospho"), raw.outdir, False, []
        )


def test_quantmsdiann_qpx_needs_accession_and_reports_fasta(tmp_path: Path):
    raw = _quantms_study(tmp_path, "quantmsdiann")
    plan = quantms_engine.plan(
        raw.study, raw.study.layers["phospho"], raw.design("phospho"), raw.outdir, False, []
    )
    assert plan.params["enable_qpx_export"] is True
    assert plan.params["project_accession"] == "PXD000000"
    assert plan.params["mod_localization"] == "Phospho (S),Phospho (T),Phospho (Y)"
    assert any("cannot pass the search FASTA" in n for n in plan.notes)


def test_param_args():
    assert param_args({"a": 1, "on": True, "off": False, "skip": None}) == [
        "--a",
        "1",
        "--on",
        "--off",
        "false",
    ]


# ── rnaseq ───────────────────────────────────────────────────────────────────


def test_rnaseq_samplesheet_has_only_schema_columns(tmp_path: Path, capsys):
    raw = Raw(make_study(tmp_path), dry_run=True)
    raw.mrna()
    out = capsys.readouterr()
    assert "sample,fastq_1,fastq_2,strandedness\nINV_0h_1," in out.out
    assert "condition" not in out.out.split("sample,fastq_1")[1].splitlines()[0]
    assert "BLOCKED" not in out.err  # mamba profile: rnaseq has conda support


def test_mrna_needs_fetch_first(tmp_path: Path):
    csv = (
        "sample,condition,replicate,time,strandedness,run_accession\n"
        "A1,INV,1,0,auto,SRR0000001\nA2,INV,2,0,auto,SRR0000002\n"
    )
    raw = Raw(make_study(tmp_path, mrna_csv=csv, replace=APPROVED))
    with pytest.raises(Exception, match="run raw.fetch"):
        raw.mrna()


# ── the ledger: skip, again, resume ──────────────────────────────────────────


def fake_plan(raw: Raw, tmp_path: Path, code: int, marker: Path) -> Plan:
    inp = tmp_path / "invented_input.txt"
    if not inp.exists():
        inp.write_text("INVENTED input\n")
    script = f"open({str(marker)!r}, 'a').write('x'); raise SystemExit({code})"
    resume_script = f"open({str(marker)!r}, 'a').write('R'); raise SystemExit(0)"
    return Plan(
        step="phospho",
        engine="invented",
        outdir=tmp_path / "out",
        commands=[Command((sys.executable, "-c", script))],
        inputs=[inp],
        params={"p": 1},
        versions={"invented": "0"},
        resume=lambda: [Command((sys.executable, "-c", resume_script))],
    )


def test_ledger_skip_again_and_resume(tmp_path: Path):
    raw = Raw(make_study(tmp_path, replace=APPROVED))
    marker = tmp_path / "marker"
    with pytest.raises(StepError, match="exit 3"):
        raw._execute("phospho", fake_plan(raw, tmp_path, 3, marker), False, False)
    assert raw.ledger.entry("phospho")["status"] == "failed"
    raw._execute("phospho", fake_plan(raw, tmp_path, 0, marker), False, False)
    assert marker.read_text() == "xR"  # the second attempt resumed
    raw._execute("phospho", fake_plan(raw, tmp_path, 0, marker), False, False)
    assert marker.read_text() == "xR"  # finished and unchanged: skipped
    raw._execute("phospho", fake_plan(raw, tmp_path, 0, marker), False, True)
    assert marker.read_text() == "xRx"  # again=True
    (tmp_path / "invented_input.txt").write_text("INVENTED input, changed\n")
    raw._execute("phospho", fake_plan(raw, tmp_path, 0, marker), False, False)
    assert marker.read_text() == "xRxx"  # input changed: runs
    entry = raw.ledger.entry("phospho")
    assert entry["status"] == "finished" and len(entry["attempts"]) == 4
    assert all(len(v) == 64 for v in entry["input_sha256"].values())


def test_missing_inputs_listed(tmp_path: Path):
    raw = Raw(make_study(tmp_path, replace=APPROVED))
    install_fake_fragpipe(tmp_path)
    with pytest.raises(Exception, match=r"input\(s\) missing"):
        raw.phospho()


# ── archive checksums (PRIDE files/checksum) ─────────────────────────────────

INVENTED_CHECKSUM_TSV = (
    "File-Name\tFile-MD5Checksum\tFile-Size\n"
    "INVENTED_a.d.zip\t0123456789abcdef0123456789abcdef\t10\n"
    "INVENTED_b.d.zip\t\t10\n"
)


def test_parse_pride_checksum_tsv():
    from chronosforge.engines.fetch import parse_checksum_tsv

    assert parse_checksum_tsv(INVENTED_CHECKSUM_TSV) == {
        "INVENTED_a.d.zip": "0123456789abcdef0123456789abcdef",
        "INVENTED_b.d.zip": "",
    }
    with pytest.raises(ValueError, match="File-MD5Checksum"):
        parse_checksum_tsv("name\tmd5\n")


def test_verify_md5_counts_every_file(tmp_path: Path):
    import hashlib

    from chronosforge.engines.fetch import verify_md5

    good, bad, plain = (tmp_path / n for n in ("good.tsv", "bad.tsv", "plain.tsv"))
    for p in (good, bad, plain):
        p.write_text(f"INVENTED {p.name}\n")
    sums = {
        "good.tsv": hashlib.md5(good.read_bytes()).hexdigest(),
        "bad.tsv": "0" * 32,
        "plain.tsv": "",
    }
    files = {"good.tsv": good, "bad.tsv": bad, "plain.tsv": plain, "gone.tsv": tmp_path / "gone"}
    r = verify_md5(files, sums)
    assert r["md5_verified"] == ["good.tsv"]
    assert r["md5_mismatch"] == ["bad.tsv"]
    assert r["files_without_archive_checksum"] == ["plain.tsv"]
    assert r["files_missing_after_download"] == ["gone.tsv"]
    assert verify_md5(files, None)["archive_checksums"].startswith("unknown")


def test_after_failure_marks_step_failed(tmp_path: Path):
    """A failed check after the commands (e.g. an MD5 mismatch) fails the step."""
    raw = Raw(make_study(tmp_path, replace=APPROVED))
    marker = tmp_path / "marker"
    plan = fake_plan(raw, tmp_path, 0, marker)

    def after() -> dict:
        raise StepError("INVENTED: MD5 mismatch for x.tsv")

    plan.after = after
    with pytest.raises(StepError, match="MD5 mismatch"):
        raw._execute("phospho", plan, False, False)
    entry = raw.ledger.entry("phospho")
    assert entry["status"] == "failed"
    assert "MD5 mismatch" in entry["error"]


def test_adopt_fetch_checks_pride_md5(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    import hashlib

    from chronosforge.engines import fetch as fetch_engine

    root = make_study(tmp_path, replace=APPROVED)
    raw = Raw(root)
    table = raw.study.adopt["phospho"].file
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("INVENTED table\n")
    right = hashlib.md5(table.read_bytes()).hexdigest()

    monkeypatch.setattr(fetch_engine, "pride_checksums", lambda acc, **k: {table.name: right})
    raw.fetch("adopt")
    entry = raw.ledger.entry("fetch:adopt")
    assert entry["md5_verified"] == [table.name]

    monkeypatch.setattr(fetch_engine, "pride_checksums", lambda acc, **k: {table.name: "0" * 32})
    with pytest.raises(StepError, match="MD5"):
        Raw(root, again=True).fetch("adopt")


def test_adopt_fetch_uses_the_given_url(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    """An exact URL needs no PRIDE file listing: curl fetches it, the MD5 check follows."""
    Raw(make_study(tmp_path), dry_run=True).fetch("adopt")
    err = capsys.readouterr().err
    assert "$ curl -fL --create-dirs -o" in err
    assert "ftp://ftp.pride.ebi.ac.uk/pride/data/archive/INVENTED/PXD000000/STY_79.9663.tsv" in err
    assert "pridepy" not in err


# ── PRIDE subset download: aria2 from the SDRF's file URIs ────────────────────


def ms_designs(raw: Raw) -> dict:
    return {k: raw.design(k) for k in ("phospho", "protein")}


def test_pride_fetch_writes_an_aria2_input_file(tmp_path: Path):
    """Each run's comment[file uri] is listed once, with its layer's raw folder and name."""
    raw = Raw(make_study(tmp_path), dry_run=True)
    designs = ms_designs(raw)
    plan = fetch_engine.pride_plan(raw.study, designs, raw.outdir)
    assert plan is not None and plan.engine == "aria2c"
    (listing,) = [w for w in plan.writes if w.path.name == "pride_aria2.txt"]
    lines = listing.text.splitlines()
    uris = [x for x in lines if not x.startswith(" ")]
    n = sum(len(d.runs) for d in designs.values())
    assert len(uris) == n
    assert uris[0].startswith("ftp://ftp.pride.ebi.ac.uk/pride/data/archive/INVENTED/PXD000000/")
    first = designs["phospho"].runs[0]
    assert lines[1] == f"  dir={raw.study.layers['phospho'].raw_dir}"
    assert lines[2] == f"  out={first.data_file}"


def test_pride_fetch_needs_a_file_uri(tmp_path: Path):
    from conftest import sdrf_rows

    rows = sdrf_rows("enrichment of phosphorylated Protein", "INVphos", ["0", "10 min"])
    rows[0][-1] = ""
    raw = Raw(make_study(tmp_path, phospho_rows=rows), dry_run=True)
    with pytest.raises(StudyError, match=r"comment\[file uri\]"):
        fetch_engine.pride_plan(raw.study, ms_designs(raw), raw.outdir)


def test_pride_fetch_leaves_complete_files_out_of_aria2(tmp_path: Path):
    """A file without an aria2 control file is complete: only the MD5 check sees it again."""
    raw = Raw(make_study(tmp_path), dry_run=True)
    designs = ms_designs(raw)
    layer = raw.study.layers["phospho"]
    done, partial = designs["phospho"].runs[0].data_file, designs["phospho"].runs[1].data_file
    layer.raw_dir.mkdir(parents=True)
    (layer.raw_dir / done).write_text("INVENTED complete download\n")
    (layer.raw_dir / partial).write_text("INVENTED partial download\n")
    (layer.raw_dir / f"{partial}.aria2").write_text("INVENTED aria2 control file\n")
    plan = fetch_engine.pride_plan(raw.study, designs, raw.outdir)
    assert plan is not None
    (listing,) = [w for w in plan.writes if w.path.name == "pride_aria2.txt"]
    outs = [x.strip()[4:] for x in listing.text.splitlines() if x.strip().startswith("out=")]
    assert done not in outs and partial in outs
    assert done in plan.params["files"]  # still MD5-checked
    n = sum(len(d.runs) for d in designs.values())
    assert len(outs) == n - 1


def test_pride_fetch_with_everything_present_runs_no_aria2(tmp_path: Path):
    raw = Raw(make_study(tmp_path), dry_run=True)
    designs = ms_designs(raw)
    for name, d in designs.items():
        rd = raw.study.layers[name].raw_dir
        rd.mkdir(parents=True, exist_ok=True)
        for r in d.runs:
            (rd / r.data_file).write_text("INVENTED complete download\n")
    plan = fetch_engine.pride_plan(raw.study, designs, raw.outdir)
    assert plan is not None
    assert not any(c.argv[0] == "aria2c" for c in plan.commands)
