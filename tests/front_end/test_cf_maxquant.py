"""MaxQuant engine: mqpar.xml editing, the plan, checks and hand-off. INVENTED data only.

No MaxQuant and no .NET runtime are used: the installation is an invented
folder with an empty MaxQuantCmd.dll, and mqpar.xml is a small invented file
shaped like the one MaxQuantCmd 2.9.0 --create writes (docs/checked.md).
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import make_study

from chronosforge import Raw
from chronosforge.engines import maxquant as mq_engine
from chronosforge.engines.mqpar import MqparError, edit_mqpar
from chronosforge.errors import StepError, StudyError
from chronosforge.ptmcurve import NO, YES, reads

APPROVED = {'status = "pending"': 'status = "approved"'}

# INVENTED: the shape of MaxQuantCmd 2.9.0 --create output, cut down.
INVENTED_MQPAR = """<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams xmlns:xsd="http://www.w3.org/2001/XMLSchema">
   <fastaFiles><FastaFileInfo><fastaFilePath>/invented/x.fasta</fastaFilePath></FastaFileInfo></fastaFiles>
   <maxQuantVersion>2.9.0.0</maxQuantVersion>
   <numThreads>4</numThreads>
   <filePaths><string>/invented/raw/INVENTED_a.d</string></filePaths>
   <experiments><string>INVENTED_a.d</string></experiments>
   <fractions><short>32767</short></fractions>
   <ptms><boolean>False</boolean></ptms>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <referenceChannel><string></string></referenceChannel>
   <parameterGroups>
      <parameterGroup>
         <lcmsRunType>TIMS-DDA</lcmsRunType>
         <lfqMode>1</lfqMode>
         <maxNmods>5</maxNmods>
         <variableModifications>
            <string>Oxidation (M)</string>
            <string>Acetyl (Protein N-term)</string>
         </variableModifications>
      </parameterGroup>
   </parameterGroups>
   <matchBetweenRuns>True</matchBetweenRuns>
</MaxQuantParams>
"""

MAXQUANT_TOML = """
[maxquant]
dir = "maxquant"
version = "2.9.0.0"
threads = 8
"""


FP = 'engine = "fragpipe"\nraw_dir = "raw/{}"'
MQ = 'engine = "maxquant"\nraw_dir = "raw/{}"'
TO_MAXQUANT = {
    FP.format("phospho"): MQ.format("phospho"),
    FP.format("protein"): MQ.format("protein"),
    "[layers.phospho]": MAXQUANT_TOML + "\n[layers.phospho]",
}


def mq_study(root: Path, approved: bool = True, extra: dict[str, str] | None = None) -> Path:
    replace = {
        **TO_MAXQUANT,
        **(APPROVED if approved else {}),
        **(extra or {}),
    }
    return make_study(root, replace=replace)


def install_fake_maxquant(root: Path) -> Path:
    """An INVENTED stand-in for a MaxQuant folder (not MaxQuant)."""
    b = root / "maxquant/bin"
    b.mkdir(parents=True)
    (b / "MaxQuantCmd.dll").write_text("INVENTED, not MaxQuant\n")
    (b / "libtimsdata.so").write_text("INVENTED\n")
    return root / "maxquant"


# ── mqpar.xml editing ───────────────────────────────────────────────────────


def _edit(tmp_path: Path, **spec: object) -> str:
    base = tmp_path / "base.xml"
    base.write_text(INVENTED_MQPAR, encoding="utf-8")
    out = tmp_path / "mqpar.xml"
    full = {
        "files": ["/inv/raw/A.d", "/inv/raw/B.d"],
        "experiments": ["A", "B"],
        "add_variable_modifications": [],
        "forbid_variable_modifications": [],
        "num_threads": 8,
        "overrides": {},
    }
    full.update(spec)
    edit_mqpar(base, full, out)
    return out.read_text(encoding="utf-8")


def test_mqpar_sets_one_entry_per_run(tmp_path: Path):
    xml = _edit(tmp_path)
    assert xml.startswith('<?xml version="1.0" encoding="utf-8"?>')
    assert xml.count("<string>/inv/raw/") == 2 and "INVENTED_a.d" not in xml
    assert "<string>A</string>" in xml and "<string>B</string>" in xml
    assert xml.count("<short>32767</short>") == 2
    assert xml.count("<boolean>False</boolean>") == 2
    assert xml.count("<int>0</int>") == 2
    assert "<numThreads>8</numThreads>" in xml


def test_mqpar_adds_phospho_once(tmp_path: Path):
    xml = _edit(tmp_path, add_variable_modifications=["Phospho (STY)", "Phospho (STY)"])
    assert xml.count("<string>Phospho (STY)</string>") == 1
    assert "<string>Oxidation (M)</string>" in xml


def test_mqpar_refuses_forbidden_modification(tmp_path: Path):
    base = tmp_path / "base.xml"
    base.write_text(
        INVENTED_MQPAR.replace("<string>Oxidation (M)</string>", "<string>Phospho (STY)</string>"),
        encoding="utf-8",
    )
    spec = {
        "files": ["/a.d"],
        "experiments": ["A"],
        "forbid_variable_modifications": ["Phospho (STY)"],
    }
    with pytest.raises(MqparError, match="Phospho"):
        edit_mqpar(base, spec, tmp_path / "out.xml")


def test_mqpar_overrides_must_match_one_element(tmp_path: Path):
    assert "<maxNmods>3</maxNmods>" in _edit(tmp_path, overrides={"maxNmods": 3})
    assert "<matchBetweenRuns>False</matchBetweenRuns>" in _edit(
        tmp_path, overrides={"matchBetweenRuns": False}
    )
    with pytest.raises(MqparError, match="no element"):
        _edit(tmp_path, overrides={"noSuchINVENTEDSetting": 1})
    with pytest.raises(MqparError, match="not a single value"):
        _edit(tmp_path, overrides={"variableModifications": "x"})


def test_mqpar_run_lists_must_agree(tmp_path: Path):
    with pytest.raises(MqparError, match="2 files but 1 experiments"):
        _edit(tmp_path, experiments=["A"])


def test_mqpar_command_line(tmp_path: Path):
    base = tmp_path / "base.xml"
    base.write_text(INVENTED_MQPAR, encoding="utf-8")
    spec = tmp_path / "spec.json"
    spec.write_text(json.dumps({"files": ["/x/A.d"], "experiments": ["A"]}))
    out = tmp_path / "mqpar.xml"
    r = subprocess.run(
        [sys.executable, "-m", "chronosforge.engines.mqpar", str(base), str(spec), str(out)],
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    assert "<string>A</string>" in out.read_text()


# ── the study file ──────────────────────────────────────────────────────────


def test_maxquant_needs_dir_and_version(tmp_path: Path):
    path = mq_study(tmp_path, extra={'version = "2.9.0.0"\n': ""})
    with pytest.raises(StudyError, match=r"maxquant\.version"):
        Raw(path)


def test_maxquant_is_dda_only(tmp_path: Path):
    path = mq_study(
        tmp_path,
        extra={
            'engine = "maxquant"\nraw_dir = "raw/phospho"\nacquisition = "DDA"': (
                'engine = "maxquant"\nraw_dir = "raw/phospho"\nacquisition = "DIA"'
            )
        },
    )
    with pytest.raises(StudyError, match="DDA only"):
        Raw(path)


# ── the plan ────────────────────────────────────────────────────────────────


def test_maxquant_phospho_plan(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    install_fake_maxquant(tmp_path)
    raw = Raw(mq_study(tmp_path), dry_run=True)
    before = sorted(p for p in tmp_path.rglob("*") if p.is_file())
    raw.phospho()
    assert sorted(p for p in tmp_path.rglob("*") if p.is_file()) == before
    err = capsys.readouterr().err
    assert "MaxQuantCmd.dll --create --newMqpar" in err
    assert "--LCMSType TD --instrumentType BT" in err
    assert "--useLFQ --useMBR --numThreads 8" in err
    assert "-m chronosforge.engines.mqpar" in err
    assert "--dryrun" in err
    assert "-m zipfile -e" in err  # .d.zip runs are unpacked first
    plan = mq_engine.plan(
        raw.study, raw.study.layers["phospho"], raw.design("phospho"), raw.outdir, False
    )
    spec = json.loads(next(w.text for w in plan.writes if w.path.name.endswith(".json")))
    assert spec["add_variable_modifications"] == ["Phospho (STY)"]
    assert spec["experiments"] == [r.sample for r in raw.design("phospho").runs]
    assert all(f.endswith(".d") for f in spec["files"])
    assert plan.versions["maxquant"].startswith("2.9.0.0")


def test_maxquant_protein_plan_forbids_phospho(tmp_path: Path):
    install_fake_maxquant(tmp_path)
    raw = Raw(mq_study(tmp_path), dry_run=True)
    plan = mq_engine.plan(
        raw.study, raw.study.layers["protein"], raw.design("protein"), raw.outdir, False
    )
    spec = json.loads(next(w.text for w in plan.writes if w.path.name.endswith(".json")))
    assert spec["add_variable_modifications"] == []
    assert spec["forbid_variable_modifications"] == ["Phospho (STY)"]


def test_maxquant_missing_install_is_a_blocker(tmp_path: Path):
    raw = Raw(mq_study(tmp_path))
    with pytest.raises(StepError, match="MaxQuant not found"):
        raw.phospho()


def test_maxquant_refuses_names_ptmcurve_would_misread(tmp_path: Path):
    from conftest import sdrf_rows

    rows = sdrf_rows("enrichment of phosphorylated Protein", "INV___phos", ["0", "10 min"])
    install_fake_maxquant(tmp_path)
    raw = Raw(
        make_study(
            tmp_path,
            replace={**TO_MAXQUANT, **APPROVED},
            phospho_rows=rows,
        ),
        dry_run=True,
    )
    with pytest.raises(StudyError, match="___"):
        raw.phospho()


def test_maxquant_after_needs_the_site_table(tmp_path: Path):
    install_fake_maxquant(tmp_path)
    raw = Raw(mq_study(tmp_path))
    layer = raw.study.layers["phospho"]
    plan = mq_engine.plan(raw.study, layer, raw.design("phospho"), raw.outdir, False)
    assert plan.after is not None
    with pytest.raises(StepError, match="Phospho \\(STY\\)Sites.txt"):
        plan.after()
    txt = layer.raw_dir / "combined/txt"
    txt.mkdir(parents=True)
    (txt / "Phospho (STY)Sites.txt").write_text("INVENTED\n")
    (txt / "proteinGroups.txt").write_text("INVENTED\n")
    found = plan.after()
    assert found["site_tables"] == [str(txt / "Phospho (STY)Sites.txt")]
    assert found["protein_table"] == str(txt / "proteinGroups.txt")


def test_maxquant_outputs_reach_exports(tmp_path: Path):
    install_fake_maxquant(tmp_path)
    raw = Raw(mq_study(tmp_path))
    layer = raw.study.layers["phospho"]
    plan = mq_engine.plan(raw.study, layer, raw.design("phospho"), raw.outdir, False)
    txt = layer.raw_dir / "combined/txt"
    txt.mkdir(parents=True)
    (txt / "Phospho (STY)Sites.txt").write_text("INVENTED\n")
    # No MaxQuant here: drop its commands and raw inputs and keep only the bookkeeping.
    plan.commands = []
    plan.inputs = [layer.design]
    plan.blockers = []  # dotnet may or may not be on this machine
    raw._execute("phospho", plan, False, False)
    table = raw.exports()
    row = next(r for r in table if r["layer"] == "phospho" and "Sites" in r["file"])
    assert row["read by ptmcurve today"] == "yes"
    design = (raw.outdir / "exports/phospho_design.csv").read_text().splitlines()
    assert design[1].split(",")[0] == raw.design("phospho").runs[0].sample


# ── ptmcurve verdicts and check() ───────────────────────────────────────────


def test_ptmcurve_reads_maxquant_sites():
    verdict, why = reads(Path("combined/txt/Phospho (STY)Sites.txt"))
    assert verdict == YES and "2.9.0" in why
    assert reads(Path("combined/txt/proteinGroups.txt"))[0] == NO


def test_check_reports_maxquant(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    from chronosforge import checks

    raw = Raw(mq_study(tmp_path, approved=False))
    found = checks.maxquant_findings(raw.study, dotnet_runtimes="")
    text = "\n".join(str(f) for f in found)
    assert "maxquant.dir" in text and "not found" in text
    assert ".NET 8" in text
    install_fake_maxquant(tmp_path)
    ok = checks.maxquant_findings(
        raw.study, dotnet_runtimes="Microsoft.NETCore.App 8.0.34 [/invented/shared]\n"
    )
    levels = {f.item: f.level for f in ok}
    assert levels["maxquant.dir"] == checks.OK
    assert levels["dotnet"] == checks.OK


def test_check_compares_maxquant_version(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """MaxQuantCmd --version prints its version but exits non-zero; the text counts."""
    from chronosforge import checks

    install_fake_maxquant(tmp_path)
    raw = Raw(mq_study(tmp_path, approved=False))
    monkeypatch.setattr(checks.shutil, "which", lambda name: "/invented/bin/" + name)
    monkeypatch.setattr(checks, "capture", lambda argv: (1, "MaxQuantCmd 2.9.0.0\n"))
    f = checks.maxquant_version_finding(raw.study)
    assert f is not None and f.level == checks.OK
    monkeypatch.setattr(checks, "capture", lambda argv: (1, "MaxQuantCmd 2.6.1.0\n"))
    f = checks.maxquant_version_finding(raw.study)
    assert f is not None and f.level == checks.MISSING and "2.6.1.0" in f.detail


def test_maxquant_needs_two_runs_per_layer(tmp_path: Path):
    """MaxQuant 2.9.0 stops with 'LFQ requires at least two experiments' on one run."""
    from conftest import sdrf_rows

    rows = sdrf_rows("enrichment of phosphorylated Protein", "INVphos", ["0"], reps=1)[:1]
    install_fake_maxquant(tmp_path)
    path = make_study(tmp_path, replace={**TO_MAXQUANT, **APPROVED}, phospho_rows=rows)
    raw = Raw(path, dry_run=True)
    with pytest.raises(StudyError, match="at least two"):
        raw.phospho()
