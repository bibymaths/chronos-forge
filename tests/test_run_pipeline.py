"""Orchestration-level tests for run_pipeline.sh (never executes a real phase)."""
import os
import shlex
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _run(tmp_path, *args):
    env = {**os.environ, "LOG_DIR": str(tmp_path), "PYTHON_BIN": sys.executable}
    return subprocess.run(
        ["bash", "run_pipeline.sh", *args],
        cwd=ROOT, env=env, capture_output=True, text=True, timeout=60,
    )


def test_phospho_layer_hard_error(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "phospho", "--dry-run")
    assert r.returncode == 2
    assert "no validated site-level (phosphosite) statistical route" in r.stderr
    assert "[DRY-RUN]" not in r.stdout


def test_protein_dry_run_wiring(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "protein",
             "--ms-time-unit", "minutes", "--dry-run")
    assert r.returncode == 0, r.stderr
    out = r.stdout
    for needle in ("ingest_study.py", "--protein-dir", "--rna-dir", "--layer_json",
                   f"--outdir {ROOT}/results", "--time-unit minutes"):
        assert needle in out, needle
    assert "uniprot_to_ensembl.tsv" not in out
    assert f"mkdir -p {ROOT}/results/clean/protein" in out
    assert f"mkdir -p {ROOT}/results/clean/rna" in out
    assert f"--outdir {ROOT}/results/db_local" in out
    assert f"--outdir {ROOT}/results/studies" in out


REAL = ("--execution-mode", "real", "--organism", "Homo sapiens", "--ms-enrichment", "none")


def test_real_mode_requires_ms_time_unit(tmp_path):
    # B1: the default mode is synthetic, so real mode is passed explicitly.
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "protein", *REAL, "--dry-run")
    assert r.returncode != 0
    assert "--ms-time-unit" in r.stderr


def test_real_mode_time_unit_not_needed_when_phase4_skipped(tmp_path):
    r = _run(tmp_path, "--study-id", "TEST001", "--layer", "protein", "--execution-mode", "real",
             "--skip-phases", "1,2,3,4,5", "--dry-run")
    assert r.returncode == 0, r.stderr


def test_invalid_time_unit_and_mode_rejected(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein",
             "--ms-time-unit", "weeks", "--dry-run")
    assert r.returncode != 0
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein",
             "--execution-mode", "bogus", "--dry-run")
    assert r.returncode != 0


def test_synthetic_mode_without_time_unit_ok(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein",
             "--execution-mode", "synthetic", "--dry-run")
    assert r.returncode == 0, r.stderr
    assert "--execution-mode synthetic" in r.stdout


# ── final fix wave: B1 synthetic default, B2 organism, B3 enrichment ──


def test_default_execution_mode_is_synthetic(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", "--dry-run")
    assert r.returncode == 0, r.stderr
    assert "mode      : synthetic" in r.stdout
    assert "--execution-mode real" not in r.stdout
    assert r.stdout.count("--execution-mode synthetic") == 2  # MS and RNA ETL
    assert "--organism Homo sapiens" in r.stdout  # synthetic default organism


def test_real_mode_full_flags_ok(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", *REAL,
             "--skip-phases", "1,2", "--ms-time-unit", "minutes", "--dry-run")
    assert r.returncode == 0, r.stderr
    assert "--execution-mode real" in r.stdout
    assert "--sample-enrichment none" in r.stdout


def test_real_mode_requires_organism(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", "--execution-mode", "real",
             "--skip-phases", "1,2", "--ms-enrichment", "none", "--ms-time-unit", "minutes",
             "--dry-run")
    assert r.returncode != 0
    assert "--organism" in r.stderr


@pytest.mark.parametrize("skip", ["", "1", "2"])
def test_real_mode_refuses_placeholder_phases_1_and_2(tmp_path, skip):
    # Phase 1 gives downloaded files an invented TNF design and phase 2 always
    # runs "-profile docker,test", so a real run must skip both.
    extra = ("--skip-phases", skip) if skip else ()
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", *REAL,
             "--ms-time-unit", "minutes", *extra, "--dry-run")
    assert r.returncode == 2, r.stderr
    assert "phases 1 and 2 cannot run with --execution-mode real" in r.stderr


def test_real_mode_requires_unenriched_ms(tmp_path):
    for extra in ((), ("--ms-enrichment", "phospho"), ("--ms-enrichment", "unknown")):
        r = _run(tmp_path, "--study-id", "T", "--layer", "protein", "--execution-mode", "real",
                 "--organism", "Homo sapiens", "--ms-time-unit", "minutes", *extra, "--dry-run")
        assert r.returncode != 0, extra
        assert "enriched" in r.stderr


def test_ms_enrichment_passed_to_ms_etl(tmp_path):
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", "--dry-run")
    assert r.stdout.count("--sample-enrichment unknown") == 1  # MS ETL only, default unknown
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", "--ms-enrichment", "phospho",
             "--dry-run")
    assert r.returncode == 0, r.stderr
    assert "--sample-enrichment phospho" in r.stdout
    r = _run(tmp_path, "--study-id", "T", "--layer", "protein", "--ms-enrichment", "bogus",
             "--dry-run")
    assert r.returncode != 0


# ── B1/C1: every documented run_pipeline.sh example runs as written ──

# The legacy README moved to docs/legacy/README.md (it documents run_pipeline.sh).
DOCS = [ROOT / "docs" / "legacy" / "README.md", ROOT / "ChronosForge_Curation_Reference.md"]


def _doc_examples():
    import re
    cmds = []
    for doc in DOCS:
        lines = doc.read_text(encoding="utf-8").splitlines()
        i = 0
        while i < len(lines):
            line = lines[i]
            inline = re.findall(r"`(bash run_pipeline\.sh[^`]*)`", line)
            if inline:
                cmds += [(doc.name, i + 1, c) for c in inline]
            elif "bash run_pipeline.sh" in line:
                start = i
                cmd = re.search(r"bash run_pipeline\.sh.*?(?=\s{2,}\S|$)", line).group(0).rstrip()
                while cmd.endswith("\\"):
                    i += 1
                    cmd = cmd[:-1] + " " + lines[i].strip()
                cmds.append((doc.name, start + 1, cmd))
            i += 1
    return cmds


def test_doc_examples_found():
    names = {d for d, _, _ in _doc_examples()}
    # The curation guide no longer documents run_pipeline.sh (it describes study
    # files); any example it does contain is still executed below.
    assert "README.md" in names
    # Guard against the extractor silently finding nothing: the README must keep
    # both a dry-run example and a real-mode example (each executed below).
    readme = [c for d, _, c in _doc_examples() if d == "README.md"]
    assert any("--dry-run" in c for c in readme)
    assert any("--execution-mode real" in c for c in readme)
    assert len(_doc_examples()) >= 5


@pytest.mark.parametrize("doc,line,cmd", _doc_examples(), ids=lambda v: str(v)[:60])
def test_doc_example_runs_as_written(tmp_path, doc, line, cmd):
    argv = shlex.split(cmd)
    assert argv[:2] == ["bash", "run_pipeline.sh"]
    args = argv[2:]
    if "--help" not in args and "--dry-run" not in args:
        # A real (non-dry-run) example must state real mode and its required flags.
        for flag in ("--execution-mode", "--ms-time-unit", "--organism", "--ms-enrichment"):
            assert flag in args, f"{doc}:{line}: real-run example lacks {flag}"
        assert args[args.index("--execution-mode") + 1] == "real", f"{doc}:{line}"
        args = [*args, "--dry-run"]
    r = _run(tmp_path, *args)
    assert r.returncode == 0, f"{doc}:{line}: {cmd}\n{r.stderr}"
