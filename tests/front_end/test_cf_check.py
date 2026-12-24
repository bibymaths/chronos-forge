"""check() and the command line, with tool lookups replaced (results must not
depend on the machine the tests run on). Studies are INVENTED."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
from conftest import make_study

from chronosforge import Raw, checks
from chronosforge.cli import main


def fake_machine(monkeypatch: pytest.MonkeyPatch, userns: bool, tools: set[str]) -> None:
    def capture(argv: list[str], timeout: float = 30) -> tuple[int, str]:
        if argv[0] == "unshare":
            return (0, "") if userns else (1, "write failed /proc/self/uid_map: INVENTED")
        if argv[0] == "nextflow":
            return 0, "nextflow version 25.10.4.INVENTED"
        if argv[0] == "java":
            return 0, 'openjdk version "17.0.0" INVENTED'
        if argv[0] in ("docker", "podman"):
            return 1, "permission denied (INVENTED)"
        return 127, ""

    monkeypatch.setattr(checks, "capture", capture)
    monkeypatch.setattr(
        checks.shutil, "which", lambda t: f"/invented/bin/{t}" if t in tools else None
    )


def by_item(raw: Raw) -> dict[str, checks.Finding]:
    return {f.item: f for f in raw.findings}


def test_check_reports_everything_at_once(tmp_path: Path, monkeypatch, capsys):
    text = (
        make_study(tmp_path)
        .read_text()
        .replace(
            'engine = "fragpipe"\nraw_dir = "raw/protein"',
            'engine = "quantms"\nraw_dir = "raw/protein"',
        )
    )
    path = make_study(tmp_path, toml=text)
    fake_machine(monkeypatch, userns=False, tools={"mamba", "apptainer", "docker"})
    raw = Raw(path).check()
    f = by_item(raw)
    assert f["status"].level == "warn"
    assert f["rootless containers (unshare -Ur true)"].level == "warn"
    assert "uid_map" in f["rootless containers (unshare -Ur true)"].detail
    assert "cannot start containers" in f["apptainer"].detail
    assert "no conda or mamba support" in f["bigbio/quantms"].detail
    assert f["fragpipe.executable"].level == "missing"
    assert f["references.protein_fasta"].level == "missing"
    assert "fetch() downloads them" in f["raw phospho"].detail
    out = capsys.readouterr().out
    assert "missing" in out.splitlines()[-1]
    assert not raw.ok


def test_gate7_reports_different_time_points(tmp_path: Path, monkeypatch):
    fake_machine(monkeypatch, userns=True, tools={"mamba"})
    raw = Raw(make_study(tmp_path)).check()
    assert by_item(raw)["gate 7"].level == "warn"


def test_working_userns_makes_apptainer_usable(tmp_path: Path, monkeypatch):
    fake_machine(monkeypatch, userns=True, tools={"apptainer", "mamba"})
    _, engines = checks.tool_findings(Raw(make_study(tmp_path)).study, needs_nextflow=False)
    assert engines == ["apptainer"]


def test_cli_dry_run_and_exit_codes(tmp_path: Path, capsys):
    path = make_study(tmp_path)
    assert main(["phospho", str(path), "--dry-run"]) == 0
    assert "--headless" in capsys.readouterr().err
    assert main(["phospho", str(path)]) == 2  # pending: refused
    assert "pending" in capsys.readouterr().err
    assert main(["status", str(path)]) == 0


def test_python_m_chronosforge_help():
    out = subprocess.run(
        [sys.executable, "-m", "chronosforge", "--help"], capture_output=True, text=True
    )
    assert out.returncode == 0
    for step in ("check", "fetch", "phospho", "protein", "mrna", "adopt", "exports", "release"):
        assert step in out.stdout
