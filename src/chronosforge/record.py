"""Provenance and release, through hpc_storage (no scheduler needed).

``release()`` assembles a staging folder from the finished steps, writes
``provenance.yaml`` and ``config_used.yaml``, refuses any placeholder
(``FILL_IN``), and hands the folder to ``hpc_storage/scripts/finalize_release.py
publish``. That script validates it, writes the SHA-256 manifest and checksums,
anchors their digests in the external ledger and renames the folder into place
atomically. Nothing already released is changed.
"""

from __future__ import annotations

import getpass
import json
import re
import shutil
import sys
from pathlib import Path
from typing import Any

from .errors import Problem, StepError, StudyError
from .runner import Command, capture, now
from .schema import PINNED_COMMITS, PIPELINE_REPOS
from .study import Study

REPO = Path(__file__).resolve().parents[2]
FINALIZE = REPO / "hpc_storage" / "scripts" / "finalize_release.py"
SUBDIRS = ("qc", "summaries", "tables", "figures", "exports", "search", "quant", "reports")
_ID = re.compile(r"^[A-Z][A-Z0-9_]{2,31}$")
_VERSION = re.compile(r"^v\d+\.\d+\.\d+$")


def git_commit() -> str:
    code, text = capture(["git", "-C", str(REPO), "rev-parse", "HEAD"])
    if code != 0:
        return "unknown: not a git checkout"
    code2, dirty = capture(
        ["git", "-C", str(REPO), "status", "--porcelain", "--untracked-files=no"]
    )
    return text + (" (with uncommitted changes)" if code2 == 0 and dirty else "")


def release_target(study: Study) -> tuple[Path, Path, dict[str, str]]:
    raw = study.raw.get("release", {})
    file = str(study.path)
    problems = []
    for key in ("root", "ledger_dir", "project", "dataset", "analysis", "version"):
        if key not in raw:
            problems.append(Problem(file, f"release.{key}", "is required to release", "add it"))
    if problems:
        raise StudyError(problems)
    for key in ("project", "dataset", "analysis"):
        if not _ID.match(raw[key]):
            problems.append(
                Problem(file, f"release.{key}", f"{raw[key]!r} is not A-Z, 0-9, _ (3-32)", "")
            )
    if not _VERSION.match(raw["version"]):
        problems.append(Problem(file, "release.version", "must be vX.Y.Z", ""))
    root = (study.root / raw["root"]).resolve()
    if root.name != "results":
        problems.append(Problem(file, "release.root", "must be a folder named 'results'", ""))
    if problems:
        raise StudyError(problems)
    dest = root / raw["project"] / raw["dataset"] / raw["analysis"] / raw["version"]
    ledger = (study.root / raw["ledger_dir"]).resolve()
    ids = {k: raw[k] for k in ("project", "dataset", "analysis", "version")}
    return dest, ledger, ids


def _yaml(value: Any, indent: int = 0) -> str:
    """A small YAML writer (JSON scalars are valid YAML)."""
    pad = "  " * indent
    if isinstance(value, dict):
        if not value:
            return " {}\n"
        out = "\n"
        for k, v in value.items():
            out += f"{pad}{json.dumps(str(k))}:{_yaml(v, indent + 1)}"
        return out
    if isinstance(value, list):
        if not value:
            return " []\n"
        out = "\n"
        for v in value:
            body = _yaml(v, indent + 1)
            out += f"{pad}-{body}" if not body.startswith("\n") else f"{pad}-{body}"
        return out
    return f" {json.dumps(value)}\n"


def to_yaml(data: dict[str, Any]) -> str:
    return "".join(f"{k}:{_yaml(v, 1)}" for k, v in data.items())


def provenance(
    study: Study, steps: dict[str, dict[str, Any]], dest: Path, ids: dict[str, str]
) -> dict[str, Any]:
    software: dict[str, Any] = {"chronosforge": git_commit()}
    for key, entry in steps.items():
        for tool, version in entry.get("versions", {}).items():
            item: dict[str, Any] = {"version": version}
            if tool in PIPELINE_REPOS:
                item["repository"] = PIPELINE_REPOS[tool]
                item["tag_commit"] = PINNED_COMMITS.get(tool, "unknown")
            software[f"{key}:{tool}"] = item
        if entry.get("nextflow_version"):
            software[f"{key}:nextflow"] = entry["nextflow_version"]
    commands = [c for e in steps.values() for c in e.get("commands", [])]
    inputs = {k: e.get("input_sha256", {}) for k, e in steps.items()}
    return {
        "schema_version": "1.0",
        "project_id": ids["project"],
        "dataset_id": ids["dataset"],
        "analysis_id": ids["analysis"],
        "pipeline_version": ids["version"],
        "execution_timestamp": min(e["started"] for e in steps.values()),
        "operator": getpass.getuser(),
        "scheduler_job_id": "none: no scheduler (ChronosForge runs by Nextflow profile only)",
        "software": software,
        "git_commit": git_commit(),
        "command": "\n".join(commands) if commands else "adopt only: no command was run",
        "inputs": inputs,
        "output_directory": str(dest),
        "status": "COMPLETE",
        "study": {"id": study.id, "file": study.path.name, "accessions": dict(study.accessions)},
        "steps": steps,
        "container_digests": {
            k: (
                "none: profile uses conda/mamba environments"
                if any(p in e.get("profile", "") for p in ("conda", "mamba"))
                else "not recorded by ChronosForge (see reports/<step>/pipeline_info)"
            )
            for k, e in steps.items()
            if e.get("engine") in PIPELINE_REPOS
        },
        "recorded_at": now(),
    }


def assemble(
    study: Study,
    steps: dict[str, dict[str, Any]],
    stage: Path,
    dest: Path,
    ids: dict[str, str],
    files: dict[str, list[Path]],
) -> Path:
    """Build the staging folder. ``files`` maps a subfolder to the files to copy into it."""
    if stage.exists():
        shutil.rmtree(stage)
    for sub in SUBDIRS:
        (stage / sub).mkdir(parents=True)
    for sub, paths in files.items():
        for p in paths:
            target = stage / sub / p.name
            if p.is_dir():
                shutil.copytree(p, target)
            else:
                shutil.copy2(p, target)
    prov = to_yaml(provenance(study, steps, dest, ids))
    config = to_yaml({"study_file": study.path.read_text(encoding="utf-8")})
    for name, text in (("provenance.yaml", prov), ("config_used.yaml", config)):
        if "FILL_IN" in text:
            raise StepError(f"{name} would contain FILL_IN; refusing to release")
        (stage / name).write_text(text, encoding="utf-8")
    # finalize_release.py writes these two itself; they must exist to be replaced.
    (stage / "run_manifest.json").write_text("{}\n", encoding="utf-8")
    (stage / "checksums.sha256").write_text("# written by finalize_release.py\n")
    return stage


def publish_command(stage: Path, dest: Path, ledger: Path) -> Command:
    return Command(
        (
            sys.executable,
            str(FINALIZE),
            "publish",
            "--source",
            str(stage),
            "--destination",
            str(dest),
            "--ledger-dir",
            str(ledger),
        ),
        why="release: hpc_storage finalize_release.py (validate, manifest, ledger, atomic rename)",
    )
