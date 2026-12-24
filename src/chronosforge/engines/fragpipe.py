"""FragPipe headless: the default engine for raw DDA files on a machine without containers.

FragPipe is never downloaded here and its licence is never accepted for you:
``[fragpipe] executable`` points to your own installation. Facts used here are
in docs/checked.md (FragPipe 25.0 headless documentation, read 2026-12-24).

What ChronosForge writes:

* ``<layer>.fp-manifest``: tab-separated, no header; one line per run with the
  path of the ``.d`` folder (or ``.raw``/``.mzML`` file), the experiment (the
  sample name with characters other than letters, digits and ``_`` replaced
  by ``_``, as FragPipe does), an empty bioreplicate and ``DDA``. One
  experiment per run keeps one column per run in FragPipe's tables.
* ``<layer>.workflow``: your workflow file, unchanged, followed by
  ``database.db-path=<protein_fasta>`` and any ``[params.fragpipe]`` lines.
  The last value of a key wins (FragPipe reads the file as name=value pairs);
  this was not tried here (unverified).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any

from ..design import Design
from ..errors import Problem, StudyError
from ..runner import Command
from ..study import Layer, Study
from .base import Plan, WriteFile

PHOSPHO_MASS = "79.966"


def experiment_name(sample: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]", "_", sample)


def _run_path(layer: Layer, data_file: str) -> tuple[Path, Path | None]:
    """The path FragPipe reads, and the zip to unpack first (if any)."""
    f = layer.raw_dir / data_file
    if data_file.lower().endswith(".d.zip"):
        return layer.raw_dir / data_file[: -len(".zip")], f
    return f, None


def plan(study: Study, layer: Layer, design: Design, outdir: Path, resume: bool) -> Plan:
    fp = study.fragpipe
    step = layer.name
    file = str(study.path)
    wf_src = fp.workflow_phospho if step == "phospho" else fp.workflow_protein
    assert fp.executable is not None and wf_src is not None and fp.version is not None
    launch = outdir / step / "fragpipe"
    workdir = launch / "results"
    blockers: list[str] = []
    notes: list[str] = []
    problems: list[Problem] = []
    if " " in str(workdir):
        problems.append(
            Problem(file, "run.outdir", "contains a space; FragPipe refuses such a workdir", "")
        )

    lines: list[str] = []
    unpack: list[Command] = []
    reads: list[Path] = []
    for r in design.runs:
        assert r.data_file
        path, zipped = _run_path(layer, r.data_file)
        if " " in str(path):
            problems.append(
                Problem(str(design.file), r.sample, "path has a space; FragPipe refuses it", "")
            )
        lines.append(f"{path}\t{experiment_name(r.sample)}\t\tDDA")
        reads.append(zipped or path)
        if zipped is not None:
            unpack.append(
                Command(
                    (sys.executable, "-m", "zipfile", "-e", str(zipped), str(layer.raw_dir)),
                    why=f"{step}: unpack {zipped.name} (FragPipe reads the .d folder)",
                )
            )
    if problems:
        raise StudyError(problems)
    if unpack:
        notes.append(
            f"{len(unpack)} zipped .d folder(s) are unpacked next to the zips before FragPipe "
            "runs; this needs about as much disk again as the zips' contents"
        )
    manifest = launch / f"{step}.fp-manifest"
    workflow = launch / f"{step}.workflow"
    overrides = {"database.db-path": str(study.references["protein_fasta"])}
    overrides.update({k: str(v) for k, v in study.params.get("fragpipe", {}).items()})
    if wf_src.is_file():
        base = wf_src.read_text(encoding="utf-8")
        if step == "phospho" and PHOSPHO_MASS not in base:
            blockers.append(
                f"{wf_src} sets no phospho modification ({PHOSPHO_MASS} Da on STY); "
                "use a phospho workflow such as LFQ-phospho"
            )
    else:
        base = ""
        blockers.append(f"FragPipe workflow not found: {wf_src}")
    if not fp.executable.is_file():
        blockers.append(
            f"FragPipe not found at {fp.executable}; install it yourself (ChronosForge never "
            "downloads it or accepts its licence) and set [fragpipe] executable"
        )
    tail = "\n".join(f"{k}={v}" for k, v in overrides.items())
    wf_text = (
        f"{base.rstrip()}\n\n# Added by ChronosForge (last value wins):\n{tail}\n"
        if base
        else f"# workflow {wf_src} not found; would add:\n{tail}\n"
    )

    def build(res: bool) -> list[Command]:
        argv = [
            str(fp.executable),
            "--headless",
            "--workflow",
            str(workflow),
            "--manifest",
            str(manifest),
            "--workdir",
            str(workdir),
        ]
        if fp.threads:
            argv += ["--threads", str(fp.threads)]
        if fp.ram:
            argv += ["--ram", str(fp.ram)]
        if res:
            argv.append("--resume")
        return [
            *unpack,
            Command(tuple(argv), cwd=launch, why=f"{step}: FragPipe {fp.version} headless"),
        ]

    def after() -> dict[str, Any]:
        found = {
            "site_tables": sorted(str(p) for p in workdir.glob("combined_site*.tsv")),
            "protein_table": str(workdir / "combined_protein.tsv")
            if (workdir / "combined_protein.tsv").is_file()
            else None,
            "fragpipe_workflow_used": str(workdir / "fragpipe.workflow")
            if (workdir / "fragpipe.workflow").is_file()
            else None,
            "logs": sorted(str(p) for p in workdir.glob("log_*.txt")),
        }
        return found

    params: dict[str, Any] = {
        "workflow_source": str(wf_src),
        "overrides": overrides,
        "threads": fp.threads,
        "ram": fp.ram,
        "experiments": {r.sample: experiment_name(r.sample) for r in design.runs},
    }
    return Plan(
        step=step,
        engine="fragpipe",
        outdir=workdir,
        commands=build(resume),
        writes=[
            WriteFile(manifest, "\n".join(lines) + "\n", f"{step}: FragPipe manifest"),
            WriteFile(workflow, wf_text, f"{step}: FragPipe workflow"),
        ],
        inputs=[layer.design, study.references["protein_fasta"], wf_src, *reads],
        params=params,
        versions={"fragpipe": f"{fp.version} (as stated in the study file)"},
        blockers=blockers,
        notes=notes,
        after=after,
        resume=lambda: build(True),
    )
