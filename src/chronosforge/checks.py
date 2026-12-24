"""``Raw.check()``: everything a study needs, all reported at once.

Looks for Nextflow, Java, the tools of each profile (mamba/conda, or a
container engine), whether rootless containers can work here
(``unshare -Ur true``), FragPipe, disk space, every input, and a valid design
per layer, and applies the screening gates of ChronosForge_Curation_Reference.md.
Nothing is installed, downloaded or started (apart from short version queries).
"""

from __future__ import annotations

import re
import shutil
from dataclasses import dataclass
from pathlib import Path

from .design import Design, read_design
from .errors import StudyError
from .runner import capture
from .schema import (
    CONDA_PROFILES,
    CONTAINER_ONLY,
    CONTAINER_PROFILES,
    PINNED_RELEASES,
    PIPELINE_REPOS,
)
from .study import Study
from .timepoints import _IN_SECONDS

NEXTFLOW_MIN = (25, 10, 4)  # every pinned release: nextflowVersion '!>=25.10.4'
JAVA_MIN = 17

OK, WARN, MISSING = "ok", "warn", "missing"


@dataclass(frozen=True)
class Finding:
    level: str  # ok | warn | missing
    item: str
    detail: str

    def __str__(self) -> str:
        mark = {"ok": "ok     ", "warn": "WARN   ", "missing": "MISSING"}[self.level]
        return f"{mark} {self.item}: {self.detail}"


def _version(text: str) -> tuple[int, ...] | None:
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", text)
    return tuple(int(x) for x in m.groups()) if m else None


def tool_findings(study: Study, needs_nextflow: bool) -> tuple[list[Finding], list[str]]:
    """Findings about installed tools, and the container profiles that work here."""
    out: list[Finding] = []
    profiles: set[str] = set()
    for p in [study.profile, *study.profiles.values()]:
        profiles.update(x.strip() for x in p.split(",") if x.strip())

    if needs_nextflow:
        code, text = capture(["nextflow", "-version"])
        v = _version(text) if code == 0 else None
        if v is None:
            out.append(Finding(MISSING, "nextflow", "not found (pixi installs it: pixi install)"))
        elif v < NEXTFLOW_MIN:
            out.append(
                Finding(MISSING, "nextflow", f"{'.'.join(map(str, v))} is older than 25.10.4")
            )
        else:
            out.append(Finding(OK, "nextflow", ".".join(map(str, v))))
        code, text = capture(["java", "-version"])
        m = re.search(r'version "(\d+)', text)
        if code != 0 or not m:
            out.append(Finding(MISSING, "java", "not found (pixi installs OpenJDK 17)"))
        elif int(m.group(1)) < JAVA_MIN:
            out.append(Finding(MISSING, "java", f"{m.group(1)} is older than 17"))
        else:
            out.append(Finding(OK, "java", text.splitlines()[0]))

    if profiles & set(CONDA_PROFILES):
        for tool in sorted(profiles & set(CONDA_PROFILES)):
            path = shutil.which(tool)
            out.append(
                Finding(OK, tool, path)
                if path
                else Finding(MISSING, tool, "not found (pixi installs mamba: pixi install)")
            )

    engines: list[str] = []
    code, text = capture(["unshare", "-Ur", "true"])
    userns = code == 0
    out.append(
        Finding(
            OK if userns else WARN,
            "rootless containers (unshare -Ur true)",
            "works" if userns else f"fails: {text or code}",
        )
    )
    for engine in ("docker", "podman"):
        if shutil.which(engine):
            code, text = capture([engine, "info"])
            if code == 0:
                engines.append(engine)
                out.append(Finding(OK, engine, "the daemon answers"))
            else:
                last = text.splitlines()[-1] if text else str(code)
                out.append(Finding(WARN, engine, f"installed but not usable: {last}"))
    for engine in ("apptainer", "singularity"):
        if shutil.which(engine):
            if userns:
                engines.append(engine)
                out.append(Finding(OK, engine, "installed; user namespaces work"))
            else:
                out.append(
                    Finding(
                        WARN,
                        engine,
                        "installed, but unprivileged user namespaces are off, so it cannot "
                        "start containers without an administrator",
                    )
                )
    wanted = sorted(profiles & set(CONTAINER_PROFILES))
    for w in wanted:
        if w not in engines:
            out.append(Finding(MISSING, f"profile {w}", "no working container engine for it"))
    return out, engines


def pipeline_findings(study: Study, engines: list[str]) -> list[Finding]:
    out: list[Finding] = []
    used = {layer.engine for layer in study.layers.values()}
    for pipeline in sorted(CONTAINER_ONLY):
        repo = PIPELINE_REPOS[pipeline]
        release = study.pipelines.get(pipeline, PINNED_RELEASES[pipeline])
        tail = "" if pipeline in used else " (not used by this study)"
        if engines:
            out.append(
                Finding(OK, repo, f"{release}: container engine available ({engines}){tail}")
            )
        else:
            out.append(
                Finding(
                    WARN if pipeline in used else OK,
                    repo,
                    f"{release} has no conda or mamba support and needs a container engine "
                    "(docker, singularity, apptainer or podman); none works here, so it runs "
                    f"as a dry run only{tail}",
                )
            )
    if "fragpipe" in used:
        fp = study.fragpipe
        for name, path in (
            ("fragpipe.executable", fp.executable),
            (
                "fragpipe.workflow_phospho",
                fp.workflow_phospho if "phospho" in study.layers else None,
            ),
            (
                "fragpipe.workflow_protein",
                fp.workflow_protein if "protein" in study.layers else None,
            ),
        ):
            if path is None:
                continue
            if str(path).startswith("$"):
                var = str(path).split("/")[0]
                out.append(
                    Finding(
                        MISSING,
                        name,
                        f"{var} is not set; point it to your FragPipe installation (it is "
                        "never downloaded here, nor its licence accepted)",
                    )
                )
                continue
            out.append(
                Finding(OK, name, str(path))
                if path.is_file()
                else Finding(
                    MISSING,
                    name,
                    f"{path} not found; install FragPipe yourself (it is never downloaded "
                    "here, nor its licence accepted)",
                )
            )
    return out


def _existing_parent(p: Path) -> Path:
    while not p.exists() and p != p.parent:
        p = p.parent
    return p


def disk_findings(study: Study) -> list[Finding]:
    out = []
    seen: set[Path] = set()
    for label, p in (("run.outdir", study.outdir), ("run.work", study.work)):
        base = _existing_parent(p)
        if base in seen:
            continue
        seen.add(base)
        free = shutil.disk_usage(base).free / 1e9
        out.append(Finding(OK, f"disk ({label})", f"{free:,.0f} GB free at {base}"))
    return out


def input_findings(study: Study) -> tuple[list[Finding], dict[str, Design]]:
    out: list[Finding] = []
    designs: dict[str, Design] = {}
    for name, path in sorted(study.references.items()):
        out.append(
            Finding(OK, f"references.{name}", str(path))
            if path.is_file()
            else Finding(MISSING, f"references.{name}", f"{path} not found")
        )
    for name, layer in study.layers.items():
        try:
            d = read_design(study, name)
        except StudyError as exc:
            for p in exc.problems:
                out.append(Finding(MISSING, f"design {name}", str(p)))
            continue
        designs[name] = d
        out.append(Finding(OK, f"design {name}", f"{len(d.runs)} runs, {len(d.excluded)} excluded"))
        for sample, reason in sorted(d.excluded.items()):
            out.append(Finding(OK, f"excluded {name}", f"{sample}: {reason}"))
        for note in d.notes:
            out.append(Finding(OK, f"design {name}", note))
        for w in d.warnings:
            out.append(Finding(WARN, f"gate 4 ({name})", w))
        if name == "mrna":
            missing = [
                r.sample
                for r in d.runs
                if r.fastq_1 and not (layer.design.parent / r.fastq_1).exists()
            ]
            fetchable = sum(1 for r in d.runs if not r.fastq_1 and r.run_accession)
            if missing:
                out.append(Finding(MISSING, "raw mrna", f"{len(missing)} FASTQ file(s) not found"))
            if fetchable:
                out.append(Finding(OK, "raw mrna", f"{fetchable} run(s) to download with fetch()"))
        else:
            absent = [
                r.data_file
                for r in d.runs
                if r.data_file
                and not (layer.raw_dir / r.data_file).exists()
                and not (layer.raw_dir / r.data_file.removesuffix(".zip")).exists()
            ]
            if absent and study.accessions.get("pride"):
                out.append(
                    Finding(
                        WARN,
                        f"raw {name}",
                        f"{len(absent)} of {len(d.runs)} raw files not in {layer.raw_dir} yet; "
                        "fetch() downloads them",
                    )
                )
            elif absent:
                out.append(Finding(MISSING, f"raw {name}", f"{len(absent)} raw files not found"))
            else:
                out.append(Finding(OK, f"raw {name}", f"all {len(d.runs)} files present"))
    for name, a in sorted(study.adopt.items()):
        out.append(
            Finding(OK, f"adopt.{name}.file", str(a.file))
            if a.file.is_file()
            else Finding(WARN, f"adopt.{name}.file", f"{a.file} not downloaded yet")
        )
        out.append(
            Finding(OK, f"adopt.{name}.design", str(a.design))
            if a.design.is_file()
            else Finding(MISSING, f"adopt.{name}.design", f"{a.design} not found")
        )
    return out, designs


def gate_findings(study: Study, designs: dict[str, Design]) -> list[Finding]:
    """Gates 1, 2, 5 and 7 (3, 4 and 6 are enforced by the loader and the design readers)."""
    out: list[Finding] = []
    if study.layers or study.adopt:
        out.append(Finding(OK, "gate 1", "raw files or an adopted table for every layer named"))
    missing = [n for n in study.layers if n not in designs]
    out.append(
        Finding(MISSING, "gate 2", f"no valid design for {missing}")
        if missing
        else Finding(OK, "gate 2", "a design for every run")
    )
    out.append(Finding(OK, "gate 3", "a time unit for every layer (checked when loading)"))
    out.append(Finding(OK, "gate 5", "enrichment declared and matched for every MS run"))
    out.append(Finding(OK, "gate 6", f"{study.organism} (taxon {study.taxon})"))
    if len(designs) > 1:
        times = {
            n: sorted({r.time * _IN_SECONDS[r.time_unit] for r in d.runs})
            for n, d in designs.items()
        }
        first = next(iter(times.values()))
        same = all(t == first for t in times.values())
        detail = "; ".join(f"{n}: {len(t)} time points" for n, t in times.items())
        out.append(
            Finding(OK, "gate 7", f"same time points in every layer ({detail})")
            if same
            else Finding(WARN, "gate 7", f"layers have different time points ({detail})")
        )
    return out


def status_finding(study: Study) -> Finding:
    if study.status == "approved":
        return Finding(OK, "status", "approved")
    if study.status == "rejected":
        return Finding(MISSING, "status", f"rejected: {study.rejection_reason}")
    return Finding(
        WARN,
        "status",
        "pending: steps run with dry_run=True only until a person sets status = 'approved'",
    )
