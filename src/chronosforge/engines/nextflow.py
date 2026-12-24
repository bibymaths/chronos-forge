"""``nextflow run`` for a pinned release of a public pipeline."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ..runner import Command
from ..schema import CONDA_PROFILES, CONTAINER_ONLY, CONTAINER_PROFILES, PIPELINE_REPOS
from ..study import Study


def param_args(params: dict[str, Any]) -> list[str]:
    """``{"a": 1, "flag": True, "off": False}`` -> ``--a 1 --flag --off false``."""
    out: list[str] = []
    for name, value in params.items():
        if value is True:
            out.append(f"--{name}")
        elif value is False:
            out += [f"--{name}", "false"]
        elif value is None:
            continue
        else:
            out += [f"--{name}", str(value)]
    return out


def profile_names(profile: str) -> list[str]:
    return [p.strip() for p in profile.split(",") if p.strip()]


def container_blocker(study: Study, pipeline: str, engines_found: list[str]) -> str | None:
    """Why ``pipeline`` cannot run here, or ``None``."""
    profile = study.profile_for(pipeline)
    names = profile_names(profile)
    if pipeline in CONTAINER_ONLY:
        if any(n in CONDA_PROFILES for n in names):
            return (
                f"{PIPELINE_REPOS[pipeline]} {study.pipelines.get(pipeline)} has no conda or "
                f"mamba profile; it needs a container engine (docker, singularity, apptainer "
                f"or podman). Profile '{profile}' cannot run it"
            )
    wanted = [n for n in names if n in CONTAINER_PROFILES]
    if wanted and not any(w in engines_found for w in wanted):
        return (
            f"profile '{profile}' needs {', '.join(wanted)}, and no working container engine "
            "was found on this machine (see check())"
        )
    if pipeline in CONTAINER_ONLY and not wanted:
        return f"{PIPELINE_REPOS[pipeline]} needs a container profile; '{profile}' is not one"
    return None


def nextflow_run(
    study: Study,
    pipeline: str,
    params: dict[str, Any],
    launch: Path,
    work: Path,
    resume: bool,
    why: str,
) -> Command:
    """The command for one pipeline run.

    ``launch`` is the folder Nextflow starts in; it keeps ``.nextflow/`` (the
    resume cache) and ``.nextflow.log``, so a step always uses the same one.
    Parameters from ``[params.<pipeline>]`` are added after ChronosForge's own.
    """
    release = study.pipelines[pipeline]
    argv = [
        "nextflow",
        "run",
        PIPELINE_REPOS[pipeline],
        "-r",
        release,
        "-profile",
        study.profile_for(pipeline),
        "-work-dir",
        str(work),
    ]
    for config in study.nextflow_config:
        argv += ["-c", str(config)]
    if resume:
        argv.append("-resume")
    extra = dict(study.params.get(pipeline, {}))
    merged = {**params, **extra}
    argv += param_args(merged)
    env: dict[str, str] = {}
    if study.conda_cache:
        env["NXF_CONDA_CACHEDIR"] = str(study.conda_cache)
    return Command(tuple(argv), cwd=launch, env=env, why=why)


def merged_params(study: Study, pipeline: str, params: dict[str, Any]) -> dict[str, Any]:
    return {**params, **study.params.get(pipeline, {})}
