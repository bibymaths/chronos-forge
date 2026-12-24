"""bigbio/quantms 1.10.0 (DDA) and bigbio/quantmsdiann v2.3.0 (DIA).

Both define no conda or mamba profile, so they need a container engine. On a
machine without one the plan is built, shown and recorded as blocked.

Parameter names and defaults are from each release's ``nextflow_schema.json``
and ``nextflow.config`` (docs/checked.md).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ..design import Design
from ..errors import Problem, StudyError
from ..runner import Command
from ..schema import PIPELINE_REPOS
from ..study import Layer, Study
from .base import Plan
from .nextflow import container_blocker, merged_params, nextflow_run

#: Phospho variable modifications, in the Unimod-name style the schemas ask for
#: (quantmsdiann's own default for --mod_localization uses the same spelling).
PHOSPHO_VARIABLE_MODS = "Oxidation (M),Phospho (S),Phospho (T),Phospho (Y)"
#: quantms --onsite_target_modifications, spelt as in quantms 1.10.0
#: conf/tests/test_localize.config (without its PhosphoDecoy(A) entry).
QUANTMS_ONSITE_TARGETS = "Phospho(S),Phospho(T),Phospho(Y)"
QUANTMSDIANN_MOD_LOCALIZATION = "Phospho (S),Phospho (T),Phospho (Y)"

QPX_FASTA_NOTE = (
    "quantmsdiann v2.3.0 cannot pass the search FASTA to its QPX export: the QPX_DIANN "
    "module takes no FASTA and qpxc's --protein-file only filters (docs/checked.md). "
    "The QPX files are handed over as they are; site positions in them are not checked "
    "against the FASTA"
)


def _input_type(design: Design) -> str:
    """quantms --local_input_type from the data-file names."""
    kinds = set()
    for r in design.runs:
        name = (r.data_file or "").lower()
        if name.endswith((".d", ".d.zip", ".d.tar", ".d.tar.gz")):
            kinds.add("d")
        elif name.endswith((".raw", ".raw.gz", ".raw.zip")):
            kinds.add("raw")
        elif name.endswith((".mzml", ".mzml.gz")):
            kinds.add("mzML")
        elif name.endswith(".dia"):
            kinds.add("dia")
        else:
            kinds.add(f"unknown ({name})")
    if len(kinds) != 1 or next(iter(kinds)).startswith("unknown"):
        raise StudyError(
            [
                Problem(
                    str(design.file),
                    "comment[data file]",
                    f"data files are of {len(kinds)} kinds: {sorted(kinds)}",
                    "one layer's raw files must all be .raw, .d, .mzML or .dia",
                )
            ]
        )
    return next(iter(kinds))


def _check_phospho_params(study: Study, pipeline: str, params: dict[str, Any]) -> None:
    file = str(study.path)
    problems = []
    mods = str(params.get("variable_mods", ""))
    if "phospho" not in mods.lower():
        problems.append(
            Problem(
                file,
                f"params.{pipeline}.variable_mods",
                f"is {mods!r}, which has no phospho modification",
                f"leave it out (ChronosForge uses {PHOSPHO_VARIABLE_MODS!r}) or add Phospho",
            )
        )
    if params.get("enable_mod_localization") is not True:
        problems.append(
            Problem(
                file,
                f"params.{pipeline}.enable_mod_localization",
                "must stay true for the phospho layer",
                "remove the override",
            )
        )
    if problems:
        raise StudyError(problems)


def plan(
    study: Study,
    layer: Layer,
    design: Design,
    outdir: Path,
    resume: bool,
    engines_found: list[str],
) -> Plan:
    pipeline = layer.engine
    assert pipeline in ("quantms", "quantmsdiann")
    step = layer.name
    launch = outdir / step / pipeline
    results = launch / "results"
    work = study.work / step / pipeline
    params: dict[str, Any] = {
        "input": str(layer.design),
        "database": str(study.references["protein_fasta"]),
        "root_folder": str(layer.raw_dir),
        "local_input_type": _input_type(design),
        "outdir": str(results),
    }
    notes: list[str] = []
    if pipeline == "quantmsdiann" and not layer.design.name.endswith(".sdrf.tsv"):
        raise StudyError(
            [
                Problem(
                    str(study.path),
                    f"layers.{step}.design",
                    f"is {layer.design.name}; quantmsdiann v2.3.0 requires a .sdrf.tsv name",
                    "rename the SDRF to <name>.sdrf.tsv",
                )
            ]
        )
    if step == "phospho":
        params["variable_mods"] = PHOSPHO_VARIABLE_MODS
        params["enable_mod_localization"] = True
        if pipeline == "quantms":
            params["onsite_target_modifications"] = QUANTMS_ONSITE_TARGETS
        else:
            params["mod_localization"] = QUANTMSDIANN_MOD_LOCALIZATION
    if pipeline == "quantmsdiann":
        pride = study.accessions.get("pride", ())
        if not pride:
            raise StudyError(
                [
                    Problem(
                        str(study.path),
                        "accessions.pride",
                        "is empty; quantmsdiann's QPX export requires --project_accession",
                        "add the PRIDE accession",
                    )
                ]
            )
        params["enable_qpx_export"] = True
        params["project_accession"] = pride[0]
        notes.append(QPX_FASTA_NOTE)
    if params["local_input_type"] == "d" and any(
        (r.data_file or "").lower().endswith(".zip") for r in design.runs
    ):
        notes.append(
            "the raw files are zipped Bruker .d folders; quantms documents compressed "
            "variants for --local_input_type d, but this was not tried (unverified)"
        )
    final = merged_params(study, pipeline, params)
    if step == "phospho":
        _check_phospho_params(study, pipeline, final)
    why = f"{step}: {PIPELINE_REPOS[pipeline]} {study.pipelines[pipeline]}"

    def build(res: bool) -> list[Command]:
        return [nextflow_run(study, pipeline, params, launch, work, res, why)]

    blocker = container_blocker(study, pipeline, engines_found)
    raw_files = [layer.raw_dir / (r.data_file or "") for r in design.runs]
    return Plan(
        step=step,
        engine=pipeline,
        outdir=results,
        commands=build(resume),
        inputs=[layer.design, study.references["protein_fasta"], *raw_files],
        params=final,
        versions={pipeline: study.pipelines[pipeline]},
        blockers=[blocker] if blocker else [],
        notes=notes,
        resume=lambda: build(True),
    )
