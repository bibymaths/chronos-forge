"""MaxQuant from the command line: an MS engine for raw DDA files (Bruker timsTOF or Thermo).

MaxQuant is never downloaded here and its licence is never accepted for you:
``[maxquant] dir`` points to your own unpacked MaxQuant folder. It runs on
.NET 8 (``dotnet-runtime`` 8 from conda-forge, in the pixi environment). Facts
used here are in docs/checked.md (MaxQuantCmd 2.9.0.0, read 2026-12-24).

The commands, each shown before it runs:

1. ``.d.zip`` runs are unpacked next to the zips (MaxQuant reads ``.d`` folders).
2. ``dotnet MaxQuantCmd.dll --create`` writes MaxQuant's own default mqpar.xml
   for the version you installed: ``--LCMSType TD --instrumentType BT``
   (TIMS-DDA, Bruker TIMS) for ``.d`` runs, ``ST``/``TO`` (standard DDA,
   Orbitrap) for ``.raw`` runs, with ``--useLFQ --useMBR``.
3. ``python -m chronosforge.engines.mqpar`` sets one experiment per run (the
   run's sample name, which becomes its ``Intensity <experiment>`` column),
   ``numThreads``, ``Phospho (STY)`` as a variable modification for the
   phospho layer only, and any ``[params.maxquant]`` overrides.
4. ``dotnet MaxQuantCmd.dll mqpar.xml --dryrun`` prints MaxQuant's job table.
5. ``dotnet MaxQuantCmd.dll mqpar.xml`` runs it.

mqpar.xml 2.9.0 has no setting for the output folder, so MaxQuant writes
``combined/`` next to the raw files (in the layer's ``raw_dir``); ``after()``
looks there and fails if the expected table is missing.
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path
from typing import Any

from ..design import Design
from ..errors import Problem, StepError, StudyError
from ..runner import Command
from ..study import Layer, Study
from .base import Plan, WriteFile

PHOSPHO_MOD = "Phospho (STY)"
SITE_TABLE = f"{PHOSPHO_MOD}Sites.txt"
PROTEIN_TABLE = "proteinGroups.txt"

#: file kind -> (--LCMSType, --instrumentType), from MaxQuantCmd 2.9.0 --help
RUN_TYPES = {".d": ("TD", "BT"), ".raw": ("ST", "TO")}


def _run_path(layer: Layer, data_file: str) -> tuple[Path, Path | None, str]:
    """The path MaxQuant reads, the zip to unpack first (if any), and the run kind."""
    f = layer.raw_dir / data_file
    low = data_file.lower()
    if low.endswith(".d.zip"):
        return layer.raw_dir / data_file[: -len(".zip")], f, ".d"
    if low.endswith(".d"):
        return f, None, ".d"
    if low.endswith(".raw"):
        return f, None, ".raw"
    return f, None, Path(low).suffix


def plan(study: Study, layer: Layer, design: Design, outdir: Path, resume: bool) -> Plan:
    mq = study.maxquant
    step = layer.name
    dll = mq.cmd_dll
    assert dll is not None and mq.dir is not None and mq.version is not None
    launch = outdir / step / "maxquant"
    base = launch / "mqpar_base.xml"
    mqpar = launch / "mqpar.xml"
    spec_file = launch / "mqpar_spec.json"
    combined = layer.raw_dir / "combined"
    problems: list[Problem] = []
    blockers: list[str] = []
    notes: list[str] = []

    files: list[str] = []
    experiments: list[str] = []
    kinds: set[str] = set()
    unpack: list[Command] = []
    reads: list[Path] = []
    for r in design.runs:
        assert r.data_file
        path, zipped, kind = _run_path(layer, r.data_file)
        kinds.add(kind)
        if "___" in r.sample:
            problems.append(
                Problem(
                    str(design.file),
                    r.sample,
                    "contains '___'; ptmcurve reads 'Intensity <name>___<n>' columns as "
                    "multiplicity splits and would skip this run",
                    "rename the run's sample",
                )
            )
        files.append(str(path))
        experiments.append(r.sample)
        reads.append(zipped or path)
        if zipped is not None:
            unpack.append(
                Command(
                    (sys.executable, "-m", "zipfile", "-e", str(zipped), str(layer.raw_dir)),
                    why=f"{step}: unpack {zipped.name} (MaxQuant reads the .d folder)",
                )
            )
    if len(design.runs) < 2:
        problems.append(
            Problem(
                str(design.file),
                "runs",
                f"has {len(design.runs)} run; MaxQuant 2.9.0's label-free quantification needs "
                "at least two (it stops with 'LFQ requires at least two experiments')",
                "add a second run to the layer",
            )
        )
    unknown = sorted(k for k in kinds if k not in RUN_TYPES)
    if unknown:
        problems.append(
            Problem(
                str(design.file),
                "comment[data file]",
                f"has file type(s) {unknown}; the MaxQuant route takes .d, .d.zip or .raw",
                "",
            )
        )
    if len(kinds) > 1:
        problems.append(
            Problem(
                str(design.file),
                "comment[data file]",
                f"mixes {sorted(kinds)}; one MaxQuant run takes one instrument type",
                "split the runs into separate studies",
            )
        )
    if problems:
        raise StudyError(problems)
    lcms, instrument = RUN_TYPES[next(iter(kinds))]

    if not dll.is_file():
        blockers.append(
            f"MaxQuant not found at {dll}; install it yourself (ChronosForge never downloads "
            "it or accepts its licence) and set [maxquant] dir to its folder"
        )
    elif lcms == "TD" and not (mq.dir / "bin" / "libtimsdata.so").is_file():
        blockers.append(
            f"{mq.dir}/bin/libtimsdata.so not found: this MaxQuant cannot read Bruker .d "
            "files on Linux"
        )
    if shutil.which("dotnet") is None:
        blockers.append("dotnet not found; MaxQuant needs the .NET 8 runtime (pixi install)")
    if unpack:
        notes.append(
            f"{len(unpack)} zipped .d folder(s) are unpacked next to the zips before MaxQuant "
            "runs; this needs about as much disk again as the zips' contents"
        )
    notes.append(
        f"MaxQuant writes its results to {combined} (mqpar.xml has no output-folder setting) "
        "and its intermediate files next to the raw files"
    )
    notes.append(
        "a failed MaxQuant run starts again from its first job; MaxQuant's --dryrun job table "
        "and --partial-processing can continue from a later job by hand"
    )

    add = [PHOSPHO_MOD] if step == "phospho" else []
    forbid = [] if step == "phospho" else [PHOSPHO_MOD]
    # The settings first, so a dry run shows them before the long run lists.
    spec: dict[str, Any] = {
        "add_variable_modifications": add,
        "forbid_variable_modifications": forbid,
        "num_threads": mq.threads,
        "overrides": dict(study.params.get("maxquant", {})),
        "files": files,
        "experiments": experiments,
    }
    fasta = study.references["protein_fasta"]
    create = [
        "dotnet",
        str(dll),
        "--create",
        "--newMqpar",
        str(base),
        "--LCMSType",
        lcms,
        "--instrumentType",
        instrument,
        "--pathFasta",
        str(fasta),
        "--pathRawFileFolder",
        str(layer.raw_dir),
        "--useLFQ",
        "--useMBR",
    ]
    if mq.threads:
        create += ["--numThreads", str(mq.threads)]
    commands = [
        *unpack,
        Command(tuple(create), cwd=launch, why=f"{step}: MaxQuant's default mqpar.xml"),
        Command(
            (
                sys.executable,
                "-m",
                "chronosforge.engines.mqpar",
                str(base),
                str(spec_file),
                str(mqpar),
            ),
            cwd=launch,
            why=f"{step}: set runs, threads and modifications in mqpar.xml",
        ),
        Command(
            ("dotnet", str(dll), str(mqpar), "--dryrun"),
            cwd=launch,
            why=f"{step}: MaxQuant job table",
        ),
        Command(("dotnet", str(dll), str(mqpar)), cwd=launch, why=f"{step}: MaxQuant {mq.version}"),
    ]

    def after() -> dict[str, Any]:
        txt = combined / "txt"
        site = txt / SITE_TABLE
        protein = txt / PROTEIN_TABLE
        want = site if step == "phospho" else protein
        if not want.is_file():
            raise StepError(
                f"{step}: MaxQuant finished but {want} is missing; see {combined}/proc for its logs"
            )
        return {
            "site_tables": [str(site)] if site.is_file() else [],
            "protein_table": str(protein) if protein.is_file() else None,
            "evidence": str(txt / "evidence.txt") if (txt / "evidence.txt").is_file() else None,
            "mqpar_used": str(mqpar),
            "combined": str(combined),
        }

    return Plan(
        step=step,
        engine="maxquant",
        outdir=combined,
        commands=commands,
        writes=[
            WriteFile(spec_file, json.dumps(spec, indent=1) + "\n", f"{step}: mqpar.xml edits")
        ],
        inputs=[layer.design, fasta, dll, *reads],
        params={"lcms_type": lcms, "instrument_type": instrument, **spec},
        versions={"maxquant": f"{mq.version} (as stated in the study file)"},
        blockers=blockers,
        notes=notes,
        after=after,
    )
