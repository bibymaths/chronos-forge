"""Load and validate ``studies/<id>.toml``.

Every problem is collected and reported at once (:class:`StudyError`), each
naming the file, the field and the fix. Relative paths are resolved against
the folder of the study file.
"""

from __future__ import annotations

import os
import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .errors import Problem, StudyError
from .schema import (
    FIELDS,
    LAYERS,
    MS_ENGINES,
    MS_LAYERS,
    PINNED_RELEASES,
    SDRF_REPLICATE,
    SDRF_TECH_REPLICATE,
    Field,
)
from .timepoints import layer_unit

_ID = re.compile(r"^[a-z0-9][a-z0-9_]*$")


@dataclass(frozen=True)
class Layer:
    """One layer of a study (``phospho``, ``protein`` or ``mrna``)."""

    name: str
    design: Path
    time_unit: str  # stored unit: s, min or h
    declared_time_unit: str  # as written; 'd' means days were converted to hours
    engine: str
    raw_dir: Path
    acquisition: str | None = None
    label: str | None = None
    enrichment: str | None = None
    condition_columns: tuple[str, ...] = ()
    time_column: str | None = None
    replicate_column: str = SDRF_REPLICATE
    tech_replicate_column: str = SDRF_TECH_REPLICATE
    exclude: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class Adopted:
    """A table somebody else produced, used in place of running a pipeline."""

    layer: str
    file: Path
    source: str
    tool: str
    tool_version: str
    design: Path
    url: str | None = None
    sha256: str | None = None


@dataclass(frozen=True)
class FragPipe:
    """A FragPipe installation the user provides (never downloaded here)."""

    executable: Path | None
    version: str | None
    workflow_phospho: Path | None
    workflow_protein: Path | None
    threads: int = 0
    ram: int = 0


@dataclass(frozen=True)
class MaxQuant:
    """A MaxQuant installation the user provides (never downloaded here)."""

    dir: Path | None
    version: str | None
    threads: int = 0

    @property
    def cmd_dll(self) -> Path | None:
        return self.dir / "bin" / "MaxQuantCmd.dll" if self.dir else None


@dataclass(frozen=True)
class Study:
    """A validated study file."""

    path: Path
    id: str
    title: str
    status: str
    organism: str
    taxon: int
    accessions: dict[str, tuple[str, ...]]
    references: dict[str, Path]
    profile: str
    profiles: dict[str, str]
    work: Path
    outdir: Path
    conda_cache: Path | None
    nextflow_config: tuple[Path, ...]
    pipelines: dict[str, str]
    fragpipe: FragPipe
    maxquant: MaxQuant
    params: dict[str, dict[str, Any]]
    layers: dict[str, Layer]
    adopt: dict[str, Adopted]
    rejection_reason: str | None = None
    curated_by: str | None = None
    raw: dict[str, Any] = field(default_factory=dict, repr=False)

    @property
    def root(self) -> Path:
        return self.path.parent

    def profile_for(self, pipeline: str) -> str:
        """The Nextflow profile for one pipeline."""
        return self.profiles.get(pipeline, self.profile)


def _lookup(data: dict[str, Any], dotted: str) -> tuple[bool, Any]:
    cur: Any = data
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return False, None
        cur = cur[part]
    return True, cur


def _type_name(t: type | tuple[type, ...]) -> str:
    if isinstance(t, tuple):
        return " or ".join(x.__name__ for x in t)
    return {"str": "a string", "int": "an integer", "list": "a list", "dict": "a table"}.get(
        t.__name__, t.__name__
    )


def _check_field(
    f: Field, key: str, data: dict[str, Any], file: str, problems: list[Problem]
) -> None:
    present, value = _lookup(data, key)
    if not present:
        if f.required:
            problems.append(Problem(file, key, "is required and missing", f"add it: {f.help}"))
        return
    if isinstance(value, bool) or not isinstance(value, f.type):
        problems.append(
            Problem(
                file,
                key,
                f"must be {_type_name(f.type)}, got {value!r}",
                f.help,
            )
        )
        return
    if f.allowed and value not in f.allowed:
        allowed = ", ".join(repr(a) for a in f.allowed)
        problems.append(Problem(file, key, f"is {value!r}; allowed: {allowed}", f.help))
    if isinstance(value, str) and not value.strip():
        problems.append(Problem(file, key, "is empty", f.help))


def _unknown_keys(
    data: dict[str, Any], file: str, problems: list[Problem], prefix: str = ""
) -> None:
    free_tables = {"params.fetchngs", "params.quantms", "params.quantmsdiann", "params.rnaseq"}
    free_tables |= {"params.fragpipe", "params.maxquant", "run.profiles"}
    for k, v in data.items():
        key = f"{prefix}{k}"
        generic = re.sub(r"^(layers|adopt)\.[^.]+", r"\1.<layer>", key)
        if generic in free_tables or re.match(r"^layers\.<layer>\.exclude$", generic):
            continue
        if isinstance(v, dict) and not any(f.key == generic for f in FIELDS):
            if key in ("layers", "adopt"):
                for name in v:
                    if name not in LAYERS:
                        problems.append(
                            Problem(
                                file,
                                f"{key}.{name}",
                                f"unknown layer {name!r}",
                                "use phospho, protein or mrna",
                            )
                        )
            _unknown_keys(v, file, problems, f"{key}.")
            continue
        if not any(f.key == generic for f in FIELDS):
            problems.append(
                Problem(
                    file,
                    key,
                    "is not a known field",
                    "check the spelling against studies/_template.toml",
                )
            )


def _path(root: Path, text: str) -> Path:
    """Expand ``~`` and ``$VARS``; resolve against the study folder. An unset
    variable stays in the path (``$FRAGPIPE_HOME/...``), so check() can name it."""
    expanded = os.path.expandvars(os.path.expanduser(text))
    if expanded.startswith("$"):
        return Path(expanded)
    p = Path(expanded)
    return Path(os.path.normpath(p if p.is_absolute() else root / p))


def load_study(path: str | os.PathLike[str]) -> Study:
    """Read and validate a study file. Raises :class:`StudyError` listing every problem."""
    p = Path(path).resolve()
    file = str(path)
    if not p.is_file():
        raise StudyError([Problem(file, "", "file not found", "check the path")])
    try:
        data = tomllib.loads(p.read_text(encoding="utf-8"))
    except tomllib.TOMLDecodeError as exc:
        raise StudyError(
            [Problem(file, "", f"is not valid TOML ({exc})", "fix the syntax")]
        ) from exc

    problems: list[Problem] = []
    _unknown_keys(data, file, problems)
    for f in FIELDS:
        if f.key.startswith(("layers.<layer>.", "adopt.<layer>.")):
            continue
        _check_field(f, f.key, data, file, problems)
    layers_raw = data.get("layers", {}) if isinstance(data.get("layers"), dict) else {}
    adopt_raw = data.get("adopt", {}) if isinstance(data.get("adopt"), dict) else {}
    for table, names in (("layers", layers_raw), ("adopt", adopt_raw)):
        for name in names:
            if name not in LAYERS:
                continue
            for f in FIELDS:
                if f.key.startswith(f"{table}.<layer>."):
                    _check_field(f, f.key.replace("<layer>", name), data, file, problems)
    if not layers_raw and not adopt_raw:
        problems.append(
            Problem(file, "layers", "no layer is defined", "add [layers.phospho], [layers.protein]")
        )

    study_id = data.get("id")
    if isinstance(study_id, str):
        if not _ID.match(study_id):
            problems.append(
                Problem(file, "id", f"{study_id!r} is not a valid id", "use a-z, 0-9 and _")
            )
        elif study_id != p.stem:
            problems.append(
                Problem(file, "id", f"is {study_id!r} but the file is {p.name}", "make them equal")
            )
    if data.get("status") == "rejected" and not data.get("rejection_reason"):
        problems.append(
            Problem(file, "rejection_reason", "is required when status is 'rejected'", "add it")
        )
    accessions = data.get("accessions", {})
    if not any(accessions.get(k) for k in ("pride", "geo", "sra", "doi")):
        problems.append(
            Problem(file, "accessions", "names no accession", "add the PRIDE/GEO/SRA ids or a DOI")
        )

    # Layer rules.
    for name, raw in layers_raw.items():
        if name not in LAYERS or not isinstance(raw, dict):
            continue
        key = f"layers.{name}"
        engine = raw.get("engine")
        if name in MS_LAYERS:
            for req in ("acquisition", "label", "enrichment", "condition_columns", "time_column"):
                if req not in raw:
                    problems.append(
                        Problem(file, f"{key}.{req}", "is required for an MS layer", "add it")
                    )
            if engine not in MS_ENGINES:
                problems.append(
                    Problem(
                        file,
                        f"{key}.engine",
                        f"is {engine!r}; an MS layer uses "
                        "fragpipe, maxquant, quantms or quantmsdiann",
                        "pick one",
                    )
                )
            want = "phospho" if name == "phospho" else "none"
            if raw.get("enrichment") not in (None, want):
                problems.append(
                    Problem(
                        file,
                        f"{key}.enrichment",
                        f"is {raw.get('enrichment')!r}, but the {name} layer must be {want!r}",
                        "a protein layer never comes from enriched runs; put enriched runs in "
                        "the phospho layer",
                    )
                )
            acq = raw.get("acquisition")
            if engine == "quantms" and acq not in (None, "DDA"):
                problems.append(
                    Problem(file, f"{key}.engine", "quantms is for DDA", "use quantmsdiann for DIA")
                )
            if engine == "quantmsdiann" and acq not in (None, "DIA"):
                problems.append(
                    Problem(
                        file, f"{key}.engine", "quantmsdiann is for DIA", "use quantms or fragpipe"
                    )
                )
            if engine == "maxquant" and acq not in (None, "DDA"):
                problems.append(
                    Problem(
                        file,
                        f"{key}.engine",
                        "the MaxQuant route here supports DDA only",
                        "use quantmsdiann for DIA",
                    )
                )
            if engine == "fragpipe" and acq not in (None, "DDA"):
                problems.append(
                    Problem(
                        file,
                        f"{key}.engine",
                        "the FragPipe route here supports DDA only",
                        "use quantmsdiann for DIA",
                    )
                )
            cols = raw.get("condition_columns")
            if isinstance(cols, list) and (not cols or not all(isinstance(c, str) for c in cols)):
                problems.append(
                    Problem(file, f"{key}.condition_columns", "must list SDRF column names", "")
                )
        else:
            if engine != "rnaseq":
                problems.append(
                    Problem(file, f"{key}.engine", f"is {engine!r}; mrna uses rnaseq", "")
                )
            for ms_only in ("acquisition", "label", "enrichment", "condition_columns"):
                if ms_only in raw:
                    problems.append(
                        Problem(file, f"{key}.{ms_only}", "applies to MS layers only", "remove it")
                    )
        unit = raw.get("time_unit")
        if isinstance(unit, str):
            try:
                layer_unit(unit)
            except ValueError as exc:
                problems.append(Problem(file, f"{key}.time_unit", str(exc), "use s, min or h"))
        if isinstance(engine, str) and engine in PINNED_RELEASES:
            if engine not in data.get("pipelines", {}):
                problems.append(
                    Problem(
                        file,
                        f"pipelines.{engine}",
                        f"is required because layers.{name} uses {engine}",
                        f"add {engine} = {PINNED_RELEASES[engine]!r}",
                    )
                )
        if engine == "fragpipe":
            fp = data.get("fragpipe", {})
            wf = "workflow_phospho" if name == "phospho" else "workflow_protein"
            for req in ("executable", "version", wf):
                if req not in fp:
                    problems.append(
                        Problem(
                            file,
                            f"fragpipe.{req}",
                            f"is required because layers.{name} uses fragpipe",
                            "install FragPipe yourself (ChronosForge never downloads it or "
                            "accepts its licence) and give the path",
                        )
                    )
        if engine == "maxquant":
            mq = data.get("maxquant", {})
            for req in ("dir", "version"):
                if req not in mq:
                    problems.append(
                        Problem(
                            file,
                            f"maxquant.{req}",
                            f"is required because layers.{name} uses maxquant",
                            "install MaxQuant yourself (ChronosForge never downloads it or "
                            "accepts its licence) and give its folder",
                        )
                    )
        if name in MS_LAYERS and engine in MS_ENGINES:
            if "protein_fasta" not in data.get("references", {}):
                problems.append(
                    Problem(
                        file,
                        "references.protein_fasta",
                        f"is required to search layers.{name}",
                        "add the protein FASTA",
                    )
                )
        if name == "mrna":
            for req in ("genome_fasta", "annotation_gtf"):
                if req not in data.get("references", {}):
                    problems.append(
                        Problem(file, f"references.{req}", "is required for layers.mrna", "add it")
                    )
    if problems:
        raise StudyError(problems)
    return _build(p, data)


def _build(p: Path, data: dict[str, Any]) -> Study:
    root = p.parent
    layers: dict[str, Layer] = {}
    for name, raw in data.get("layers", {}).items():
        layers[name] = Layer(
            name=name,
            design=_path(root, raw["design"]),
            time_unit=layer_unit(raw["time_unit"]),
            declared_time_unit=raw["time_unit"],
            engine=raw["engine"],
            raw_dir=_path(root, raw["raw_dir"]),
            acquisition=raw.get("acquisition"),
            label=raw.get("label"),
            enrichment=raw.get("enrichment"),
            condition_columns=tuple(raw.get("condition_columns", ())),
            time_column=raw.get("time_column"),
            replicate_column=raw.get("replicate_column", SDRF_REPLICATE),
            tech_replicate_column=raw.get("tech_replicate_column", SDRF_TECH_REPLICATE),
            exclude=dict(raw.get("exclude", {})),
        )
    adopt: dict[str, Adopted] = {}
    for name, raw in data.get("adopt", {}).items():
        adopt[name] = Adopted(
            layer=name,
            file=_path(root, raw["file"]),
            source=raw["source"],
            tool=raw["tool"],
            tool_version=raw["tool_version"],
            design=_path(root, raw["design"]),
            url=raw.get("url"),
            sha256=raw.get("sha256"),
        )
    fp = data.get("fragpipe", {})

    def opt_path(key: str) -> Path | None:
        return _path(root, fp[key]) if key in fp else None

    mqd = data.get("maxquant", {})
    run = data["run"]
    refs = {k: _path(root, v) for k, v in data.get("references", {}).items()}
    acc = {k: tuple(v) for k, v in data.get("accessions", {}).items()}
    return Study(
        path=p,
        id=data["id"],
        title=data["title"],
        status=data["status"],
        organism=data["organism"]["name"],
        taxon=data["organism"]["taxon"],
        accessions=acc,
        references=refs,
        profile=run["profile"],
        profiles=dict(run.get("profiles", {})),
        work=_path(root, run["work"]),
        outdir=_path(root, run["outdir"]),
        conda_cache=_path(root, run["conda_cache"]) if "conda_cache" in run else None,
        nextflow_config=tuple(_path(root, c) for c in run.get("nextflow_config", [])),
        pipelines=dict(data.get("pipelines", {})),
        fragpipe=FragPipe(
            executable=opt_path("executable"),
            version=fp.get("version"),
            workflow_phospho=opt_path("workflow_phospho"),
            workflow_protein=opt_path("workflow_protein"),
            threads=int(fp.get("threads", 0)),
            ram=int(fp.get("ram", 0)),
        ),
        maxquant=MaxQuant(
            dir=_path(root, mqd["dir"]) if "dir" in mqd else None,
            version=mqd.get("version"),
            threads=int(mqd.get("threads", 0)),
        ),
        params={k: dict(v) for k, v in data.get("params", {}).items()},
        layers=layers,
        adopt=adopt,
        rejection_reason=data.get("rejection_reason"),
        curated_by=data.get("curated_by"),
        raw=data,
    )
