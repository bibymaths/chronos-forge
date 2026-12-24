"""Read the design of each layer: an SDRF for MS, a sample sheet for mRNA.

The result is one :class:`Run` per measurement with its condition, replicate
and time. Nothing is assumed: a missing column or value is a problem naming
the file, row and column. Runs left out on purpose (``layers.<layer>.exclude``)
are counted with their reason.
"""

from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from .errors import Problem, StudyError
from .schema import (
    ENRICHMENT_VALUES,
    SDRF_ACQUISITION,
    SDRF_DATA_FILE,
    SDRF_ENRICHMENT,
    SDRF_LABEL,
    SDRF_SOURCE,
)
from .study import Layer, Study
from .timepoints import parse_time

#: Suffixes stripped from a data file name to give the sample name.
RAW_SUFFIXES = (".d.zip", ".d.tar.gz", ".d.tar", ".d", ".raw", ".mzml", ".wiff", ".dia")

RNASEQ_COLUMNS = ("sample", "fastq_1", "fastq_2", "strandedness")


@dataclass(frozen=True)
class Run:
    """One measured run (MS) or one sequenced sample (mRNA)."""

    sample: str
    condition: str
    replicate: str
    time: float
    time_unit: str
    time_label: str
    tech_replicate: str | None = None
    data_file: str | None = None
    uri: str | None = None
    enrichment: str | None = None
    fastq_1: str | None = None
    fastq_2: str | None = None
    strandedness: str | None = None
    run_accession: str | None = None


@dataclass
class Design:
    """The runs of one layer, and everything that was left out or noted."""

    layer: str
    file: Path
    runs: list[Run]
    excluded: dict[str, str] = field(default_factory=dict)  # sample -> reason
    notes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def samples(self) -> list[str]:
        return [r.sample for r in self.runs]


def sample_name(data_file: str) -> str:
    """``x_1_10651.d.zip`` -> ``x_1_10651``."""
    name = Path(data_file).name
    lower = name.lower()
    for suffix in RAW_SUFFIXES:
        if lower.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def _read_table(path: Path, delimiter: str) -> tuple[list[str], list[list[str]]]:
    with path.open(newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh, delimiter=delimiter))
    if not rows:
        raise StudyError([Problem(str(path), "", "is empty", "add a header and rows")])
    header = [h.strip() for h in rows[0]]
    body = [r + [""] * (len(header) - len(r)) for r in rows[1:] if any(c.strip() for c in r)]
    return header, body


def _sniff(path: Path) -> str:
    first = path.read_text(encoding="utf-8-sig").splitlines()[:1]
    return "\t" if first and "\t" in first[0] else ","


def _first_column(header: list[str], name: str) -> int | None:
    lower = [h.lower() for h in header]
    return lower.index(name.lower()) if name.lower() in lower else None


def read_sdrf(study: Study, layer: Layer) -> Design:
    """Read an SDRF (tab-separated) for an MS layer."""
    path = layer.design
    file = str(path)
    if not path.is_file():
        raise StudyError(
            [Problem(file, f"layers.{layer.name}.design", "file not found", "check the path")]
        )
    header, body = _read_table(path, "\t")
    problems: list[Problem] = []

    def need(col: str, why: str) -> int | None:
        i = _first_column(header, col)
        if i is None:
            problems.append(Problem(file, col, f"column is missing ({why})", "add the column"))
        return i

    i_file = need(SDRF_DATA_FILE, "names each raw file")
    i_source = need(SDRF_SOURCE, "required by the SDRF specification")
    i_rep = need(layer.replicate_column, "biological replicate of each run")
    i_time = need(layer.time_column or "", "time of each run") if layer.time_column else None
    i_enr = need(SDRF_ENRICHMENT, "enrichment of each run")
    i_cond = [need(c, "part of the condition") for c in layer.condition_columns]
    i_tech = _first_column(header, layer.tech_replicate_column)
    i_uri = _first_column(header, "comment[file uri]")
    i_acq = _first_column(header, SDRF_ACQUISITION)
    i_label = _first_column(header, SDRF_LABEL)
    if problems:
        raise StudyError(problems)
    assert i_file is not None and i_source is not None and i_rep is not None
    assert i_time is not None and i_enr is not None

    runs: list[Run] = []
    excluded: dict[str, str] = {}
    notes: list[str] = []
    converted: Counter[str] = Counter()
    seen: dict[str, int] = {}
    for n, row in enumerate(body, start=2):
        where = f"row {n}"
        data_file = row[i_file].strip()
        if not data_file:
            problems.append(Problem(file, f"{where}, {SDRF_DATA_FILE}", "is empty", "fill it"))
            continue
        sample = sample_name(data_file)
        if sample in seen:
            problems.append(
                Problem(
                    file,
                    f"{where}, {SDRF_DATA_FILE}",
                    f"sample {sample!r} also on row {seen[sample]}",
                    "each raw file appears once",
                )
            )
            continue
        seen[sample] = n
        if sample in layer.exclude:
            excluded[sample] = layer.exclude[sample]
            continue
        enr_text = row[i_enr].strip().lower()
        enrichment = ENRICHMENT_VALUES.get(enr_text)
        if enrichment is None:
            known = ", ".join(repr(k) for k in ENRICHMENT_VALUES)
            problems.append(
                Problem(
                    file,
                    f"{where}, {SDRF_ENRICHMENT}",
                    f"{row[i_enr]!r} is not a known enrichment",
                    f"use one of {known}",
                )
            )
            continue
        if enrichment != layer.enrichment:
            problems.append(
                Problem(
                    file,
                    f"{where}, {SDRF_ENRICHMENT}",
                    f"run is {enrichment!r} but layers.{layer.name}.enrichment is "
                    f"{layer.enrichment!r}",
                    "enriched and unenriched runs belong to different layers",
                )
            )
            continue
        parts = []
        for col, i in zip(layer.condition_columns, i_cond, strict=True):
            assert i is not None
            value = row[i].strip()
            if not value:
                problems.append(Problem(file, f"{where}, {col}", "is empty", "fill it"))
            parts.append(value)
        replicate = row[i_rep].strip()
        if not replicate:
            problems.append(Problem(file, f"{where}, {layer.replicate_column}", "is empty", ""))
        time_text = row[i_time].strip()
        try:
            t = parse_time(time_text, layer.declared_time_unit)
        except ValueError as exc:
            problems.append(Problem(file, f"{where}, {layer.time_column}", str(exc), ""))
            continue
        if t.converted_from:
            converted[f"{t.converted_from} -> {t.unit}"] += 1
        if i_acq is not None and layer.acquisition:
            acq = row[i_acq].lower()
            want = "data-dependent" if layer.acquisition == "DDA" else "data-independent"
            if want not in acq:
                problems.append(
                    Problem(
                        file,
                        f"{where}, {SDRF_ACQUISITION}",
                        f"{row[i_acq]!r} does not match layers.{layer.name}.acquisition = "
                        f"{layer.acquisition!r}",
                        "make them agree",
                    )
                )
        if i_label is not None and layer.label and layer.label.lower() not in row[i_label].lower():
            problems.append(
                Problem(
                    file,
                    f"{where}, {SDRF_LABEL}",
                    f"{row[i_label]!r} does not match layers.{layer.name}.label = {layer.label!r}",
                    "make them agree",
                )
            )
        tech = row[i_tech].strip() if i_tech is not None else None
        if any(not p for p in parts) or not replicate:
            continue
        runs.append(
            Run(
                sample=sample,
                condition="+".join(parts),
                replicate=replicate,
                time=t.value,
                time_unit=t.unit,
                time_label=time_text,
                tech_replicate=tech or None,
                data_file=data_file,
                uri=row[i_uri].strip() if i_uri is not None and row[i_uri].strip() else None,
                enrichment=enrichment,
            )
        )
    unknown_excludes = set(layer.exclude) - set(seen)
    for s in sorted(unknown_excludes):
        problems.append(
            Problem(
                str(study.path),
                f"layers.{layer.name}.exclude.{s}",
                "names a sample that is not in the design",
                "remove it or fix the name",
            )
        )
    if problems:
        raise StudyError(problems)
    for conv, count in sorted(converted.items()):
        notes.append(f"{count} time value(s) converted {conv}")
    design = Design(layer.name, path, runs, excluded, notes)
    _check_runs(design, file)
    return design


def read_samplesheet(study: Study, layer: Layer) -> Design:
    """Read the mRNA sample sheet (CSV or TSV).

    Columns: ``sample, condition, replicate, time, strandedness`` and either
    ``fastq_1`` (and ``fastq_2`` for paired reads) or ``run_accession``.
    """
    path = layer.design
    file = str(path)
    if not path.is_file():
        raise StudyError(
            [Problem(file, f"layers.{layer.name}.design", "file not found", "check the path")]
        )
    header, body = _read_table(path, _sniff(path))
    cols = {h.lower(): i for i, h in enumerate(header)}
    problems: list[Problem] = []
    for c in ("sample", "condition", "replicate", "time", "strandedness"):
        if c not in cols:
            problems.append(Problem(file, c, "column is missing", f"add a {c} column"))
    if "fastq_1" not in cols and "run_accession" not in cols:
        problems.append(
            Problem(file, "fastq_1", "neither fastq_1 nor run_accession is given", "add one")
        )
    if problems:
        raise StudyError(problems)

    def get(row: list[str], c: str) -> str:
        return row[cols[c]].strip() if c in cols else ""

    runs: list[Run] = []
    excluded: dict[str, str] = {}
    converted: Counter[str] = Counter()
    seen: dict[str, int] = {}
    for n, row in enumerate(body, start=2):
        where = f"row {n}"
        sample = get(row, "sample")
        if not sample:
            problems.append(Problem(file, f"{where}, sample", "is empty", "fill it"))
            continue
        if sample in seen:
            problems.append(
                Problem(
                    file,
                    f"{where}, sample",
                    f"{sample!r} also on row {seen[sample]}",
                    "nf-core/rnaseq would merge rows with the same sample (as lanes); give each "
                    "sample one row, or merge lanes yourself",
                )
            )
            continue
        seen[sample] = n
        if sample in layer.exclude:
            excluded[sample] = layer.exclude[sample]
            continue
        missing = [c for c in ("condition", "replicate", "time", "strandedness") if not get(row, c)]
        if not get(row, "fastq_1") and not get(row, "run_accession"):
            missing.append("fastq_1 or run_accession")
        for c in missing:
            problems.append(Problem(file, f"{where}, {c}", "is empty", "fill it"))
        if missing:
            continue
        try:
            t = parse_time(get(row, "time"), layer.declared_time_unit)
        except ValueError as exc:
            problems.append(Problem(file, f"{where}, time", str(exc), ""))
            continue
        if t.converted_from:
            converted[f"{t.converted_from} -> {t.unit}"] += 1
        runs.append(
            Run(
                sample=sample,
                condition=get(row, "condition"),
                replicate=get(row, "replicate"),
                time=t.value,
                time_unit=t.unit,
                time_label=get(row, "time"),
                fastq_1=get(row, "fastq_1") or None,
                fastq_2=get(row, "fastq_2") or None,
                strandedness=get(row, "strandedness"),
                run_accession=get(row, "run_accession") or None,
            )
        )
    for s in sorted(set(layer.exclude) - set(seen)):
        problems.append(
            Problem(
                str(study.path),
                f"layers.{layer.name}.exclude.{s}",
                "names a sample that is not in the sample sheet",
                "remove it or fix the name",
            )
        )
    if problems:
        raise StudyError(problems)
    notes = [f"{c} time value(s) converted {k}" for k, c in sorted(converted.items())]
    design = Design(layer.name, path, runs, excluded, notes)
    _check_runs(design, file)
    return design


def _check_runs(design: Design, file: str) -> None:
    """Duplicates are errors; fewer than two biological replicates is a warning."""
    problems: list[Problem] = []
    keys: dict[tuple[str, str, float, str | None], str] = {}
    for r in design.runs:
        key = (r.condition, r.replicate, r.time, r.tech_replicate)
        if key in keys:
            problems.append(
                Problem(
                    file,
                    r.sample,
                    f"has the same condition, replicate, time and technical replicate as "
                    f"{keys[key]}",
                    "give technical replicates a technical-replicate value, or fix the design",
                )
            )
        keys[key] = r.sample
    if problems:
        raise StudyError(problems)
    reps: dict[tuple[str, float], set[str]] = {}
    for r in design.runs:
        reps.setdefault((r.condition, r.time), set()).add(r.replicate)
    for (cond, t), rs in sorted(reps.items()):
        if len(rs) < 2:
            design.warnings.append(
                f"{design.layer}: condition {cond!r} at time {t:g} has {len(rs)} biological "
                "replicate (fewer than 2)"
            )


def read_design(study: Study, layer_name: str) -> Design:
    """The design of one layer."""
    layer = study.layers[layer_name]
    return read_samplesheet(study, layer) if layer_name == "mrna" else read_sdrf(study, layer)
