"""``Raw.adopt(layer, file)``: use a table somebody else produced, with its record.

The table is not changed or copied. ChronosForge records where it came from,
its SHA-256 and the tool and version that made it, checks that its design
names samples the table has, and says whether ptmcurve reads it today.
A protein table is never adopted as the phospho layer, nor a site table as
the protein layer.
"""

from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from .errors import Problem, StudyError
from .ptmcurve import reads
from .study import Adopted

DESIGN_REQUIRED = ("sample", "condition", "replicate", "time", "time_unit")
_VALUE_SUFFIXES = (" Intensity", " MaxLFQ Intensity", " Spectral Count")


@dataclass
class AdoptReport:
    layer: str
    file: Path
    read_by_ptmcurve: str
    why: str
    design_samples: int
    table_samples: int
    table_samples_not_in_design: list[str] = field(default_factory=list)
    design_kept: int = 0
    design_excluded: dict[str, int] = field(default_factory=dict)


def read_ptmcurve_design(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
        header = rows[0].keys() if rows else []
    missing = [c for c in DESIGN_REQUIRED if c not in header]
    problems = [Problem(str(path), c, "column is missing", "add it") for c in missing]
    for n, row in enumerate(rows, start=2):
        for c in DESIGN_REQUIRED:
            if c in header and not (row.get(c) or "").strip():
                problems.append(Problem(str(path), f"row {n}, {c}", "is empty", "fill it"))
    if not rows:
        problems.append(Problem(str(path), "", "has no rows", "add one row per sample"))
    if problems:
        raise StudyError(problems)
    return rows


def table_samples(path: Path) -> list[str]:
    """Sample names in a FragPipe table header (columns '<sample> Intensity')."""
    with path.open(newline="", encoding="utf-8") as fh:
        header = next(csv.reader(fh, delimiter="\t"), [])
    out = []
    for col in header:
        if col.endswith(" Intensity") and not col.endswith(" MaxLFQ Intensity"):
            out.append(col[: -len(" Intensity")])
    return out


def check(a: Adopted, file: Path) -> AdoptReport:
    problems: list[Problem] = []
    if not file.is_file():
        raise StudyError([Problem(str(file), f"adopt.{a.layer}.file", "not found", "fetch it")])
    verdict, why = reads(file)
    is_protein_table = file.name.endswith("combined_protein.tsv")
    if a.layer == "phospho" and is_protein_table:
        problems.append(
            Problem(str(file), "layer", "is a protein table", "adopt a site table as phospho")
        )
    if a.layer == "protein" and not is_protein_table:
        problems.append(
            Problem(
                str(file),
                "layer",
                "is not a FragPipe protein table (combined_protein.tsv)",
                "a protein layer never comes from a site table of enriched runs",
            )
        )
    rows = read_ptmcurve_design(a.design)
    design = [r["sample"] for r in rows]
    in_table = table_samples(file)
    if not in_table:
        problems.append(
            Problem(str(file), "header", "has no '<sample> Intensity' columns", "check the file")
        )
    absent = [s for s in design if s not in in_table]
    if in_table and absent:
        problems.append(
            Problem(
                str(a.design),
                "sample",
                f"{len(absent)} sample(s) are not columns of {file.name}: "
                + ", ".join(absent[:5])
                + (" ..." if len(absent) > 5 else ""),
                "use the table's own column names (FragPipe may replace '-' by '_')",
            )
        )
    if problems:
        raise StudyError(problems)
    return AdoptReport(
        layer=a.layer,
        file=file,
        read_by_ptmcurve=verdict,
        why=why,
        design_samples=len(design),
        table_samples=len(in_table),
        table_samples_not_in_design=[s for s in in_table if s not in set(design)],
        design_kept=sum(1 for r in rows if not (r.get("exclude") or "").strip()),
        design_excluded=dict(
            sorted(
                Counter(
                    (r.get("exclude") or "").strip()
                    for r in rows
                    if (r.get("exclude") or "").strip()
                ).items()
            )
        ),
    )
