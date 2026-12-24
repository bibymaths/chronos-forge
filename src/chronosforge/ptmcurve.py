"""What ptmcurve reads, and its ``--design`` file.

Facts from ptmcurve at 95bf877ef6f2 (docs/checked.md): it reads FragPipe site
tables ``combined_site_<mod>.tsv`` (FragPipe 21-24) and ``<mod>.tsv`` without
``Protein ID`` (FragPipe 18/19; tested on PXD054441's ``STY_79.9663.tsv``) and
its own long table. It does not read FragPipe 25's single
``combined_site.tsv``, FragPipe protein tables, or QPX.

ptmcurve at fbd3979c074f also reads MaxQuant ``Phospho (STY)Sites.txt``
(README "Supported input"), tested by ptmcurve on files of MaxQuant 1.3.0.5
and of an unrecorded version (``src/ingest/maxquant.rs``), not 2.9.0.
"""

from __future__ import annotations

import csv
import io
import re
import shutil
from pathlib import Path

from .design import Design
from .runner import capture
from .timepoints import format_value

DESIGN_COLUMNS = ("sample", "condition", "replicate", "tech_replicate", "time", "time_unit")

YES, PLANNED, NO = "yes", "planned", "no"


def reads(path: Path) -> tuple[str, str]:
    """Whether ptmcurve reads ``path`` today, and why."""
    name = path.name
    if (path.is_dir() and name == "qpx") or name.endswith((".qpx", ".parquet", ".h5mu")):
        return PLANNED, "QPX: ptmcurve does not read QPX yet (planned)"
    if name == "combined_site.tsv":
        return NO, "FragPipe 25 combined_site.tsv: ptmcurve rejects its Modification column"
    if re.fullmatch(r"combined_site_.+\.tsv", name):
        return YES, "FragPipe 21-24 site table"
    if name == "mrna_long.csv":
        return YES, "ptmcurve long table"
    if name == "Phospho (STY)Sites.txt":
        return YES, (
            "MaxQuant site table (ptmcurve tested it on MaxQuant 1.3.0.5 and an unrecorded "
            "version, not 2.9.0)"
        )
    if name == "proteinGroups.txt":
        return NO, "a MaxQuant protein table; ptmcurve reads site tables"
    if name.endswith("combined_protein.tsv") or name == "Proteome_combined_protein.tsv":
        return NO, "a protein table; ptmcurve reads site tables"
    if re.fullmatch(r"[A-Z]+_\d+\.\d+\.tsv", name):
        return YES, "FragPipe 18/19 site table (tested by ptmcurve on PXD054441)"
    return NO, "not a format ptmcurve lists"


def design_text(design: Design, sample_names: dict[str, str] | None = None) -> str:
    """A ptmcurve design file for the runs of one layer.

    ``sample_names`` maps a run to the column name the table uses for it
    (FragPipe renames experiments).
    """
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(DESIGN_COLUMNS)
    for r in design.runs:
        w.writerow(
            [
                (sample_names or {}).get(r.sample, r.sample),
                r.condition,
                r.replicate,
                r.tech_replicate or "",
                format_value(r.time),
                r.time_unit,
            ]
        )
    return buf.getvalue()


def inspect(path: Path) -> str:
    """Run ``ptmcurve inspect <file>`` if ptmcurve is installed; say so if not."""
    if shutil.which("ptmcurve") is None:
        return "ptmcurve is not installed here, so 'ptmcurve inspect' was not run"
    code, text = capture(["ptmcurve", "inspect", str(path)], timeout=600)
    return f"ptmcurve inspect exit {code}:\n{text}"
