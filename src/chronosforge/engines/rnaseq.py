"""nf-core/rnaseq 3.28.0, run with a conda/mamba profile where no container engine exists."""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any

from ..design import Design
from ..errors import NotReadyError
from ..runner import Command
from ..study import Study
from .base import Plan, WriteFile
from .nextflow import container_blocker, merged_params, nextflow_run

#: Columns of the sample sheet ChronosForge writes: required ``sample``,
#: ``fastq_1``, ``strandedness``, plus ``fastq_2`` (assets/schema_input.json).
SAMPLESHEET_COLUMNS = ("sample", "fastq_1", "fastq_2", "strandedness")


def samplesheet(design: Design, fastqs: dict[str, tuple[str, str]], root: Path) -> str:
    """The nf-core/rnaseq sample sheet, with only the columns its schema knows."""
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(SAMPLESHEET_COLUMNS)
    for r in design.runs:
        if r.fastq_1:
            f1 = r.fastq_1
            f2 = r.fastq_2 or ""
        else:
            assert r.run_accession
            f1, f2 = fastqs[r.run_accession]
        f1 = str((root / f1).resolve()) if not Path(f1).is_absolute() else f1
        if f2:
            f2 = str((root / f2).resolve()) if not Path(f2).is_absolute() else f2
        w.writerow([r.sample, f1, f2, r.strandedness])
    return buf.getvalue()


def fetched_fastqs(fetch_dir: Path) -> dict[str, tuple[str, str]]:
    """run_accession -> (fastq_1, fastq_2) from fetchngs' own sample sheet."""
    sheet = fetch_dir / "ngs" / "samplesheet" / "samplesheet.csv"
    if not sheet.is_file():
        return {}
    out: dict[str, tuple[str, str]] = {}
    with sheet.open(newline="") as fh:
        for row in csv.DictReader(fh):
            acc = row.get("run_accession", "")
            if acc:
                out[acc] = (row.get("fastq_1", ""), row.get("fastq_2", ""))
    return out


def plan(
    study: Study,
    design: Design,
    outdir: Path,
    resume: bool,
    engines_found: list[str],
    fetch_dir: Path,
) -> Plan:
    layer = study.layers["mrna"]
    launch = outdir / "mrna" / "rnaseq"
    results = launch / "results"
    work = study.work / "mrna" / "rnaseq"
    needs_fetch = [r.run_accession for r in design.runs if not r.fastq_1 and r.run_accession]
    fastqs = fetched_fastqs(fetch_dir)
    missing = [a for a in needs_fetch if a and a not in fastqs]
    if missing:
        raise NotReadyError(
            f"mrna: {len(missing)} run(s) have no FASTQ yet ({', '.join(missing[:5])}"
            f"{' ...' if len(missing) > 5 else ''}); run raw.fetch() first"
        )
    sheet_path = launch / "samplesheet.csv"
    text = samplesheet(design, fastqs, layer.design.parent)
    params: dict[str, Any] = {
        "input": str(sheet_path),
        "fasta": str(study.references["genome_fasta"]),
        "gtf": str(study.references["annotation_gtf"]),
        "outdir": str(results),
    }
    final = merged_params(study, "rnaseq", params)
    why = f"mrna: nf-core/rnaseq {study.pipelines['rnaseq']}"

    def build(res: bool) -> list[Command]:
        return [nextflow_run(study, "rnaseq", params, launch, work, res, why)]

    blocker = container_blocker(study, "rnaseq", engines_found)
    fq: list[Path] = []
    for cols in list(csv.reader(io.StringIO(text)))[1:]:
        fq += [Path(c) for c in cols[1:3] if c]
    return Plan(
        step="mrna",
        engine="rnaseq",
        outdir=results,
        commands=build(resume),
        writes=[WriteFile(sheet_path, text, "nf-core/rnaseq sample sheet")],
        inputs=[
            layer.design,
            study.references["genome_fasta"],
            study.references["annotation_gtf"],
            *fq,
        ],
        params=final,
        versions={"rnaseq": study.pipelines["rnaseq"]},
        blockers=[blocker] if blocker else [],
        resume=lambda: build(True),
    )
