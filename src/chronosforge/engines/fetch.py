"""Downloads: nf-core/fetchngs 2.0.0 for SRA/ENA/GEO runs, pridepy for PRIDE files.

fetchngs takes whole PRIDE projects only, so the raw files a design names are
downloaded with pridepy's ``download-files-by-list``. pridepy checks an MD5
only where PRIDE provides one; ChronosForge reads PRIDE's file list itself and
says how many files have no checksum. Every downloaded file's SHA-256 is
recorded.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from ..design import Design
from ..errors import Problem, StudyError
from ..runner import Command
from ..study import Study
from .base import Plan, WriteFile
from .nextflow import container_blocker, nextflow_run

PRIDE_FILES_API = "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{acc}/files/all"


def pride_checksums(accession: str, timeout: float = 60) -> dict[str, str] | None:
    """File name -> checksum ('' when PRIDE has none). ``None`` if PRIDE cannot be reached."""
    url = PRIDE_FILES_API.format(acc=accession)
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            data = json.load(resp)
    except (urllib.error.URLError, TimeoutError, ValueError):
        return None
    return {f.get("fileName", ""): (f.get("checksum") or "") for f in data}


def pride_plan(study: Study, designs: dict[str, Design], outdir: Path) -> Plan | None:
    """Download the raw files of the MS layers' designs from PRIDE."""
    ms = {k: d for k, d in designs.items() if k in ("phospho", "protein")}
    if not ms:
        return None
    pride = study.accessions.get("pride", ())
    if len(pride) != 1:
        raise StudyError(
            [
                Problem(
                    str(study.path),
                    "accessions.pride",
                    f"names {len(pride)} accessions; fetch() downloads from exactly one",
                    "list the one PRIDE project the designs' files come from",
                )
            ]
        )
    acc = pride[0]
    commands: list[Command] = []
    writes: list[WriteFile] = []
    wanted: dict[str, Path] = {}
    for name, design in ms.items():
        layer = study.layers[name]
        files = [r.data_file for r in design.runs if r.data_file]
        listing = outdir / "fetch" / f"{name}_files.txt"
        writes.append(WriteFile(listing, "\n".join(files) + "\n", f"{name}: files to download"))
        for f in files:
            wanted[f] = layer.raw_dir / f
        commands.append(
            Command(
                (
                    "pridepy",
                    "download-files-by-list",
                    "-a",
                    acc,
                    "-F",
                    str(listing),
                    "-o",
                    str(layer.raw_dir),
                    "-p",
                    "ftp",
                    "--skip-if-downloaded-already",
                    "--checksum-check",
                ),
                why=f"fetch {name}: {len(files)} raw files of {acc} with pridepy",
            )
        )

    def after() -> dict[str, Any]:
        sums = pride_checksums(acc)
        missing = [f for f, p in wanted.items() if not p.exists()]
        if sums is None:
            provided = "unknown: PRIDE's file list could not be read"
            none = None
        else:
            none = sorted(f for f in wanted if not sums.get(f))
            provided = f"{len(wanted) - len(none)} of {len(wanted)} files have a PRIDE checksum"
        return {
            "archive_checksums": provided,
            "files_without_archive_checksum": none,
            "files_missing_after_download": missing,
        }

    return Plan(
        step="fetch",
        engine="pridepy",
        outdir=outdir / "fetch",
        commands=commands,
        writes=writes,
        inputs=[d.file for d in ms.values()],
        params={"accession": acc, "files": sorted(wanted)},
        versions={},
        notes=[
            "pridepy verifies an MD5 only where PRIDE gives one; files without one are "
            "counted after the download and their SHA-256 is recorded"
        ],
        after=after,
    )


def fetchngs_plan(
    study: Study, design: Design, outdir: Path, resume: bool, engines_found: list[str]
) -> Plan | None:
    """Download the mRNA runs named by ``run_accession`` with nf-core/fetchngs."""
    ids = sorted({r.run_accession for r in design.runs if r.run_accession and not r.fastq_1})
    if not ids:
        return None
    if "fetchngs" not in study.pipelines:
        raise StudyError(
            [
                Problem(
                    str(study.path),
                    "pipelines.fetchngs",
                    "is required to download the mRNA runs",
                    "add fetchngs = '2.0.0'",
                )
            ]
        )
    launch = outdir / "fetch" / "fetchngs"
    ids_file = launch / "ids.csv"
    results = launch / "results"
    params: dict[str, Any] = {
        "input": str(ids_file),
        "outdir": str(results),
        "nf_core_pipeline": "rnaseq",
    }
    work = study.work / "fetch" / "fetchngs"
    why = f"fetch mrna: {len(ids)} runs with nf-core/fetchngs {study.pipelines['fetchngs']}"

    def build(res: bool) -> list[Command]:
        return [nextflow_run(study, "fetchngs", params, launch, work, res, why)]

    def after() -> dict[str, Any]:
        md5 = sorted((results / "ngs" / "fastq" / "md5").glob("*.md5"))
        return {
            "archive_checksums": f"{len(md5)} ENA md5 file(s) written and checked by fetchngs",
        }

    blocker = container_blocker(study, "fetchngs", engines_found)
    return Plan(
        step="fetch",
        engine="fetchngs",
        outdir=results,
        commands=build(resume),
        writes=[WriteFile(ids_file, "\n".join(ids) + "\n", "run accessions for fetchngs")],
        inputs=[design.file],
        params={**params, **study.params.get("fetchngs", {})},
        versions={"fetchngs": study.pipelines["fetchngs"]},
        blockers=[blocker] if blocker else [],
        after=after,
        resume=lambda: build(True),
    )
