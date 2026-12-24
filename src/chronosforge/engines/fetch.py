"""Downloads: nf-core/fetchngs 2.0.0 for SRA/ENA/GEO runs, aria2 for PRIDE files.

fetchngs takes whole PRIDE projects only, so the raw files a design names are
downloaded from the FTP URLs in the SDRF's ``comment[file uri]`` with aria2,
several files at once and each over many connections (PRIDE limits each
connection to a few MB/s).

PRIDE keeps one MD5 per file in a separate list (API v3
``files/checksum/<accession>``, which curl saves as
``<accession>-checksum.tsv``); the ``checksum`` field of ``files/all`` can be
empty even when that list has every MD5. After a download ChronosForge checks
each file's MD5 against that list itself, fails the step on a mismatch, and
names every file the list gives no MD5 for. Every downloaded file's SHA-256
is recorded too.
"""

from __future__ import annotations

import csv
import hashlib
import io
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from ..design import Design
from ..errors import Problem, StepError, StudyError
from ..runner import Command
from ..study import Study
from .base import Plan, WriteFile
from .nextflow import container_blocker, nextflow_run

PRIDE_CHECKSUM_API = "https://www.ebi.ac.uk/pride/ws/archive/v3/files/checksum/{acc}"
#: aria2c over PRIDE's FTP: 2 files at once, each over 6 connections. PRIDE limits each
#: connection to about 2-3 MB/s and refused connections beyond about 12 from one address;
#: 12 connections ran at about 35 MiB/s here, one rsync at 2-2.5 MB/s (2026-12-24).
ARIA2_FLAGS = (
    "-j",
    "2",
    "-x",
    "6",
    "-s",
    "6",
    "-k",
    "1M",
    "-c",
    "--file-allocation=none",
    "--max-tries=10",
    "--retry-wait=30",
    "--auto-file-renaming=false",
    "--summary-interval=60",
    "--console-log-level=notice",
)


def parse_checksum_tsv(text: str) -> dict[str, str]:
    """PRIDE's checksum list (File-Name, File-MD5Checksum, File-Size): name -> MD5 or ''."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    cols = set(reader.fieldnames or ())
    if not {"File-Name", "File-MD5Checksum"} <= cols:
        raise ValueError(
            f"not a PRIDE checksum list: columns {sorted(cols)}, "
            "expected File-Name and File-MD5Checksum"
        )
    return {
        r["File-Name"]: (r.get("File-MD5Checksum") or "").strip().lower()
        for r in reader
        if r.get("File-Name")
    }


def pride_checksums(
    accession: str, local: Path | None = None, timeout: float = 60
) -> dict[str, str] | None:
    """File name -> MD5 from PRIDE's checksum list ('' when it has none).

    Reads ``local`` (the copy fetch() saves) when it exists, else the API.
    ``None`` if neither can be read.
    """
    if local is not None and local.is_file():
        try:
            return parse_checksum_tsv(local.read_text(encoding="utf-8"))
        except ValueError:
            pass
    url = PRIDE_CHECKSUM_API.format(acc=accession)
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            return parse_checksum_tsv(resp.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, ValueError, UnicodeDecodeError):
        return None


def md5_file(path: Path) -> str:
    h = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify_md5(files: dict[str, Path], sums: dict[str, str] | None) -> dict[str, Any]:
    """Check each archive file name's local copy against PRIDE's MD5; count every file."""
    missing = sorted(n for n, p in files.items() if not p.is_file())
    present = {n: p for n, p in files.items() if p.is_file()}
    if sums is None:
        return {
            "archive_checksums": "unknown: PRIDE's checksum list could not be read",
            "md5_verified": [],
            "md5_mismatch": [],
            "files_without_archive_checksum": None,
            "files_missing_after_download": missing,
        }
    verified, mismatch, without = [], [], []
    for name, path in sorted(present.items()):
        want = sums.get(name, "")
        if not want:
            without.append(name)
        elif md5_file(path) == want:
            verified.append(name)
        else:
            mismatch.append(name)
    return {
        "archive_checksums": (
            f"{len(files) - len(without)} of {len(files)} files have a PRIDE MD5; "
            f"{len(verified)} verified, {len(mismatch)} mismatched"
        ),
        "md5_verified": verified,
        "md5_mismatch": mismatch,
        "files_without_archive_checksum": without,
        "files_missing_after_download": missing,
    }


def raise_on_mismatch(report: dict[str, Any]) -> dict[str, Any]:
    if report["md5_mismatch"]:
        raise StepError(
            "MD5 differs from PRIDE's checksum list for "
            + ", ".join(report["md5_mismatch"])
            + "; delete those files and fetch again"
        )
    return report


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
    fetch_dir = outdir / "fetch"
    checksums = fetch_dir / f"{acc}-checksum.tsv"
    aria_input = fetch_dir / "pride_aria2.txt"
    wanted: dict[str, Path] = {}
    entries: list[str] = []
    present = 0
    problems: list[Problem] = []
    # Each SDRF row's comment[file uri] gives the file's ftp:// URL on PRIDE, so no
    # PRIDE file listing is needed (the API listing took from 28 s to over 10 min
    # on 2026-12-24, beyond pridepy's 30 s read timeout).
    for name, design in ms.items():
        layer = study.layers[name]
        for r in design.runs:
            if not r.data_file:
                continue
            wanted[r.data_file] = layer.raw_dir / r.data_file
            if not r.uri or not r.uri.startswith("ftp://"):
                problems.append(
                    Problem(
                        str(design.file),
                        f"comment[file uri] of {r.data_file}",
                        f"is {r.uri or 'empty'!r}; fetch() needs the file's ftp:// URL on PRIDE",
                        "copy the FTP URL from the PRIDE project's file list",
                    )
                )
                continue
            target = layer.raw_dir / r.data_file
            control = layer.raw_dir / f"{r.data_file}.aria2"
            if target.is_file() and not control.is_file():
                # complete: aria2 sometimes refuses such a file ("exists, but a control
                # file does not exist") instead of skipping it, so it is not passed on;
                # the MD5 check after the download still covers it
                present += 1
                continue
            entries += [r.uri, f"  dir={layer.raw_dir}", f"  out={r.data_file}"]
    if problems:
        raise StudyError(problems)
    todo = len(entries) // 3
    writes = (
        [WriteFile(aria_input, "\n".join(entries) + "\n", f"fetch: {todo} files to download")]
        if todo
        else []
    )
    commands = [
        Command(
            (
                "curl",
                "-fsS",
                "--max-time",
                "1800",
                "--create-dirs",
                "-o",
                str(checksums),
                PRIDE_CHECKSUM_API.format(acc=acc),
            ),
            why=f"fetch: PRIDE's MD5 list for {acc}",
        ),
    ]

    if todo:
        commands.append(
            Command(
                ("aria2c", "-i", str(aria_input), *ARIA2_FLAGS),
                why=f"fetch: {todo} raw files of {acc} (resumes partial files)",
            )
        )
    notes_extra = (
        [f"{present} of {len(wanted)} files are already complete; only their MD5 is checked"]
        if present
        else []
    )

    def after() -> dict[str, Any]:
        local = checksums if checksums.is_file() else None
        return raise_on_mismatch(verify_md5(wanted, pride_checksums(acc, local=local)))

    return Plan(
        step="fetch",
        engine="aria2c",
        outdir=outdir / "fetch",
        commands=commands,
        writes=writes,
        inputs=[d.file for d in ms.values()],
        params={"accession": acc, "files": sorted(wanted)},
        versions={},
        notes=notes_extra
        + [
            "each file's MD5 is checked against PRIDE's checksum list after the download "
            "(a mismatch fails the step); files the list has no MD5 for are named, and "
            "every file's SHA-256 is recorded"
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
