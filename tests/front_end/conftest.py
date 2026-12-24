"""Shared helpers for the front-end tests.

Every file these helpers write is INVENTED: invented accessions (PXD000000,
SRR0000001 ...), invented sample names and invented numbers. They test the
code's behaviour, never a dataset.
"""

from __future__ import annotations

import textwrap
from pathlib import Path
from typing import Any

import pytest

INVENTED = "INVENTED test data; describes no real experiment"

SDRF_HEADER = [
    "source name",
    "characteristics[organism]",
    "characteristics[cell line]",
    "characteristics[compound]",
    "characteristics[enrichment process]",
    "characteristics[biological replicate]",
    "factor value[time]",
    "assay name",
    "comment[proteomics data acquisition method]",
    "comment[label]",
    "comment[technical replicate]",
    "comment[data file]",
    "comment[file uri]",
]


def sdrf_rows(enrichment: str, prefix: str, times: list[str], reps: int = 2) -> list[list[str]]:
    rows = []
    for t in times:
        for r in range(1, reps + 1):
            for tech in (1, 2):
                stem = f"{prefix}_t{t.replace(' ', '')}_r{r}_tech{tech}"
                rows.append(
                    [
                        f"{prefix}_{t}_{r}",
                        "homo sapiens",
                        "INVENTEDCELL1",
                        "INVENTEDLIGAND",
                        enrichment,
                        str(r),
                        t,
                        stem,
                        "NT=Data-dependent acquisition;AC=PRIDE:0000627",
                        "NT=label free sample;AC=MS:1002038",
                        str(tech),
                        f"{stem}.d.zip",
                        f"ftp://ftp.pride.ebi.ac.uk/pride/data/archive/INVENTED/PXD000000/{stem}.d.zip",
                    ]
                )
    return rows


def write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8"
    )
    return path


BASE_TOML = """\
# {invented}
schema_version = 1
id = "invented_study"
title = "INVENTED study for tests"
status = "pending"

[organism]
name = "Homo sapiens"
taxon = 9606

[accessions]
pride = ["PXD000000"]
sra = []

[references]
protein_fasta = "refs/invented.fasta"
genome_fasta = "refs/invented_genome.fa"
annotation_gtf = "refs/invented.gtf"

[run]
profile = "mamba"
work = "work"
outdir = "out"

[pipelines]
fetchngs = "2.0.0"
quantms = "1.10.0"
quantmsdiann = "v2.3.0"
rnaseq = "3.28.0"

[fragpipe]
executable = "fragpipe/bin/fragpipe"
version = "25.0"
workflow_phospho = "fragpipe/workflows/LFQ-phospho.workflow"
workflow_protein = "fragpipe/workflows/LFQ-MBR.workflow"

[layers.phospho]
design = "design/phospho.sdrf.tsv"
time_unit = "min"
engine = "fragpipe"
raw_dir = "raw/phospho"
acquisition = "DDA"
label = "label free"
enrichment = "phospho"
condition_columns = ["characteristics[cell line]", "characteristics[compound]"]
time_column = "factor value[time]"

[layers.protein]
design = "design/protein.sdrf.tsv"
time_unit = "min"
engine = "fragpipe"
raw_dir = "raw/protein"
acquisition = "DDA"
label = "label free"
enrichment = "none"
condition_columns = ["characteristics[cell line]", "characteristics[compound]"]
time_column = "factor value[time]"

[layers.mrna]
design = "design/mrna.csv"
time_unit = "h"
engine = "rnaseq"
raw_dir = "raw/fastq"

[adopt.phospho]
file = "adopted/STY_79.9663.tsv"
source = "INVENTED source"
url = "ftp://ftp.pride.ebi.ac.uk/pride/data/archive/INVENTED/PXD000000/STY_79.9663.tsv"
tool = "FragPipe"
tool_version = "19.1 (INVENTED)"
design = "design/adopted_design.csv"
"""

MRNA_CSV = """\
sample,condition,replicate,time,strandedness,fastq_1,fastq_2
INV_0h_1,INVENTEDLIGAND,1,0,auto,fq/INV_0h_1_R1.fastq.gz,fq/INV_0h_1_R2.fastq.gz
INV_0h_2,INVENTEDLIGAND,2,0,auto,fq/INV_0h_2_R1.fastq.gz,fq/INV_0h_2_R2.fastq.gz
INV_6h_1,INVENTEDLIGAND,1,6,auto,fq/INV_6h_1_R1.fastq.gz,fq/INV_6h_1_R2.fastq.gz
INV_6h_2,INVENTEDLIGAND,2,6,auto,fq/INV_6h_2_R1.fastq.gz,fq/INV_6h_2_R2.fastq.gz
"""


def make_study(
    root: Path,
    toml: str | None = None,
    replace: dict[str, str] | None = None,
    phospho_rows: list[list[str]] | None = None,
    protein_rows: list[list[str]] | None = None,
    mrna_csv: str | None = None,
) -> Path:
    """Write an invented study under ``root`` and return the study-file path."""
    text = toml if toml is not None else BASE_TOML.format(invented=INVENTED)
    for old, new in (replace or {}).items():
        assert old in text, old
        text = text.replace(old, new)
    times = ["0", "10 min", "45 min", "24 h"]
    write_tsv(
        root / "design/phospho.sdrf.tsv",
        SDRF_HEADER,
        phospho_rows
        if phospho_rows is not None
        else sdrf_rows("enrichment of phosphorylated Protein", "INVphos", times),
    )
    write_tsv(
        root / "design/protein.sdrf.tsv",
        SDRF_HEADER,
        protein_rows if protein_rows is not None else sdrf_rows("no enrichment", "INVprot", times),
    )
    (root / "design/mrna.csv").write_text(mrna_csv if mrna_csv is not None else MRNA_CSV)
    (root / "design/adopted_design.csv").write_text(
        "sample,condition,replicate,time,time_unit\nINV_A,INVENTEDLIGAND,1,0,min\n"
    )
    path = root / "invented_study.toml"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture()
def study_path(tmp_path: Path) -> Path:
    return make_study(tmp_path)


def dedent(text: str) -> str:
    return textwrap.dedent(text)


def kv(**kwargs: Any) -> dict[str, Any]:
    return kwargs
