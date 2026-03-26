#!/usr/bin/env python3
"""Fetch small RNA-seq sample data from GEO/SRA (GSE150318).

Downloads 4 paired-end FASTQ runs via sra-tools fasterq-dump,
computes MD5 checksums, and writes nf-core samplesheet + contrasts CSVs.
"""

import csv
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent

# SRR accessions: 4 runs from GSE150318 (2 timepoints × 2 replicates)
SRR_ACCESSIONS = [
    "SRR11614566",
    "SRR11614567",
    "SRR11614568",
    "SRR11614569",
]

# Samplesheet mapping
SAMPLESHEET_ROWS = [
    {
        "sample": "T0_rep1",
        "fastq_1": "SRR11614566_1.fastq.gz",
        "fastq_2": "SRR11614566_2.fastq.gz",
        "strandedness": "auto",
    },
    {
        "sample": "T0_rep2",
        "fastq_1": "SRR11614567_1.fastq.gz",
        "fastq_2": "SRR11614567_2.fastq.gz",
        "strandedness": "auto",
    },
    {
        "sample": "T6h_rep1",
        "fastq_1": "SRR11614568_1.fastq.gz",
        "fastq_2": "SRR11614568_2.fastq.gz",
        "strandedness": "auto",
    },
    {
        "sample": "T6h_rep2",
        "fastq_1": "SRR11614569_1.fastq.gz",
        "fastq_2": "SRR11614569_2.fastq.gz",
        "strandedness": "auto",
    },
]

CONTRASTS = [
    {
        "id": "T6h_vs_T0",
        "variable": "timepoint",
        "reference": "T0",
        "target": "T6h",
        "blocking": "",
    },
]


def md5_file(filepath: Path) -> str:
    """Compute MD5 hex digest for a file."""
    h = hashlib.md5()
    with open(filepath, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_fastqs() -> dict[str, str]:
    """Download FASTQ files via fasterq-dump, gzip, and compute MD5s."""
    checksums: dict[str, str] = {}

    for srr in SRR_ACCESSIONS:
        print(f"Downloading {srr} ...")
        try:
            subprocess.run(
                [
                    "fasterq-dump",
                    "--split-files",
                    "--outdir",
                    str(DATA_DIR),
                    srr,
                ],
                check=True,
            )
        except FileNotFoundError:
            sys.exit(
                "fasterq-dump not found. Install sra-tools: "
                "conda install -c bioconda sra-tools"
            )

        # Gzip the output files and validate expected outputs at each step
        for suffix in ("_1.fastq", "_2.fastq"):
            raw = DATA_DIR / f"{srr}{suffix}"
            gz = DATA_DIR / f"{srr}{suffix}.gz"

            if not raw.exists():
                sys.exit(
                    f"Expected FASTQ file '{raw.name}' was not produced by "
                    f"fasterq-dump for accession {srr}. Aborting."
                )

            print(f"  Compressing {raw.name} ...")
            try:
                subprocess.run(["gzip", "-f", str(raw)], check=True)
            except FileNotFoundError:
                sys.exit(
                    "gzip not found. Please install gzip "
                    "(e.g. apt install gzip or brew install gzip)."
                )
            except subprocess.CalledProcessError as exc:
                sys.exit(
                    f"gzip failed while compressing {raw.name} "
                    f"(exit code {exc.returncode}). "
                    "Please check disk space, file permissions, and try again."
                )

            if not gz.exists():
                sys.exit(
                    f"Compression failed: expected gzipped file '{gz.name}' "
                    f"was not created for accession {srr}. Aborting."
                )

            checksums[gz.name] = md5_file(gz)

    return checksums


def write_checksums(checksums: dict[str, str]) -> None:
    """Save checksums.json."""
    path = DATA_DIR / "checksums.json"
    with open(path, "w") as fh:
        json.dump(checksums, fh, indent=2)
    print(f"Wrote {path}")


def write_samplesheet() -> None:
    """Save samplesheet.csv in nf-core/rnaseq format."""
    path = DATA_DIR / "samplesheet.csv"
    fieldnames = ["sample", "fastq_1", "fastq_2", "strandedness"]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(SAMPLESHEET_ROWS)
    print(f"Wrote {path}")


def write_contrasts() -> None:
    """Save contrasts.csv in nf-core/differentialabundance format."""
    path = DATA_DIR / "contrasts.csv"
    fieldnames = ["id", "variable", "reference", "target", "blocking"]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(CONTRASTS)
    print(f"Wrote {path}")


def main() -> None:
    os.makedirs(DATA_DIR, exist_ok=True)
    checksums = fetch_fastqs()
    write_checksums(checksums)
    write_samplesheet()
    write_contrasts()
    print("Phase 1B complete — RNA-seq sample data fetched and validated.")


if __name__ == "__main__":
    main()
