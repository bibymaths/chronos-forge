#!/usr/bin/env python3
"""Phase 1 tests — validate sample data acquisition and metadata files.

CSV format tests run unconditionally (the files are committed to the repo).
Checksum verification tests are skipped when the large raw/FASTQ files
have not been downloaded yet (they require running the fetch scripts).
"""

import csv
import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
MIN_EXPECTED_MAPPING_ROWS = 100
MS_DIR = ROOT / "data" / "ms"
RNA_DIR = ROOT / "data" / "rna"
IDMAP_DIR = ROOT / "data" / "idmap"


# ── helpers ──────────────────────────────────────────────────────────


def _read_csv_columns(path: Path) -> list[str]:
    """Return the header row of a CSV file."""
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        return next(reader)


def _sha1_file(filepath: Path) -> str:
    h = hashlib.sha1()
    with open(filepath, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(filepath: Path) -> str:
    h = hashlib.md5()
    with open(filepath, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ── 1A  Mass Spec ────────────────────────────────────────────────────


_ms_checksums_path = MS_DIR / "checksums.json"
_ms_checksums_exist = _ms_checksums_path.exists()


@pytest.mark.skipif(
    not _ms_checksums_exist,
    reason="MS raw files not downloaded (run data/ms/fetch_sample.py first)",
)
def test_ms_checksums_match():
    """For each file in checksums.json, recompute SHA-1 and assert equal."""
    with open(_ms_checksums_path) as fh:
        checksums = json.load(fh)

    assert len(checksums) > 0, "checksums.json is empty"

    for filename, expected_sha1 in checksums.items():
        filepath = MS_DIR / filename
        assert filepath.exists(), f"{filename} not found on disk"
        actual = _sha1_file(filepath)
        assert actual == expected_sha1, (
            f"SHA-1 mismatch for {filename}: expected {expected_sha1}, got {actual}"
        )


def test_annotation_csv_columns():
    """annotation.csv must have exactly the MSstats required columns."""
    cols = _read_csv_columns(MS_DIR / "annotation.csv")
    assert cols == ["Raw.file", "Experiment", "Condition", "BioReplicate", "Run"]


def test_contrasts_csv_format_ms():
    """MS contrasts.csv must have Name / Numerator / Denominator."""
    cols = _read_csv_columns(MS_DIR / "contrasts.csv")
    assert cols == ["Name", "Numerator", "Denominator"]


# ── 1B  RNA-Seq ──────────────────────────────────────────────────────


_rna_checksums_path = RNA_DIR / "checksums.json"
_rna_checksums_exist = _rna_checksums_path.exists()


@pytest.mark.skipif(
    not _rna_checksums_exist,
    reason="FASTQ files not downloaded (run data/rna/fetch_sample.py first)",
)
def test_rna_checksums_match():
    """For each file in checksums.json, recompute MD5 and assert equal."""
    with open(_rna_checksums_path) as fh:
        checksums = json.load(fh)

    assert len(checksums) > 0, "checksums.json is empty"

    for filename, expected_md5 in checksums.items():
        filepath = RNA_DIR / filename
        assert filepath.exists(), f"{filename} not found on disk"
        actual = _md5_file(filepath)
        assert actual == expected_md5, (
            f"MD5 mismatch for {filename}: expected {expected_md5}, got {actual}"
        )


def test_samplesheet_csv_columns():
    """samplesheet.csv must have the nf-core/rnaseq required columns."""
    cols = _read_csv_columns(RNA_DIR / "samplesheet.csv")
    assert cols == ["sample", "fastq_1", "fastq_2", "strandedness"]


def test_contrasts_csv_format_rna():
    """RNA contrasts.csv must have id / variable / reference / target / blocking."""
    cols = _read_csv_columns(RNA_DIR / "contrasts.csv")
    assert cols == ["id", "variable", "reference", "target", "blocking"]


# ── 1C  ID Mapping ──────────────────────────────────────────────────


def test_idmap_nonempty():
    """ensembl_to_uniprot.tsv must have >100 data rows."""
    path = IDMAP_DIR / "ensembl_to_uniprot.tsv"
    assert path.exists(), "ensembl_to_uniprot.tsv not found"

    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)

    assert len(rows) > MIN_EXPECTED_MAPPING_ROWS, (
        f"Expected >{MIN_EXPECTED_MAPPING_ROWS} rows in ensembl_to_uniprot.tsv, "
        f"found {len(rows)}"
    )

    # Verify expected columns
    assert set(rows[0].keys()) == {
        "ensembl_gene_id",
        "uniprot_id",
        "gene_symbol",
    }
