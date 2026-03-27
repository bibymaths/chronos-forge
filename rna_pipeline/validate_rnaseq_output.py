#!/usr/bin/env python3
"""Validate nf-core/rnaseq outputs before running differential abundance.

Checks:
  1. MultiQC general stats — per-sample mapping rate > 70 %, rRNA < 10 %.
  2. Salmon merged gene counts — gene count > 10 000 and correct sample count.
  3. Writes results/rna/rnaseq_qc_pass.json with per-sample QC summary.

Exits non-zero when ANY sample fails.
"""

import csv
import json
import sys
from pathlib import Path
from typing import Optional

# ── defaults ────────────────────────────────────────────────────────

ROOT = Path(__file__).resolve().parent.parent

MULTIQC_STATS = (
    ROOT / "results" / "rna" / "rnaseq" / "multiqc"
    / "multiqc_data" / "multiqc_general_stats.txt"
)
COUNTS_TSV = (
    ROOT / "results" / "rna" / "rnaseq" / "star_salmon"
    / "salmon.merged.gene_counts.tsv"
)
QC_OUTPUT = ROOT / "results" / "rna" / "rnaseq_qc_pass.json"

SAMPLESHEET = ROOT / "data" / "rna" / "samplesheet.csv"

MIN_MAPPING_RATE = 70.0
MAX_RRNA_PCT = 10.0
MIN_GENE_COUNT = 10_000


# ── helpers ─────────────────────────────────────────────────────────


def _count_samples(samplesheet: Path) -> int:
    """Return the number of unique samples in the nf-core samplesheet."""
    with open(samplesheet, newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = reader.fieldnames or []

        sample_col = _find_column(fieldnames, "sample")
        if sample_col is None:
            print(
                "ERROR: Cannot find 'sample' column in nf-core samplesheet",
                file=sys.stderr,
            )
            sys.exit(1)

        samples: set[str] = set()
        for row in reader:
            samples.add(row[sample_col])

        return len(samples)


def _find_column(fieldnames: list[str], *candidates: str) -> Optional[str]:
    """Return the first column name that matches any candidate (case-insensitive).

    Searches fieldnames for each candidate in order and returns the actual
    column name from fieldnames on the first match, or None if not found.
    """
    lower_map = {f.lower(): f for f in fieldnames}
    for c in candidates:
        if c.lower() in lower_map:
            return lower_map[c.lower()]
    return None


def validate_multiqc(stats_path: Path) -> dict:
    """Parse multiqc_general_stats.txt and return per-sample QC results.

    Returns a dict: {sample: {mapping_rate: float, rrna_pct: float|None, pass: bool}}
    """
    results: dict = {}

    with open(stats_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []

        sample_col = _find_column(fieldnames, "Sample")
        mapping_col = _find_column(
            fieldnames,
            "STAR_mqc-generalstats-star-uniquely_mapped_percent",
            "STAR_uniquely_mapped_percent",
            "uniquely_mapped_percent",
            "STAR - % Uniquely mapped reads",
        )
        rrna_col = _find_column(
            fieldnames,
            "RSeQC_mqc-generalstats-rseqc-rrna_pct",
            "rRNA_pct",
            "rrna_pct",
        )

        if sample_col is None:
            print(
                "ERROR: Cannot find sample column in MultiQC stats",
                file=sys.stderr,
            )
            sys.exit(1)

        if mapping_col is None:
            print(
                "ERROR: Cannot find mapping rate column in MultiQC stats",
                file=sys.stderr,
            )
            sys.exit(1)

        if rrna_col is None:
            print(
                "ERROR: Cannot find rRNA percentage column in MultiQC stats",
                file=sys.stderr,
            )
            sys.exit(1)

        for row in reader:
            sample = row[sample_col]

            mapping_rate = None
            if row.get(mapping_col):
                try:
                    mapping_rate = float(row[mapping_col])
                except ValueError:
                    mapping_rate = None

            rrna_pct = None
            if row.get(rrna_col):
                try:
                    rrna_pct = float(row[rrna_col])
                except ValueError:
                    rrna_pct = None

            passed = True

            # Missing or invalid mapping/rRNA values are treated as QC failures.
            if mapping_rate is None:
                passed = False
            elif mapping_rate < MIN_MAPPING_RATE:
                passed = False

            if rrna_pct is None:
                passed = False
            elif rrna_pct > MAX_RRNA_PCT:
                passed = False

            results[sample] = {
                "mapping_rate": mapping_rate,
                "rrna_pct": rrna_pct,
                "pass": passed,
            }

    return results


def validate_counts(counts_path: Path, n_samples: int) -> None:
    """Assert gene count matrix has >10 000 genes and correct column count."""
    with open(counts_path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        n_genes = sum(1 for _ in reader)

    if n_genes <= MIN_GENE_COUNT:
        print(
            f"ERROR: Gene count matrix has {n_genes} genes "
            f"(expected >{MIN_GENE_COUNT})",
            file=sys.stderr,
        )
        sys.exit(1)

    expected_cols = n_samples + 1  # gene_id + per-sample columns
    if len(header) != expected_cols:
        print(
            f"ERROR: Gene count matrix has {len(header)} columns "
            f"(expected {expected_cols}: 1 gene_id + {n_samples} samples)",
            file=sys.stderr,
        )
        sys.exit(1)


def main() -> None:
    # --- check required files exist ---
    for path, label in [
        (MULTIQC_STATS, "MultiQC general stats"),
        (COUNTS_TSV, "Salmon merged gene counts"),
        (SAMPLESHEET, "RNA samplesheet"),
    ]:
        if not path.exists():
            print(f"ERROR: {label} not found: {path}", file=sys.stderr)
            sys.exit(1)

    n_samples = _count_samples(SAMPLESHEET)

    # --- MultiQC mapping / rRNA check ---
    qc_results = validate_multiqc(MULTIQC_STATS)

    # --- gene count matrix check ---
    validate_counts(COUNTS_TSV, n_samples)

    # --- write QC JSON ---
    QC_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with open(QC_OUTPUT, "w") as fh:
        json.dump(qc_results, fh, indent=2)
    print(f"QC results written to {QC_OUTPUT}")

    # --- fail if any sample failed ---
    failed = [s for s, v in qc_results.items() if not v["pass"]]
    if failed:
        print(
            f"QC FAIL: {len(failed)} sample(s) below thresholds: "
            + ", ".join(failed),
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"QC PASS: all {len(qc_results)} samples passed")


if __name__ == "__main__":
    main()
