"""The mRNA long table for ptmcurve, from nf-core/rnaseq's ``salmon.merged.gene_tpm.tsv``.

Rules (from the owner's brief; ptmcurve's format in docs/checked.md):

* ``site_id`` and ``gene`` are the gene name; the Ensembl id goes in a
  separate file (``mrna_gene_ids.tsv``), because ptmcurve rejects any column
  it does not know.
* ``value`` is log2(TPM), ``value_type`` is ``log2_intensity``.
* A TPM of 0 is left missing (empty ``value``, the row is kept), with no
  pseudocount, and counted per gene and time (``mrna_zero_tpm.tsv``). An
  ``NA`` TPM is left missing too and counted separately.
* A gene name that occurs on more than one row is reported and left out,
  never merged (``mrna_left_out.tsv``); so is a row without a gene name.
* Samples in the table but not in the design are left out and counted; a
  design sample missing from the table is an error.
"""

from __future__ import annotations

import csv
import math
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from .design import Design
from .errors import StepError
from .timepoints import format_value

LONG_COLUMNS = (
    "site_id",
    "condition",
    "replicate",
    "time",
    "value",
    "value_type",
    "time_unit",
    "gene",
)
MISSING_NAMES = {"", "NA", "nan", "NaN", "None"}


@dataclass
class MrnaReport:
    genes_in: int = 0
    genes_written: int = 0
    rows_written: int = 0
    zero_tpm: int = 0
    na_tpm: int = 0
    left_out: dict[str, str] = field(default_factory=dict)  # gene_id -> reason
    samples_left_out: list[str] = field(default_factory=list)
    gene_name_is_id: int = 0

    def lines(self) -> list[str]:
        reasons = Counter(self.left_out.values())
        out = [
            f"{self.genes_in} genes in the TPM table, {self.genes_written} written "
            f"({self.rows_written} rows)",
            f"{self.zero_tpm} values with TPM 0 left missing (no pseudocount)",
            f"{self.na_tpm} values with TPM NA left missing",
        ]
        out += [f"{n} genes left out: {reason}" for reason, n in sorted(reasons.items())]
        if self.samples_left_out:
            out.append(
                f"{len(self.samples_left_out)} table columns not in the design, left out: "
                + ", ".join(self.samples_left_out)
            )
        if self.gene_name_is_id:
            out.append(f"{self.gene_name_is_id} genes whose name equals their id (kept)")
        return out


def write_long_table(tpm_file: Path, design: Design, out_dir: Path) -> MrnaReport:
    """Write ``mrna_long.csv`` and its side files into ``out_dir``."""
    with tpm_file.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows or rows[0][:2] != ["gene_id", "gene_name"]:
        raise StepError(
            f"{tpm_file}: expected columns gene_id, gene_name, then samples "
            f"(nf-core/rnaseq 3.28.0); found {rows[0][:3] if rows else 'an empty file'}"
        )
    header = rows[0]
    by_sample = {r.sample: r for r in design.runs}
    columns = header[2:]
    missing = sorted(set(by_sample) - set(columns))
    if missing:
        raise StepError(
            f"{tpm_file}: {len(missing)} design sample(s) are not in the table: "
            + ", ".join(missing)
        )
    report = MrnaReport()
    report.samples_left_out = [c for c in columns if c not in by_sample]
    use = [(i + 2, by_sample[c]) for i, c in enumerate(columns) if c in by_sample]

    names = Counter(r[1] for r in rows[1:] if len(r) > 1)
    report.genes_in = len(rows) - 1
    zero_by: dict[tuple[str, float], int] = defaultdict(int)
    out_dir.mkdir(parents=True, exist_ok=True)
    long_path = out_dir / "mrna_long.csv"
    ids_path = out_dir / "mrna_gene_ids.tsv"
    with (
        long_path.open("w", newline="", encoding="utf-8") as lf,
        ids_path.open("w", newline="", encoding="utf-8") as idf,
    ):
        lw = csv.writer(lf, lineterminator="\n")
        iw = csv.writer(idf, delimiter="\t", lineterminator="\n")
        lw.writerow(LONG_COLUMNS)
        iw.writerow(["site_id", "gene_id"])
        for n, row in enumerate(rows[1:], start=2):
            if len(row) != len(header):
                raise StepError(f"{tpm_file}: row {n} has {len(row)} fields, header {len(header)}")
            gene_id, name = row[0], row[1]
            if name in MISSING_NAMES:
                report.left_out[gene_id] = "no gene name"
                continue
            if names[name] > 1:
                report.left_out[gene_id] = "gene name on more than one row (not merged)"
                continue
            if name == gene_id:
                report.gene_name_is_id += 1
            iw.writerow([name, gene_id])
            report.genes_written += 1
            for col, run in use:
                text = row[col].strip()
                if text in ("NA", ""):
                    report.na_tpm += 1
                    value = ""
                else:
                    try:
                        tpm = float(text)
                    except ValueError as exc:
                        raise StepError(
                            f"{tpm_file}: row {n}, column {header[col]}: {text!r} is not a number"
                        ) from exc
                    if tpm < 0 or math.isnan(tpm):
                        raise StepError(f"{tpm_file}: row {n}, column {header[col]}: TPM {text}")
                    if tpm == 0:
                        report.zero_tpm += 1
                        zero_by[(name, run.time)] += 1
                        value = ""
                    else:
                        value = f"{math.log2(tpm):.10g}"
                lw.writerow(
                    [
                        name,
                        run.condition,
                        run.replicate,
                        format_value(run.time),
                        value,
                        "log2_intensity",
                        run.time_unit,
                        name,
                    ]
                )
                report.rows_written += 1
    unit = design.runs[0].time_unit if design.runs else ""
    totals: Counter[float] = Counter(r.time for _, r in use)
    with (out_dir / "mrna_zero_tpm.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "time", "time_unit", "samples_with_tpm_0", "samples"])
        for (gene, t), count in sorted(zero_by.items()):
            w.writerow([gene, format_value(t), unit, count, totals[t]])
    with (out_dir / "mrna_left_out.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene_id", "gene_name", "reason"])
        name_of = {r[0]: r[1] for r in rows[1:]}
        for gid, reason in sorted(report.left_out.items()):
            w.writerow([gid, name_of.get(gid, ""), reason])
    (out_dir / "mrna_report.txt").write_text("\n".join(report.lines()) + "\n", encoding="utf-8")
    return report
