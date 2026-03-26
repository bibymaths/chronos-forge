#!/usr/bin/env python3
"""Compute basic QC metrics from an mzML file and write an mzQC JSON report.

Usage:
    mzqc_check.py <input.mzML> <output.mzqc> [--min_ms2 N] [--min_tic N]

Exits non-zero when the spectrum count or total-ion-current fall below the
specified thresholds.
"""

import argparse
import json
import sys
import xml.etree.ElementTree as ET


def parse_args():
    parser = argparse.ArgumentParser(description="Basic mzML QC check")
    parser.add_argument("input_mzml", help="Path to the input mzML file")
    parser.add_argument("output_mzqc", help="Path for the output mzQC JSON")
    parser.add_argument(
        "--min_ms2", type=int, default=1000,
        help="Minimum number of MS2 spectra (default: 1000)",
    )
    parser.add_argument(
        "--min_tic", type=float, default=1e6,
        help="Minimum total ion current (default: 1e6)",
    )
    return parser.parse_args()


def count_spectra_and_tic(mzml_path):
    """Parse mzML XML to count MS2 spectra and sum TIC values."""
    ns = {"ms": "http://psi.hupo.org/ms/mzml"}
    tree = ET.parse(mzml_path)
    root = tree.getroot()

    ms2_count = 0
    total_tic = 0.0

    for spectrum in root.iter("{http://psi.hupo.org/ms/mzml}spectrum"):
        ms_level = None
        tic_value = 0.0

        for cv in spectrum.iter("{http://psi.hupo.org/ms/mzml}cvParam"):
            if cv.get("name") == "ms level":
                ms_level = int(cv.get("value", "0"))
            if cv.get("name") == "total ion current":
                tic_value = float(cv.get("value", "0"))

        if ms_level == 2:
            ms2_count += 1
        total_tic += tic_value

    return ms2_count, total_tic


def write_mzqc(output_path, ms2_count, total_tic, input_file):
    """Write a simplified mzQC JSON report."""
    report = {
        "mzQC": {
            "version": "1.0.0",
            "runQualities": [
                {
                    "metadata": {
                        "inputFiles": [{"name": input_file}],
                    },
                    "qualityMetrics": [
                        {
                            "name": "MS2 spectrum count",
                            "value": ms2_count,
                        },
                        {
                            "name": "Total ion current (sum)",
                            "value": total_tic,
                        },
                    ],
                }
            ],
        }
    }
    with open(output_path, "w") as fh:
        json.dump(report, fh, indent=2)


def main():
    args = parse_args()
    ms2_count, total_tic = count_spectra_and_tic(args.input_mzml)
    write_mzqc(args.output_mzqc, ms2_count, total_tic, args.input_mzml)

    errors = []
    if ms2_count < args.min_ms2:
        errors.append(
            f"MS2 count {ms2_count} below threshold {args.min_ms2}"
        )
    if total_tic < args.min_tic:
        errors.append(
            f"Total TIC {total_tic} below threshold {args.min_tic}"
        )

    if errors:
        print("QC FAIL:", "; ".join(errors), file=sys.stderr)
        sys.exit(1)

    print(f"QC PASS: MS2={ms2_count}, TIC={total_tic:.2f}")


if __name__ == "__main__":
    main()
