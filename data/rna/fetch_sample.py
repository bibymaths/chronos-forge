#!/usr/bin/env python3
"""Retired. This script must not be used.

It used to download SRR11614566-SRR11614569 and describe them as four RNA-seq
runs of GSE150318 (two time points, two replicates). They are Balanus glandula
whole-genome sequencing runs of PRJNA628613, and GSE150318 is a killifish
(Nothobranchius furzeri) study (see ``docs/checked.md``). Use
``chronosforge.Raw(...).fetch()``, which takes runs and their design from the
study file's sample sheet.
"""

import sys

MESSAGE = (
    "data/rna/fetch_sample.py is retired: its SRR runs are barnacle WGS, not "
    "RNA-seq of GSE150318. Use chronosforge.Raw(study).fetch() instead "
    "(see docs/DESIGN.md)."
)


def main() -> int:
    print(f"ERROR: {MESSAGE}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
