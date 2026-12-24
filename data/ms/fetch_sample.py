#!/usr/bin/env python3
"""Retired. This script must not be used.

It used to download the first four ``.raw`` files of a PRIDE project (by
default PXD028735), rename them ``file1.raw``-``file4.raw`` and give them an
invented two-condition design (``TNF_T0``/``TNF_T60``). PXD028735 is a
label-free benchmark of human, yeast and E. coli digests, not a TNF time course
(see ``docs/checked.md``), and no PRIDE project's first four files have a known
design. Use ``chronosforge.Raw(...).fetch()``, which downloads only the files a
study file names and takes their design from an SDRF.
"""

import sys

MESSAGE = (
    "data/ms/fetch_sample.py is retired: it attached an invented TNF_T0/TNF_T60 "
    "design to arbitrary PRIDE files. Use chronosforge.Raw(study).fetch() instead "
    "(see docs/DESIGN.md)."
)


def main() -> int:
    print(f"ERROR: {MESSAGE}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
