# data/ms: PLACEHOLDERS ONLY

Nothing in this folder describes a real experiment.

- `annotation.csv` and `contrasts.csv` name `file1.raw`-`file4.raw` with the
  conditions `TNF_T0` and `TNF_T60`. These are invented labels for testing the
  legacy pipeline's wiring. They do not belong to PXD028735 or to any other
  dataset.
- PXD028735, which older docs called a TNF phospho time course in HeLa, is a
  label-free benchmark of human, yeast and E. coli digests with no PTMs (see
  `docs/checked.md`).
- `fetch_sample.py` is retired and exits with status 2.

Real studies are described by `studies/<id>.toml` and run with the
`chronosforge` package (see `docs/DESIGN.md`).
