# data/rna: PLACEHOLDERS ONLY

Nothing in this folder describes a real experiment.

- `samplesheet.csv`, `differential_samplesheet.csv` and `contrasts.csv`
  describe four invented samples (`T0`/`T6h`, two replicates). Their FASTQ
  names (`INVENTED_RUN_6_1.fastq.gz` ...) name no real run. They used to name
  SRR11614566-SRR11614569 as RNA-seq samples. Those runs are *Balanus
  glandula* (barnacle) whole-genome sequencing from PRJNA628613, not RNA-seq
  and not part of GSE150318, which is a killifish study (see
  `docs/checked.md`).
- `fetch_sample.py` is retired and exits with status 2.

The files stay only because the legacy RNA tests read them. Real studies are
described by `studies/<id>.toml` (see `docs/DESIGN.md`).
