# mrna()

```python
raw.mrna()
```

1. ChronosForge writes the nf-core/rnaseq 3.28.0 sample sheet with only the
   columns its schema knows: `sample, fastq_1, fastq_2, strandedness`. A
   sample on two rows is an error, because rnaseq would merge such rows as
   lanes.
2. It runs
   `nextflow run nf-core/rnaseq -r 3.28.0 -profile <profile> --input ...
   --fasta <genome_fasta> --gtf <annotation_gtf> --outdir ...`. With
   `-profile mamba` no container is needed.
3. From `salmon.merged.gene_tpm.tsv` (columns `gene_id`, `gene_name`, then
   samples) it writes `<outdir>/exports/mrna_long.csv`, a ptmcurve long
   table:

| column | value |
|---|---|
| `site_id`, `gene` | the gene name |
| `condition`, `replicate`, `time`, `time_unit` | from the sample sheet (days become hours) |
| `value` | log2(TPM) |
| `value_type` | `log2_intensity` |

Rules:

- A TPM of 0 is left **missing**: the row is kept with an empty value, and no
  pseudocount is added. Zeros are counted per gene and time in
  `mrna_zero_tpm.tsv`. `NA` is left missing too, and counted separately.
- A gene name on more than one row is reported in `mrna_left_out.tsv` and left
  out, **never merged**. So is a row without a gene name.
- The Ensembl id is kept in `mrna_gene_ids.tsv` (`site_id`, `gene_id`).
  ptmcurve rejects any column it does not know, so the id cannot go in the
  long table itself.
- Table columns that are not in the sample sheet are left out and counted. A
  sample-sheet sample missing from the table is an error.
- `mrna_report.txt` sums up all of the above.
