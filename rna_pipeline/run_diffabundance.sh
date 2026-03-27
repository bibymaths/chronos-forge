#!/usr/bin/env bash
# Run nf-core/differentialabundance on rnaseq gene counts.
#
# Key outputs:
#   results/rna/diffabundance/deseq2/

set -euo pipefail

nextflow run nf-core/differentialabundance -r 1.4.0 \
  -profile docker \
  --input data/rna/samplesheet.csv \
  --matrix results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv \
  --contrasts data/rna/contrasts.csv \
  --outdir results/rna/diffabundance \
  --deseq2_vst true \
  --study_type rnaseq \
  -resume
