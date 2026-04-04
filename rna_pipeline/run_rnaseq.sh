#!/usr/bin/env bash
# Run nf-core/rnaseq on Phase 1 RNA-seq data.
#
# Key outputs used downstream:
#   results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv
#   results/rna/rnaseq/star_salmon/salmon.merged.gene_tpm.tsv
#   results/rna/rnaseq/multiqc/multiqc_data/multiqc_general_stats.txt

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${ROOT_DIR}"

nextflow run nf-core/rnaseq -r 3.14.0 \
  -profile docker \
  --input data/rna/samplesheet.csv \
  --genome GRCh38 \
  --outdir results/rna/rnaseq \
  --aligner star_salmon \
  --skip_trimming false \
  --skip_markduplicates true \
  --save_reference true \
  -resume
