#!/usr/bin/env bash
# run_rnaseq.sh
# ~~~~~~~~~~~~~
# Run nf-core/rnaseq on Phase 1 RNA-seq data.
#
# Key outputs used downstream:
#   results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv
#   results/rna/rnaseq/star_salmon/salmon.merged.gene_tpm.tsv
#   results/rna/rnaseq/multiqc/multiqc_data/multiqc_general_stats.txt
#
# Usage:
#   bash rna_pipeline/run_rnaseq.sh [OPTIONS]
#
# Required arguments:
#   (none — defaults use project-relative paths)
#
# Optional arguments:
#   --input PATH        Path to nf-core samplesheet CSV (default: data/rna/samplesheet.csv)
#   --outdir PATH       Output directory (default: results/rna/rnaseq)
#   --genome GENOME     Reference genome (default: GRCh38)
#   --profile PROFILE   Nextflow profile (default: docker)
#   --dry-run           Print the Nextflow command without executing it
#   --help              Show this help text and exit
#
# Environment variables:
#   PROJECT_ROOT  Override repository root detection
#
# Example:
#   bash rna_pipeline/run_rnaseq.sh
#   bash rna_pipeline/run_rnaseq.sh --input data/rna/samplesheet.csv --outdir results/rna/rnaseq
#   bash rna_pipeline/run_rnaseq.sh --dry-run

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="${PROJECT_ROOT:-$(cd "${SCRIPT_DIR}/.." && pwd)}"

INPUT="${ROOT_DIR}/data/rna/samplesheet.csv"
OUTDIR="${ROOT_DIR}/results/rna/rnaseq"
GENOME="GRCh38"
PROFILE="docker"
DRY_RUN=0

usage() {
    cat <<'EOF'
run_rnaseq.sh
~~~~~~~~~~~~~
Run nf-core/rnaseq on Phase 1 RNA-seq data.

Key outputs used downstream:
  results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv
  results/rna/rnaseq/star_salmon/salmon.merged.gene_tpm.tsv
  results/rna/rnaseq/multiqc/multiqc_data/multiqc_general_stats.txt

Usage:
  bash rna_pipeline/run_rnaseq.sh [OPTIONS]

Required arguments:
  (none — defaults use project-relative paths)

Optional arguments:
  --input PATH        Path to nf-core samplesheet CSV (default: data/rna/samplesheet.csv)
  --outdir PATH       Output directory (default: results/rna/rnaseq)
  --genome GENOME     Reference genome (default: GRCh38)
  --profile PROFILE   Nextflow profile (default: docker)
  --dry-run           Print the Nextflow command without executing it
  --help              Show this help text and exit

Environment variables:
  PROJECT_ROOT  Override repository root detection

Example:
  bash rna_pipeline/run_rnaseq.sh
  bash rna_pipeline/run_rnaseq.sh --input data/rna/samplesheet.csv --outdir results/rna/rnaseq
  bash rna_pipeline/run_rnaseq.sh --dry-run
EOF
    exit 0
}

missing_option_value() {
    echo "ERROR: Option $1 requires a value." >&2
    echo "Run with --help for usage." >&2
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            [[ $# -ge 2 && "${2:-}" != --* ]] || missing_option_value "$1"
            INPUT="$2"
            shift 2
            ;;
        --outdir)
            [[ $# -ge 2 && "${2:-}" != --* ]] || missing_option_value "$1"
            OUTDIR="$2"
            shift 2
            ;;
        --genome)
            [[ $# -ge 2 && "${2:-}" != --* ]] || missing_option_value "$1"
            GENOME="$2"
            shift 2
            ;;
        --profile)
            [[ $# -ge 2 && "${2:-}" != --* ]] || missing_option_value "$1"
            PROFILE="$2"
            shift 2
            ;;
        --dry-run)  DRY_RUN=1;    shift   ;;
        -h|--help)  usage ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            echo "Run with --help for usage." >&2
            exit 1
            ;;
    esac
done

cd "${ROOT_DIR}"

CMD=(
    nextflow run nf-core/rnaseq -r 3.14.0
    -profile "${PROFILE}"
    --input "${INPUT}"
    --genome "${GENOME}"
    --outdir "${OUTDIR}"
    --aligner star_salmon
    --skip_trimming false
    --skip_markduplicates true
    --save_reference true
    -resume
)

if [[ $DRY_RUN -eq 1 ]]; then
    echo "[DRY-RUN] ${CMD[*]}"
else
    "${CMD[@]}"
fi
