#!/usr/bin/env bash
# run_diffabundance.sh
# ~~~~~~~~~~~~~~~~~~~~
# Run nf-core/differentialabundance on rnaseq gene counts.
#
# Key outputs:
#   results/rna/diffabundance/deseq2/
#
# Usage:
#   bash rna_pipeline/run_diffabundance.sh [OPTIONS]
#
# Required arguments:
#   (none — defaults use project-relative paths)
#
# Optional arguments:
#   --input PATH       Path to nf-core samplesheet CSV (default: data/rna/samplesheet.csv)
#   --matrix PATH      Path to gene count matrix TSV (default: results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv)
#   --contrasts PATH   Path to contrasts CSV (default: data/rna/contrasts.csv)
#   --outdir PATH      Output directory (default: results/rna/diffabundance)
#   --profile PROFILE  Nextflow profile (default: docker)
#   --dry-run          Print the Nextflow command without executing it
#   --help             Show this help text and exit
#
# Environment variables:
#   PROJECT_ROOT  Override repository root detection
#
# Example:
#   bash rna_pipeline/run_diffabundance.sh
#   bash rna_pipeline/run_diffabundance.sh --outdir results/rna/diffabundance_v2
#   bash rna_pipeline/run_diffabundance.sh --dry-run

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="${PROJECT_ROOT:-$(cd "${SCRIPT_DIR}/.." && pwd)}"

INPUT="${ROOT_DIR}/data/rna/differential_samplesheet.csv"
MATRIX="${ROOT_DIR}/results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv"
CONTRASTS="${ROOT_DIR}/data/rna/contrasts.csv"
OUTDIR="${ROOT_DIR}/results/rna/diffabundance"
PROFILE="docker"
DRY_RUN=0

usage() {
    cat <<'EOF'
run_diffabundance.sh
~~~~~~~~~~~~~~~~~~~~
Run nf-core/differentialabundance on rnaseq gene counts.

Key outputs:
  results/rna/diffabundance/deseq2/

Usage:
  bash rna_pipeline/run_diffabundance.sh [OPTIONS]

Required arguments:
  (none — defaults use project-relative paths)

Optional arguments:
  --input PATH       Path to nf-core samplesheet CSV (default: data/rna/samplesheet.csv)
  --matrix PATH      Path to gene count matrix TSV (default: results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv)
  --contrasts PATH   Path to contrasts CSV (default: data/rna/contrasts.csv)
  --outdir PATH      Output directory (default: results/rna/diffabundance)
  --profile PROFILE  Nextflow profile (default: docker)
  --dry-run          Print the Nextflow command without executing it
  --help             Show this help text and exit

Environment variables:
  PROJECT_ROOT  Override repository root detection

Example:
  bash rna_pipeline/run_diffabundance.sh
  bash rna_pipeline/run_diffabundance.sh --outdir results/rna/diffabundance_v2
  bash rna_pipeline/run_diffabundance.sh --dry-run
EOF
    exit 0
}

require_option_value() {
    local option="$1"
    if [[ $# -lt 2 || -z "${2:-}" || "${2:-}" == --* ]]; then
        echo "ERROR: Option ${option} requires a value." >&2
        echo "Run with --help for usage." >&2
        exit 1
    fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)      require_option_value "$1" "${2-}"; INPUT="$2";     shift 2 ;;
        --matrix)     require_option_value "$1" "${2-}"; MATRIX="$2";    shift 2 ;;
        --contrasts)  require_option_value "$1" "${2-}"; CONTRASTS="$2"; shift 2 ;;
        --outdir)     require_option_value "$1" "${2-}"; OUTDIR="$2";    shift 2 ;;
        --profile)    require_option_value "$1" "${2-}"; PROFILE="$2";   shift 2 ;;
        --dry-run)    DRY_RUN=1;      shift   ;;
        -h|--help)    usage ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            echo "Run with --help for usage." >&2
            exit 1
            ;;
    esac
done

cd "${ROOT_DIR}"

CMD=(
    nextflow run nf-core/differentialabundance -r 1.4.0
    -profile "${PROFILE}"
    --input "${INPUT}"
    --matrix "${MATRIX}"
    --contrasts "${CONTRASTS}"
    --outdir "${OUTDIR}"
    --deseq2_vst true
    --study_type rnaseq
    -resume
)

if [[ $DRY_RUN -eq 1 ]]; then
    echo "[DRY-RUN] ${CMD[*]}"
else
    "${CMD[@]}"
fi
