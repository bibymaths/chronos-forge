#!/usr/bin/env bash
# run_pipeline.sh
# ~~~~~~~~~~~~~~~
# End-to-end orchestration script for chronos-forge (Phases 1–5).
#
# Usage:
#   bash run_pipeline.sh --study-id <ID> --layer <protein|phospho> [OPTIONS]
#
# Required arguments:
#   --study-id   PRIDE/GEO accession or internal study identifier (e.g. PXD028735)
#   --layer      MS quantification layer: protein or phospho
#
# Optional arguments:
#   --organism   Species name (default: "Homo sapiens")
#   --dry-run    Print commands that would be executed without running them
#   --skip-phases PHASES  Comma-separated list of phases to skip, e.g. "1,3"
#   --help       Show this help text and exit
#
# Example:
#   bash run_pipeline.sh --study-id PXD028735 --layer protein
#   bash run_pipeline.sh --study-id PXD028735 --layer phospho --organism "Mus musculus"
#   bash run_pipeline.sh --study-id PXD028735 --layer protein --dry-run
#
# Environment variables:
#   PYTHON_BIN     Python executable to use (default: python3 from PATH)
#   PROJECT_ROOT   Override repository root detection
#   LOG_DIR        Where to write the orchestration log (default: $ROOT_DIR/logs)

set -euo pipefail

# ── Defaults ────────────────────────────────────────────────────────────────
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="${PROJECT_ROOT:-${SCRIPT_DIR}}"
PYTHON_BIN="${PYTHON_BIN:-$(command -v python3 2>/dev/null || true)}"
LOG_DIR="${LOG_DIR:-${ROOT_DIR}/logs}"

STUDY_ID=""
LAYER_MS=""
ORGANISM="Homo sapiens"
DRY_RUN=0
SKIP_PHASES=""

# ── Argument parsing ─────────────────────────────────────────────────────────
usage() {
    cat <<'EOF'
run_pipeline.sh
~~~~~~~~~~~~~~~
End-to-end orchestration script for chronos-forge (Phases 1–5).

Usage:
  bash run_pipeline.sh --study-id <ID> --layer <protein|phospho> [OPTIONS]

Required arguments:
  --study-id   PRIDE/GEO accession or internal study identifier (e.g. PXD028735)
  --layer      MS quantification layer: protein or phospho

Optional arguments:
  --organism   Species name (default: "Homo sapiens")
  --dry-run    Print commands that would be executed without running them
  --skip-phases PHASES  Comma-separated list of phases to skip, e.g. "1,3"
  --help       Show this help text and exit

Example:
  bash run_pipeline.sh --study-id PXD028735 --layer protein
  bash run_pipeline.sh --study-id PXD028735 --layer phospho --organism "Mus musculus"
  bash run_pipeline.sh --study-id PXD028735 --layer protein --dry-run

Environment variables:
  PYTHON_BIN     Python executable to use (default: python3 from PATH)
  PROJECT_ROOT   Override repository root detection
  LOG_DIR        Where to write the orchestration log (default: $ROOT_DIR/logs)
EOF
    exit 0
}

require_option_value() {
    if [[ $# -lt 2 || -z "${2:-}" ]]; then
        echo "ERROR: Missing value for $1" >&2
        echo "Run with --help for usage." >&2
        exit 1
    fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --study-id)    require_option_value "$@"; STUDY_ID="$2";    shift 2 ;;
        --layer)       require_option_value "$@"; LAYER_MS="$2";    shift 2 ;;
        --organism)    require_option_value "$@"; ORGANISM="$2";    shift 2 ;;
        --dry-run)     DRY_RUN=1;                 shift   ;;
        --skip-phases) require_option_value "$@"; SKIP_PHASES="$2"; shift 2 ;;
        -h|--help)     usage ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            echo "Run with --help for usage." >&2
            exit 1
            ;;
    esac
done

# ── Validation ───────────────────────────────────────────────────────────────
if [[ -z "${STUDY_ID}" ]]; then
    echo "ERROR: --study-id is required." >&2; exit 1
fi
if [[ -z "${LAYER_MS}" ]]; then
    echo "ERROR: --layer is required (protein or phospho)." >&2; exit 1
fi
case "${LAYER_MS}" in
    protein|phospho) ;;
    *) echo "ERROR: --layer must be 'protein' or 'phospho', got '${LAYER_MS}'." >&2; exit 1 ;;
esac
if [[ -z "${PYTHON_BIN}" ]]; then
    echo "ERROR: python3 is required but was not found in PATH." >&2; exit 1
fi

_skip_phase() {
    local phase="$1"
    [[ ",${SKIP_PHASES}," == *",${phase},"* ]]
}

# ── Logging setup ────────────────────────────────────────────────────────────
mkdir -p "${LOG_DIR}"
LOG_FILE="${LOG_DIR}/run_pipeline_${STUDY_ID}_$(date +%Y%m%dT%H%M%S).log"

run() {
    if [[ $DRY_RUN -eq 1 ]]; then
        echo "[DRY-RUN] $*"
    else
        echo "[RUN] $*" | tee -a "${LOG_FILE}"
        "$@" 2>&1 | tee -a "${LOG_FILE}"
    fi
}

cd "${ROOT_DIR}"

if [[ $DRY_RUN -eq 1 ]]; then
    echo "DRY-RUN mode — no commands will be executed."
fi
echo "study_id  : ${STUDY_ID}"
echo "layer     : ${LAYER_MS}"
echo "organism  : ${ORGANISM}"
echo "root      : ${ROOT_DIR}"
[[ $DRY_RUN -eq 0 ]] && echo "log       : ${LOG_FILE}"
echo ""

# ── Dependency checks (skip in dry-run) ──────────────────────────────────────
if [[ $DRY_RUN -eq 0 ]]; then
    for cmd in nextflow nf-test; do
        if ! command -v "${cmd}" >/dev/null 2>&1; then
            echo "ERROR: required command '${cmd}' not found in PATH." >&2
            exit 1
        fi
    done
fi

# ── Phase 1: Fetch data ───────────────────────────────────────────────────────
if ! _skip_phase 1; then
    echo "=== PHASE 1: Fetch data ==="
    run "${PYTHON_BIN}" "${ROOT_DIR}/data/ms/fetch_sample.py" \
        --project-accession "${STUDY_ID}"
    run "${PYTHON_BIN}" "${ROOT_DIR}/data/rna/fetch_sample.py"
    run "${PYTHON_BIN}" "${ROOT_DIR}/data/idmap/build_idmap.py"
    run "${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase1.py" -v --tb=short
fi

# ── Phase 2: Mass spec pipeline ───────────────────────────────────────────────
if ! _skip_phase 2; then
    echo "=== PHASE 2: Mass spec pipeline ==="
    (
        cd "${ROOT_DIR}/ms_pipeline"
        run nextflow run main.nf -profile docker,test -resume
    )
    run nf-test test "${ROOT_DIR}/ms_pipeline/tests/" --profile docker,test
fi

# ── Phase 3: RNA-seq pipeline ─────────────────────────────────────────────────
if ! _skip_phase 3; then
    echo "=== PHASE 3: RNA-seq pipeline ==="
    run bash "${ROOT_DIR}/rna_pipeline/run_rnaseq.sh"
    run "${PYTHON_BIN}" "${ROOT_DIR}/rna_pipeline/validate_rnaseq_output.py"
    run bash "${ROOT_DIR}/rna_pipeline/run_diffabundance.sh"
    run "${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase3.py" -v
fi

# ── Phase 4: Clean to time-series matrices ────────────────────────────────────
if ! _skip_phase 4; then
    echo "=== PHASE 4: Clean to time-series matrices ==="
    run "${PYTHON_BIN}" "${ROOT_DIR}/etl/clean_to_timeseries.py" \
        --mode ms \
        --input "${ROOT_DIR}/results/ms/fold_changes.csv" \
        --idmap "${ROOT_DIR}/data/idmap/uniprot_to_ensembl.tsv" \
        --baseline T0 \
        --out_prefix "${ROOT_DIR}/results/clean/ms_${LAYER_MS}" \
        --study_type "${LAYER_MS}"

    run "${PYTHON_BIN}" "${ROOT_DIR}/etl/clean_to_timeseries.py" \
        --mode rna \
        --input "${ROOT_DIR}/results/rna/diffabundance/deseq2" \
        --idmap "${ROOT_DIR}/data/idmap/ensembl_to_uniprot.tsv" \
        --baseline T0 \
        --out_prefix "${ROOT_DIR}/results/clean/rna"

    run "${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase4.py" -v
fi

# ── Phase 5: Upload to database ───────────────────────────────────────────────
if ! _skip_phase 5; then
    echo "=== PHASE 5: Upload to database ==="
    run "${PYTHON_BIN}" "${ROOT_DIR}/etl/db_write.py" \
        --lfc_matrix  "${ROOT_DIR}/results/clean/ms_${LAYER_MS}_logFC_matrix.csv" \
        --padj_matrix "${ROOT_DIR}/results/clean/ms_${LAYER_MS}_padj_matrix.csv" \
        --study_id    "${STUDY_ID}" \
        --layer       "${LAYER_MS}" \
        --organism    "${ORGANISM}"

    run "${PYTHON_BIN}" "${ROOT_DIR}/etl/db_write.py" \
        --lfc_matrix  "${ROOT_DIR}/results/clean/rna_logFC_matrix.csv" \
        --padj_matrix "${ROOT_DIR}/results/clean/rna_padj_matrix.csv" \
        --study_id    "${STUDY_ID}" \
        --layer       rna \
        --organism    "${ORGANISM}"

    run "${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase5.py" -v
fi

echo ""
echo "=== ALL PHASES COMPLETE for study ${STUDY_ID} ==="
