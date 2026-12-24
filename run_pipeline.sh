#!/usr/bin/env bash
# run_pipeline.sh
# ~~~~~~~~~~~~~~~
# End-to-end orchestration script for chronos-forge (Phases 1–5).
#
# Usage:
#   bash run_pipeline.sh --study-id <ID> --layer protein [OPTIONS]
#
# Required arguments:
#   --study-id   PRIDE/GEO accession or internal study identifier (e.g. STUDY001)
#   --layer      MS quantification layer: protein (phospho is rejected, see below)
#
# Optional arguments:
#   --execution-mode {synthetic,real}
#                Provenance mode recorded in layer sidecars (default: synthetic).
#                Real runs must pass --execution-mode real together with
#                --ms-time-unit, --organism and --ms-enrichment none.
#   --organism   Species name. Required with --execution-mode real (no default);
#                synthetic runs default to "Homo sapiens".
#   --ms-time-unit {minutes,hours,days}
#                Unit of the MS timepoint labels (e.g. T60). Required for Phase 4
#                when --execution-mode real.
#   --ms-enrichment {none,phospho,unknown}
#                Enrichment of the MS acquisition feeding the protein layer
#                (default: unknown). Real runs require 'none': a protein roll-up of
#                phospho-enriched samples is not global protein abundance, so the
#                protein and phospho layers must come from separate acquisitions.
#   --source-dataset NAME  Source dataset label recorded in sidecars (default: study id)
#   --dry-run    Print commands that would be executed without running them
#   --skip-phases PHASES  Comma-separated list of phases to skip, e.g. "1,3"
#   --help       Show this help text and exit
#
# --layer phospho is blocked: the MS pipeline has no validated site-level
# (phosphosite) statistical route, and protein-level statistics must never be
# stored as phospho. The run exits with status 2 before any phase starts.
#
# Output locations (under the repository root):
#   results/ms/                  MSstats output (Phase 2)
#   results/clean/protein/       protein ETL bundle (prefix protein)
#   results/clean/rna/           RNA ETL bundle (prefix rna)
#   results/db_local/            per-layer db_write output (Phase 5)
#   results/studies/<study-id>/  assembled schema-2.0 study (Phase 5)
#
# Example:
#   bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
#   bash run_pipeline.sh --study-id STUDY001 --layer protein --execution-mode real \
#       --skip-phases 1,2 --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none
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
ORGANISM=""
DRY_RUN=0
SKIP_PHASES=""
MS_TIME_UNIT=""
MS_ENRICHMENT="unknown"
EXECUTION_MODE="synthetic"
SOURCE_DATASET=""

# ── Argument parsing ─────────────────────────────────────────────────────────
usage() {
    cat <<'EOF'
run_pipeline.sh
~~~~~~~~~~~~~~~
End-to-end orchestration script for chronos-forge (Phases 1–5).

Usage:
  bash run_pipeline.sh --study-id <ID> --layer protein [OPTIONS]

Required arguments:
  --study-id   PRIDE/GEO accession or internal study identifier (e.g. STUDY001)
  --layer      MS quantification layer: protein (phospho is rejected, see below)

Optional arguments:
  --execution-mode {synthetic,real}
               Provenance mode recorded in layer sidecars (default: synthetic).
               Real runs must pass --execution-mode real together with
               --ms-time-unit, --organism and --ms-enrichment none.
  --organism   Species name. Required with --execution-mode real (no default);
               synthetic runs default to "Homo sapiens".
  --ms-time-unit {minutes,hours,days}
               Unit of the MS timepoint labels (e.g. T60). Required for Phase 4
               when --execution-mode real.
  --ms-enrichment {none,phospho,unknown}
               Enrichment of the MS acquisition feeding the protein layer
               (default: unknown). Real runs require 'none': a protein roll-up of
               phospho-enriched samples is not global protein abundance, so the
               protein and phospho layers must come from separate acquisitions.
  --source-dataset NAME  Source dataset label recorded in sidecars (default: study id)
  --dry-run    Print commands that would be executed without running them
  --skip-phases PHASES  Comma-separated list of phases to skip, e.g. "1,3"
  --help       Show this help text and exit

--layer phospho is blocked: the MS pipeline has no validated site-level
(phosphosite) statistical route, and protein-level statistics must never be
stored as phospho. The run exits with status 2 before any phase starts.

Output locations (under the repository root):
  results/ms/                  MSstats output (Phase 2)
  results/clean/protein/       protein ETL bundle (prefix protein)
  results/clean/rna/           RNA ETL bundle (prefix rna)
  results/db_local/            per-layer db_write output (Phase 5)
  results/studies/<study-id>/  assembled schema-2.0 study (Phase 5)

Example:
  bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
  bash run_pipeline.sh --study-id STUDY001 --layer protein --execution-mode real \
      --skip-phases 1,2 --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none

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
        --ms-time-unit)    require_option_value "$@"; MS_TIME_UNIT="$2";    shift 2 ;;
        --ms-enrichment)   require_option_value "$@"; MS_ENRICHMENT="$2";   shift 2 ;;
        --execution-mode)  require_option_value "$@"; EXECUTION_MODE="$2";  shift 2 ;;
        --source-dataset)  require_option_value "$@"; SOURCE_DATASET="$2";  shift 2 ;;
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
    protein) ;;
    phospho)
        echo "ERROR: --layer phospho is blocked: there is no validated site-level (phosphosite) statistical route in the MS pipeline." >&2
        echo "       Protein-level MSstats output must not be stored as phospho data." >&2
        exit 2 ;;
    *) echo "ERROR: --layer must be 'protein', got '${LAYER_MS}'." >&2; exit 1 ;;
esac
case "${EXECUTION_MODE}" in
    synthetic|real) ;;
    *) echo "ERROR: --execution-mode must be 'synthetic' or 'real', got '${EXECUTION_MODE}'." >&2; exit 1 ;;
esac
if [[ -n "${MS_TIME_UNIT}" ]]; then
    case "${MS_TIME_UNIT}" in
        minutes|hours|days) ;;
        *) echo "ERROR: --ms-time-unit must be minutes, hours or days, got '${MS_TIME_UNIT}'." >&2; exit 1 ;;
    esac
fi
case "${MS_ENRICHMENT}" in
    none|phospho|unknown) ;;
    *) echo "ERROR: --ms-enrichment must be none, phospho or unknown, got '${MS_ENRICHMENT}'." >&2; exit 1 ;;
esac
SOURCE_DATASET="${SOURCE_DATASET:-${STUDY_ID}}"
if [[ -z "${PYTHON_BIN}" ]]; then
    echo "ERROR: python3 is required but was not found in PATH." >&2; exit 1
fi

_skip_phase() {
    local phase="$1"
    [[ ",${SKIP_PHASES}," == *",${phase},"* ]]
}

if [[ "${EXECUTION_MODE}" == "real" ]] && ! _skip_phase 4; then
    if [[ -z "${MS_TIME_UNIT}" ]]; then
        echo "ERROR: --ms-time-unit {minutes,hours,days} is required for Phase 4 when --execution-mode real." >&2
        exit 1
    fi
    if [[ "${MS_ENRICHMENT}" != "none" ]]; then
        echo "ERROR: --ms-enrichment none is required for Phase 4 when --execution-mode real (got '${MS_ENRICHMENT}'):" >&2
        echo "       a protein roll-up of phospho-enriched (or unknown-enrichment) samples is not global protein abundance." >&2
        exit 1
    fi
fi
# Phases 1 and 2 only ever handle placeholder inputs: phase 1 renames the first
# four raw files of a project to file1-4.raw and gives them an invented
# TNF_T0/TNF_T60 design, and phase 2 always runs "-profile docker,test", which
# uses the bundled test inputs. Neither may run as part of a real analysis.
if [[ "${EXECUTION_MODE}" == "real" ]] && { ! _skip_phase 1 || ! _skip_phase 2; }; then
    echo "ERROR: phases 1 and 2 cannot run with --execution-mode real." >&2
    echo "       Phase 1 attaches an invented design (file1-4.raw, TNF_T0/TNF_T60) to whatever it downloads;" >&2
    echo "       phase 2 always uses '-profile docker,test', i.e. the bundled placeholder inputs." >&2
    echo "       Add --skip-phases 1,2 and supply real MS results yourself, or use the chronosforge package (docs/DESIGN.md)." >&2
    exit 2
fi
if [[ -z "${ORGANISM}" ]]; then
    if [[ "${EXECUTION_MODE}" == "real" ]] && { ! _skip_phase 4 || ! _skip_phase 5; }; then
        echo "ERROR: --organism is required when --execution-mode real (no default)." >&2
        exit 1
    fi
    ORGANISM="Homo sapiens"  # synthetic default only
fi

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
echo "mode      : ${EXECUTION_MODE}"
echo "ms enrich : ${MS_ENRICHMENT}"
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
        run nextflow run main.nf -profile docker,test -resume --outdir "${ROOT_DIR}/results"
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
    run mkdir -p "${ROOT_DIR}/results/clean/protein"
    run mkdir -p "${ROOT_DIR}/results/clean/rna"

    MS_TIME_ARGS=()
    if [[ -n "${MS_TIME_UNIT}" ]]; then
        MS_TIME_ARGS=(--time-unit "${MS_TIME_UNIT}")
    else
        MS_TIME_ARGS=(--time-unit unknown)
    fi

    run "${PYTHON_BIN}" "${ROOT_DIR}/etl/clean_to_timeseries.py" \
        --mode ms \
        --input "${ROOT_DIR}/results/ms/fold_changes.csv" \
        --baseline T0 \
        --out_prefix "${ROOT_DIR}/results/clean/protein/protein" \
        --study_type protein \
        --organism "${ORGANISM}" \
        "${MS_TIME_ARGS[@]}" \
        --sample-enrichment "${MS_ENRICHMENT}" \
        --source-dataset "${SOURCE_DATASET}" \
        --execution-mode "${EXECUTION_MODE}"

    run "${PYTHON_BIN}" "${ROOT_DIR}/etl/clean_to_timeseries.py" \
        --mode rna \
        --input "${ROOT_DIR}/results/rna/diffabundance/deseq2" \
        --idmap "${ROOT_DIR}/data/idmap/ensembl_to_uniprot.tsv" \
        --baseline T0 \
        --out_prefix "${ROOT_DIR}/results/clean/rna/rna" \
        --organism "${ORGANISM}" \
        --source-dataset "${SOURCE_DATASET}" \
        --execution-mode "${EXECUTION_MODE}"

    run "${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase4.py" -v
fi

# ── Phase 5: Upload to database and assemble study ────────────────────────────
if ! _skip_phase 5; then
    echo "=== PHASE 5: Upload to database ==="
    for _layer in protein rna; do
        run "${PYTHON_BIN}" "${ROOT_DIR}/etl/db_write.py" \
            --lfc_matrix  "${ROOT_DIR}/results/clean/${_layer}/${_layer}_logFC_matrix.csv" \
            --padj_matrix "${ROOT_DIR}/results/clean/${_layer}/${_layer}_padj_matrix.csv" \
            --layer_json  "${ROOT_DIR}/results/clean/${_layer}/${_layer}_layer.json" \
            --feature_metadata "${ROOT_DIR}/results/clean/${_layer}/${_layer}_feature_metadata.tsv" \
            --study_id    "${STUDY_ID}" \
            --layer       "${_layer}" \
            --organism    "${ORGANISM}" \
            --outdir      "${ROOT_DIR}/results/db_local"
    done

    run "${PYTHON_BIN}" "${ROOT_DIR}/apps/api/scripts/ingest_study.py" \
        --study_id    "${STUDY_ID}" \
        --protein-dir "${ROOT_DIR}/results/clean/protein" \
        --rna-dir     "${ROOT_DIR}/results/clean/rna" \
        --outdir      "${ROOT_DIR}/results/studies"

    run "${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase5.py" -v
fi

echo ""
echo "=== ALL PHASES COMPLETE for study ${STUDY_ID} ==="
