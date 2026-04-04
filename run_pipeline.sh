#!/usr/bin/env bash
set -euo pipefail

# Determine the repository root based on the location of this script,
# so that all subsequent paths are robust to the caller's CWD.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="${SCRIPT_DIR}"
PYTHON_BIN="${PYTHON_BIN:-$(command -v python3)}"
cd "${ROOT_DIR}"

if [[ -z "${PYTHON_BIN}" ]]; then
  echo "Error: python3 is required but was not found in PATH." >&2
  exit 1
fi

if [[ $# -lt 2 ]]; then
  echo "Usage: $(basename "$0") STUDY_ID LAYER_MS [ORGANISM]" >&2
  echo "  LAYER_MS must be one of: protein, phospho" >&2
  exit 1
fi

STUDY_ID=$1
LAYER_MS=$2      # "protein" or "phospho"
ORGANISM=${3:-"Homo sapiens"}

case "${LAYER_MS}" in
  protein|phospho)
    ;;
  *)
    echo "Error: LAYER_MS must be 'protein' or 'phospho', got '${LAYER_MS}'." >&2
    exit 1
    ;;
esac

for cmd in nextflow nf-test; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "Error: required command '${cmd}' not found in PATH." >&2
    exit 1
  fi
done

echo "=== PHASE 1: Fetch data ==="
"${PYTHON_BIN}" "${ROOT_DIR}/data/ms/fetch_sample.py" --project-accession "${STUDY_ID}"
"${PYTHON_BIN}" "${ROOT_DIR}/data/rna/fetch_sample.py"
"${PYTHON_BIN}" "${ROOT_DIR}/data/idmap/build_idmap.py"
"${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase1.py" -v --tb=short

echo "=== PHASE 2: Mass spec pipeline ==="
(
  cd "${ROOT_DIR}/ms_pipeline"
  nextflow run main.nf -profile docker,test -resume
)
nf-test test "${ROOT_DIR}/ms_pipeline/tests/" --profile docker,test

echo "=== PHASE 3: RNA-seq pipeline ==="
bash "${ROOT_DIR}/rna_pipeline/run_rnaseq.sh"
"${PYTHON_BIN}" "${ROOT_DIR}/rna_pipeline/validate_rnaseq_output.py"
bash "${ROOT_DIR}/rna_pipeline/run_diffabundance.sh"
"${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase3.py" -v

echo "=== PHASE 4: Clean to time series matrices ==="
"${PYTHON_BIN}" "${ROOT_DIR}/etl/clean_to_timeseries.py" \
  --mode ms \
  --input "${ROOT_DIR}/results/ms/fold_changes.csv" \
  --idmap "${ROOT_DIR}/data/idmap/uniprot_to_ensembl.tsv" \
  --baseline T0 \
  --out_prefix "${ROOT_DIR}/results/clean/ms_${LAYER_MS}" \
  --study_type "${LAYER_MS}"

"${PYTHON_BIN}" "${ROOT_DIR}/etl/clean_to_timeseries.py" \
  --mode rna \
  --input "${ROOT_DIR}/results/rna/diffabundance/deseq2" \
  --idmap "${ROOT_DIR}/data/idmap/ensembl_to_uniprot.tsv" \
  --baseline T0 \
  --out_prefix "${ROOT_DIR}/results/clean/rna"
"${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase4.py" -v

echo "=== PHASE 5: Upload to database ==="
"${PYTHON_BIN}" "${ROOT_DIR}/etl/db_write.py" \
  --lfc_matrix  "${ROOT_DIR}/results/clean/ms_${LAYER_MS}_logFC_matrix.csv" \
  --padj_matrix "${ROOT_DIR}/results/clean/ms_${LAYER_MS}_padj_matrix.csv" \
  --study_id    "${STUDY_ID}" \
  --layer       "${LAYER_MS}" \
  --organism    "${ORGANISM}"

"${PYTHON_BIN}" "${ROOT_DIR}/etl/db_write.py" \
  --lfc_matrix  "${ROOT_DIR}/results/clean/rna_logFC_matrix.csv" \
  --padj_matrix "${ROOT_DIR}/results/clean/rna_padj_matrix.csv" \
  --study_id    "${STUDY_ID}" \
  --layer       rna \
  --organism    "${ORGANISM}"
"${PYTHON_BIN}" -m pytest "${ROOT_DIR}/tests/test_phase5.py" -v

echo "=== ALL PHASES COMPLETE for study ${STUDY_ID} ==="
