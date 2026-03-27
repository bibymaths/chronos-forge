#!/usr/bin/env bash
set -euo pipefail

STUDY_ID=$1
LAYER_MS=$2      # "protein" or "phospho"
ORGANISM=${3:-"Homo sapiens"}

echo "=== PHASE 1: Fetch data ==="
python3 data/ms/fetch_sample.py
python3 data/rna/fetch_sample.py
python3 data/idmap/build_idmap.py
pytest tests/test_phase1.py -v --tb=short

echo "=== PHASE 2: Mass spec pipeline ==="
cd ms_pipeline
nextflow run main.nf -profile docker,test -resume
cd ..
nf-test test ms_pipeline/tests/ --profile docker,test
pytest tests/test_phase2_outputs.py -v

echo "=== PHASE 3: RNA-seq pipeline ==="
bash rna_pipeline/run_rnaseq.sh
python3 rna_pipeline/validate_rnaseq_output.py
bash rna_pipeline/run_diffabundance.sh
pytest tests/test_phase3.py -v

echo "=== PHASE 4: Clean to time series matrices ==="
python3 etl/clean_to_timeseries.py \
  --mode ms \
  --input results/ms/fold_changes.csv \
  --idmap data/idmap/uniprot_to_ensembl.tsv \
  --baseline T0 \
  --out_prefix results/clean/ms_${LAYER_MS} \
  --study_type ${LAYER_MS}

python3 etl/clean_to_timeseries.py \
  --mode rna \
  --input results/rna/diffabundance/deseq2 \
  --idmap data/idmap/ensembl_to_uniprot.tsv \
  --baseline T0 \
  --out_prefix results/clean/rna
pytest tests/test_phase4.py -v

echo "=== PHASE 5: Upload to database ==="
python3 etl/db_write.py \
  --lfc_matrix  results/clean/ms_${LAYER_MS}_logFC_matrix.csv \
  --padj_matrix results/clean/ms_${LAYER_MS}_padj_matrix.csv \
  --study_id    ${STUDY_ID} \
  --layer       ${LAYER_MS} \
  --organism    "${ORGANISM}"

python3 etl/db_write.py \
  --lfc_matrix  results/clean/rna_logFC_matrix.csv \
  --padj_matrix results/clean/rna_padj_matrix.csv \
  --study_id    ${STUDY_ID} \
  --layer       rna \
  --organism    "${ORGANISM}"
pytest tests/test_phase5.py -v

echo "=== ALL PHASES COMPLETE for study ${STUDY_ID} ==="
