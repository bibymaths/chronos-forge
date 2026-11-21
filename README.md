# chronos-forge

Production-grade HPC proteomics pipeline integrating mass spectrometry
quantification and RNA-seq differential abundance into a unified time-series
database.

---

## Table of Contents

1. [Project overview](#1-project-overview)
2. [Repository structure](#2-repository-structure)
3. [Storage model and data lifecycle](#3-storage-model-and-data-lifecycle)
4. [Installation / environment setup](#4-installation--environment-setup)
5. [Command overview](#5-command-overview)
6. [Testing Before Dataset Curation](#6-testing-before-dataset-curation)
7. [Running pipelines](#7-running-pipelines)
8. [Orchestration scripts](#8-orchestration-scripts)
9. [Python utilities](#9-python-utilities)
10. [Results structure](#10-results-structure)
11. [Logs and debugging](#11-logs-and-debugging)
12. [Provenance and manifests](#12-provenance-and-manifests)
13. [Cleanup policy](#13-cleanup-policy)
14. [Common workflows](#14-common-workflows)
15. [Troubleshooting](#15-troubleshooting)

---

## 1. Project overview

chronos-forge processes large-scale proteomics time-course datasets in five phases:

| Phase | Component | What it does |
|-------|-----------|--------------|
| 1 | `data/` scripts | Fetch raw MS and RNA-seq data from public repositories |
| 2 | `ms_pipeline/` | Convert `.raw` → mzML, run MaxQuant, MSstats → fold-change matrix |
| 3 | `rna_pipeline/` | nf-core/rnaseq alignment, nf-core/differentialabundance DESeq2 |
| 4 | `etl/` | Harmonise MS and RNA fold-change matrices to time-series format |
| 5 | `apps/api/` | Ingest curated matrices into the ChronosForge database |

All runs are tracked in the `hpc_storage/` directory tree with provenance,
manifests, and checksums for every analysis.

---

## 2. Repository structure

```
chronos-forge/
├── run_pipeline.sh              # End-to-end orchestrator (Phases 1–5)
├── requirements.txt             # Python dependencies
│
├── data/
│   ├── ms/
│   │   └── fetch_sample.py      # Download MS data from PRIDE
│   ├── rna/
│   │   └── fetch_sample.py      # Download RNA-seq data
│   └── idmap/
│       └── build_idmap.py       # Build UniProt ↔ Ensembl ID map
│
├── ms_pipeline/                 # Phase 2 — Nextflow DSL2 MS pipeline
│   ├── main.nf
│   ├── nextflow.config
│   ├── conf/
│   │   ├── base.config
│   │   ├── docker.config
│   │   └── test.config
│   ├── modules/
│   │   ├── integrity.nf
│   │   ├── msconvert.nf
│   │   ├── maxquant.nf
│   │   ├── msstats.nf
│   │   └── mzqc_check.nf
│   ├── bin/
│   │   └── mzqc_check.py
│   └── tests/
│       └── test_ms_pipeline.nf.test
│
├── rna_pipeline/                # Phase 3 — RNA-seq wrappers
│   ├── run_rnaseq.sh
│   ├── run_diffabundance.sh
│   └── validate_rnaseq_output.py
│
├── etl/                         # Phase 4 — Time-series ETL
│   ├── clean_to_timeseries.py
│   └── db_write.py
│
├── apps/api/scripts/            # Phase 5 — Study ingestion
│   └── ingest_study.py
│
├── hpc_storage/                 # HPC directory framework
│   ├── raw_archive/
│   ├── processing/
│   ├── results/
│   ├── metadata/
│   ├── manifests/
│   ├── logs/
│   ├── configs/
│   ├── references/
│   ├── scripts/                 # Setup, validation, cleanup utilities
│   └── docs/
│
└── tests/                       # pytest test suite
    ├── test_phase1.py
    ├── test_phase3.py
    ├── test_phase4.py
    ├── test_phase5.py
    └── test_hpc_storage.py
```

---

## 3. Storage model and data lifecycle

```
raw_archive/   →   processing/   →   results/   →   database
   (ingest)       (active jobs)     (curated)      (Phase 5)
```

| Directory | Purpose | Lifecycle |
|-----------|---------|-----------|
| `raw_archive/` | Immutable input files; checksummed on ingest | **Permanent** |
| `processing/` | Active job scratch, staging, working dirs | **Ephemeral** — purge freely |
| `results/` | Curated, versioned analysis outputs | **Permanent** |
| `metadata/` | Dataset/analysis/job registries (CSV/YAML) | **Permanent** |
| `manifests/` | Machine-readable file inventories | **Permanent** |
| `logs/` | Scheduler + pipeline logs | **Permanent** |
| `configs/` | Versioned parameter files for all runs | **Permanent** |
| `references/` | Reference genomes, FASTA, annotations | **Permanent** |

Results use a 4-level path: `results/<PROJECT>/<DATASET>/<ANALYSIS>/<VERSION>/`

**Example paths:**
```
hpc_storage/raw_archive/PXD028735/DATASET001/20240315_HeLa_T0_rep1.raw
hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0/tables/fold_changes.csv
hpc_storage/logs/pipeline/PXD028735/ANALYSIS001_20240315T143000_job12345.log
hpc_storage/configs/PXD028735/DATASET001/ANALYSIS001_v1.0.0_config.yaml
```

---

## 4. Installation / environment setup

```bash
# Clone and enter repository
git clone https://github.com/bibymaths/chronos-forge.git
cd chronos-forge

# Install Python dependencies
pip install -r requirements.txt

# Verify Nextflow (≥ 23.10)
nextflow -version

# Verify nf-test (optional, for pipeline unit tests)
nf-test --version

# Set environment variables (add to ~/.bashrc or an env file)
export PROJECT_ROOT=/scratch/chronos-forge
export HPC_STORAGE=${PROJECT_ROOT}/hpc_storage
export RAW_DIR=${HPC_STORAGE}/raw_archive
export PROCESSING_DIR=${HPC_STORAGE}/processing
export RESULTS_DIR=${HPC_STORAGE}/results
export METADATA_DIR=${HPC_STORAGE}/metadata
export CONFIG_DIR=${HPC_STORAGE}/configs
export REFERENCES_DIR=${HPC_STORAGE}/references
export LOG_DIR=${HPC_STORAGE}/logs
```

---

## 5. Command overview

### Top-level orchestration

| Command | Description |
|---------|-------------|
| `bash run_pipeline.sh --help` | Show full usage |
| `bash run_pipeline.sh --study-id PXD028735 --layer protein --execution-mode real --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none` | Run all 5 phases on real data (see [§8](#run_pipelinesh) for the real-mode flags) |
| `bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run` | Dry-run all phases (default `--execution-mode synthetic`) |
| `bash run_pipeline.sh --study-id PXD028735 --layer protein --execution-mode real --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none --skip-phases 1,2` | Real run, skipping phases 1 and 2 |

### Nextflow pipelines

| Command | Description |
|---------|-------------|
| `nextflow run ms_pipeline/main.nf -profile docker,test` | MS pipeline test run |
| `nextflow run ms_pipeline/main.nf -profile docker --raw_dir ...` | MS pipeline full run |
| `bash rna_pipeline/run_rnaseq.sh` | RNA-seq alignment |
| `bash rna_pipeline/run_diffabundance.sh` | Differential abundance |
| `bash rna_pipeline/run_rnaseq.sh --dry-run` | Dry-run RNA-seq |

### HPC storage utilities

| Command | Description |
|---------|-------------|
| `python hpc_storage/scripts/create_project_structure.py --help` | Show usage |
| `python hpc_storage/scripts/validate_results_tree.py --results-root PATH` | Validate results |
| `python hpc_storage/scripts/generate_manifest.py --analysis-dir PATH` | Generate manifest |
| `python hpc_storage/scripts/cleanup_processing.py --processing-dir PATH` | Dry-run cleanup |
| `bash hpc_storage/scripts/cleanup_scratch.sh --processing-dir PATH` | Dry-run scratch purge |

### Python utilities

| Command | Description |
|---------|-------------|
| `python data/ms/fetch_sample.py --help` | MS data download |
| `python data/rna/fetch_sample.py --help` | RNA data download |
| `python data/idmap/build_idmap.py --help` | ID map construction |
| `python etl/clean_to_timeseries.py --help` | Phase 4 ETL |
| `python etl/db_write.py --help` | Phase 5 DB write |
| `python apps/api/scripts/ingest_study.py --help` | Phase 5 study ingestion |
| `python rna_pipeline/validate_rnaseq_output.py` | RNA-seq QC validation |

### Tests

| Command | Description |
|---------|-------------|
| `python -m pytest tests/ -v` | Run full test suite |
| `python -m pytest tests/test_phase1.py -v` | Phase 1 tests only |
| `python -m pytest tests/test_hpc_storage.py -v` | HPC storage tests |

---

## 6. Testing Before Dataset Curation

Run these checks **before processing any real dataset** to confirm that the
environment, directory structure, configuration, and pipelines are all working.

### 6.1 Environment checks

```bash
# Python version and dependencies
python3 --version                    # must be ≥ 3.9
python3 -m pip check                 # no broken dependencies
python3 -c "import pandas, yaml, pytest; print('OK')"

# Nextflow
nextflow -version                    # must be ≥ 23.10

# nf-test (pipeline unit testing)
nf-test --version

# Docker (for pipeline containers)
docker info
```

### 6.2 Directory structure validation

```bash
# Check that hpc_storage directory layout exists
ls hpc_storage/raw_archive hpc_storage/processing hpc_storage/results \
   hpc_storage/metadata hpc_storage/manifests hpc_storage/logs \
   hpc_storage/configs hpc_storage/references

# Create structure for a test project (dry-run first)
python hpc_storage/scripts/create_project_structure.py \
    --project  TEST001 \
    --dataset  DATASET001 \
    --analysis ANALYSIS001 \
    --version  v0.0.1 \
    --base-dir hpc_storage \
    --dry-run

# Create it for real
python hpc_storage/scripts/create_project_structure.py \
    --project  TEST001 \
    --dataset  DATASET001 \
    --analysis ANALYSIS001 \
    --version  v0.0.1 \
    --base-dir hpc_storage
```

### 6.3 Schema / config validation

```bash
# Validate a results directory structure
python hpc_storage/scripts/validate_results_tree.py \
    --results-root hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1

# Check Nextflow config syntax (no run)
nextflow config ms_pipeline/main.nf -profile docker

# View resolved test parameters
nextflow config ms_pipeline/main.nf -profile docker,test
```

### 6.4 Dry-run checks

```bash
# Dry-run the full pipeline orchestrator
bash run_pipeline.sh \
    --study-id TEST001 \
    --layer    protein \
    --dry-run

# Dry-run RNA-seq wrapper
bash rna_pipeline/run_rnaseq.sh --dry-run

# Dry-run differential abundance wrapper
bash rna_pipeline/run_diffabundance.sh --dry-run
```

### 6.5 Manifest / provenance validation

```bash
# Generate manifest for the test analysis (once created)
python hpc_storage/scripts/generate_manifest.py \
    --analysis-dir hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1

# Verify checksums
sha256sum --check \
    hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1/checksums.sha256

# Validate results tree compliance
python hpc_storage/scripts/validate_results_tree.py \
    --results-root hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1
```

### 6.6 Small synthetic / toy test run

```bash
# Phase 2 (MS pipeline) — test profile, toy data
cd ms_pipeline
nextflow run main.nf -profile docker,test
cd ..

# Phase 2 nf-test specs
nf-test test ms_pipeline/tests/ --profile docker,test

# Full unit test suite (all phases, synthetic fixtures, no real data)
python -m pytest tests/ -v --tb=short

# Individual phase tests
python -m pytest tests/test_phase1.py -v
python -m pytest tests/test_phase3.py -v
python -m pytest tests/test_phase4.py -v
python -m pytest tests/test_phase5.py -v
python -m pytest tests/test_hpc_storage.py -v
```

### 6.7 Inspect logs

```bash
# Nextflow engine log (in the directory where you ran nextflow)
cat .nextflow.log | tail -50

# Find and inspect a failed work directory
grep "FAILED" .nextflow.log
ls work/<hash>/
cat work/<hash>/.command.err

# Orchestration log from run_pipeline.sh
ls logs/
cat logs/run_pipeline_TEST001_*.log
```

### 6.8 Confirm outputs landed in correct directories

```bash
# After a test run, check expected output locations
ls hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1/
ls hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1/qc/
ls hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1/tables/
ls hpc_storage/results/TEST001/DATASET001/ANALYSIS001/v0.0.1/reports/

# Confirm no stray files in results root
find hpc_storage/results -maxdepth 1 -type f   # should be empty
```

### 6.9 Verify no temp files polluted results/

```bash
# Check for unexpected temp files
find hpc_storage/results/ -name "*.tmp" -o -name "work" -type d
find hpc_storage/results/ -name ".nextflow*"

# Confirm processing/ scratch is separate
ls hpc_storage/processing/scratch/
ls hpc_storage/processing/staging/
```

### 6.10 Final checklist before running real datasets

```
[ ] python -m pytest tests/ -v                                     passes
[ ] nextflow run ms_pipeline/main.nf -profile docker,test          passes
[ ] nf-test test ms_pipeline/tests/ --profile docker,test          passes
[ ] bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run  prints correctly
[ ] bash rna_pipeline/run_rnaseq.sh --dry-run                      prints correctly
[ ] bash rna_pipeline/run_diffabundance.sh --dry-run               prints correctly
[ ] python hpc_storage/scripts/create_project_structure.py --dry-run  prints correctly
[ ] python hpc_storage/scripts/validate_results_tree.py runs        passes
[ ] nextflow config ms_pipeline/main.nf -profile docker             no errors
[ ] docker info                                                     daemon is running
[ ] nextflow -version                                               ≥ 23.10
[ ] python3 -m pip check                                            no broken deps
[ ] hpc_storage/ directory tree exists                              confirmed
```

---

## 7. Running pipelines

### 7.1 MS pipeline (Phase 2)

```bash
export PROJECT_ROOT=/scratch/chronos-forge
export RAW_DIR=${PROJECT_ROOT}/hpc_storage/raw_archive/PXD028735/DATASET001
export REFERENCES_DIR=${PROJECT_ROOT}/hpc_storage/references
export CONFIG_DIR=${PROJECT_ROOT}/hpc_storage/configs/PXD028735/DATASET001
export RESULTS_DIR=${PROJECT_ROOT}/hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0

nextflow run ms_pipeline/main.nf \
    -profile docker \
    --raw_dir     "${RAW_DIR}" \
    --fasta       "${REFERENCES_DIR}/human_uniprot_2024.fasta" \
    --annotation  "${CONFIG_DIR}/annotation.csv" \
    --contrasts   "${CONFIG_DIR}/contrasts.csv" \
    --outdir      "${RESULTS_DIR}" \
    -with-report  "${RESULTS_DIR}/reports/nextflow_report.html" \
    -with-timeline "${RESULTS_DIR}/reports/nextflow_timeline.html" \
    -with-trace   "${RESULTS_DIR}/reports/nextflow_trace.tsv" \
    -resume
```

See [`ms_pipeline/README.md`](ms_pipeline/README.md) for full documentation.

### 7.2 RNA-seq pipeline (Phase 3)

```bash
# Step 1: Alignment + quantification
bash rna_pipeline/run_rnaseq.sh \
    --input   data/rna/samplesheet.csv \
    --outdir  results/rna/rnaseq

# Step 2: Validate outputs
python rna_pipeline/validate_rnaseq_output.py

# Step 3: Differential abundance
bash rna_pipeline/run_diffabundance.sh \
    --input     data/rna/samplesheet.csv \
    --matrix    results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv \
    --contrasts data/rna/contrasts.csv \
    --outdir    results/rna/diffabundance
```

See [`rna_pipeline/README.md`](rna_pipeline/README.md) for full documentation.

### 7.3 Nextflow resume behavior

All wrappers and direct invocations pass `-resume` by default.
Nextflow resumes from cache automatically on reruns of unchanged steps.
To force a full re-run, delete the `.nextflow/` cache or use a new `--outdir`.

### 7.4 SLURM / HPC cluster

Add a `slurm` profile to `ms_pipeline/nextflow.config`:
```groovy
profiles {
    slurm {
        process.executor = 'slurm'
        process.queue    = 'compute'
        process.memory   = '32 GB'
        process.cpus     = 8
        process.time     = '24h'
    }
}
```
Then run: `nextflow run ms_pipeline/main.nf -profile docker,slurm ...`

---

## 8. Orchestration scripts

### `run_pipeline.sh`

End-to-end orchestrator that runs all five phases sequentially for one study.

```bash
bash run_pipeline.sh --help
bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
bash run_pipeline.sh --study-id PXD028735 --layer protein --execution-mode real --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none
bash run_pipeline.sh --study-id PXD028735 --layer protein --execution-mode real --ms-time-unit hours --organism "Mus musculus" --ms-enrichment none
bash run_pipeline.sh --study-id PXD028735 --layer protein --execution-mode real --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none --skip-phases 1,2
```

The default `--execution-mode` is `synthetic`, so an unflagged run is recorded as
synthetic. **Real runs must pass `--execution-mode real` together with
`--ms-time-unit`, `--organism` and `--ms-enrichment none`**; the script exits with
an error before any phase if one is missing (Phase 4 needs them). `--ms-enrichment
none` is a curator assertion that the MS input for the protein layer is an
unenriched (global-proteome) acquisition: the protein and phospho layers must come
from separate acquisitions, and a protein roll-up of phospho-enriched evidence is not
global protein abundance.

| Argument | Required | Description |
|----------|----------|-------------|
| `--study-id ID` | Yes | PRIDE/GEO accession or internal study ID |
| `--layer protein` | Yes | MS quantification layer. `--layer phospho` is rejected: exit status 2 before any phase starts, because the MS pipeline has no validated site-level statistical route and protein statistics must never be stored as phospho |
| `--execution-mode synthetic\|real` | No | Provenance mode recorded in layer sidecars (default: `synthetic`; real runs must pass `real`) |
| `--organism "NAME"` | Real mode | Species; required with `--execution-mode real` (no default). Synthetic runs default to `Homo sapiens` |
| `--ms-time-unit minutes\|hours\|days` | Real mode | Unit of the MS timepoint labels (e.g. `T60`); required for Phase 4 when `--execution-mode real` |
| `--ms-enrichment none\|phospho\|unknown` | Real mode | Enrichment of the MS acquisition feeding the protein layer (default `unknown`), passed to the ETL as `--sample-enrichment`. Real runs require `none` |
| `--source-dataset NAME` | No | Source dataset label recorded in sidecars (default: the study id) |
| `--dry-run` | No | Print commands without executing |
| `--skip-phases LIST` | No | Comma-separated phases to skip, e.g. `1,3` |

Writes orchestration log to `logs/run_pipeline_<STUDY_ID>_<TIMESTAMP>.log`.

### `rna_pipeline/run_rnaseq.sh`

Wrapper for nf-core/rnaseq. See [§7.2](#72-rna-seq-pipeline-phase-3) and
[`rna_pipeline/README.md`](rna_pipeline/README.md).

### `rna_pipeline/run_diffabundance.sh`

Wrapper for nf-core/differentialabundance. See [§7.2](#72-rna-seq-pipeline-phase-3) and
[`rna_pipeline/README.md`](rna_pipeline/README.md).

### `hpc_storage/scripts/cleanup_scratch.sh`

Purge `processing/scratch/` and `processing/staging/`.
See [`hpc_storage/scripts/README.md`](hpc_storage/scripts/README.md).

---

## 9. Python utilities

### Data fetching (Phase 1)

```bash
# Fetch MS data from PRIDE
python data/ms/fetch_sample.py --project-accession PXD028735

# Fetch RNA-seq data
python data/rna/fetch_sample.py

# Build UniProt ↔ Ensembl ID map
python data/idmap/build_idmap.py
```

### ETL — Time-series matrices (Phase 4)

Each run writes a validated layer bundle: `<out_prefix>_logFC_matrix.csv`,
`<out_prefix>_padj_matrix.csv`, `<out_prefix>_feature_metadata.tsv` and
`<out_prefix>_layer.json` (study schema 2.0, see below).

```bash
# Protein layer (MSstats protein-level output)
python etl/clean_to_timeseries.py \
    --mode       ms \
    --input      results/ms/fold_changes.csv \
    --baseline   T0 \
    --out_prefix results/clean/protein/protein \
    --study_type protein \
    --time-unit  minutes \
    --organism   "Homo sapiens" \
    --sample-enrichment none \
    --source-dataset PXD028735 \
    --execution-mode real

# RNA layer (DESeq2 contrasts; Ensembl gene IDs are the primary feature_id,
# the UniProt/symbol crosswalk goes to feature_metadata.tsv)
python etl/clean_to_timeseries.py \
    --mode       rna \
    --input      results/rna/diffabundance/deseq2 \
    --idmap      data/idmap/ensembl_to_uniprot.tsv \
    --baseline   T0 \
    --out_prefix results/clean/rna/rna \
    --time-unit  hours \
    --organism   "Homo sapiens" \
    --source-dataset GSE150318 \
    --execution-mode real
```

| Argument | Required | Description |
|----------|----------|-------------|
| `--mode ms\|rna\|phospho_site` | Yes | Data modality. `phospho_site` reads MSstatsPTM `groupComparisonPTM` output (unvalidated route, see below) |
| `--input PATH` | Yes | Input file or directory |
| `--out_prefix PATH` | Yes | Output file prefix |
| `--idmap PATH` | RNA only | Ensembl/UniProt/symbol crosswalk TSV. Accepted but ignored (with a warning) for `ms` |
| `--baseline LABEL` | No (default `T0`) | Baseline timepoint label |
| `--study_type protein\|phospho` | No (default `protein`) | MS only; `phospho` is rejected for protein-level MSstats output |
| `--organism NAME` | Real mode | Recorded in `layer.json`; required with `--execution-mode real` (no default), synthetic default `Homo sapiens` |
| `--time-unit minutes\|hours\|days\|unknown` | No (default `unknown`) | Unit of the timepoint labels; never inferred |
| `--source-dataset NAME` | No (default `SYNTHETIC`) | Source dataset label; `SYNTHETIC` (any case) is rejected as a placeholder in real mode |
| `--execution-mode synthetic\|real` | No (default `synthetic`) | Provenance mode; synthetic/stub output is never validated data |
| `--estimand unadjusted\|protein_adjusted` | `phospho_site` only | Which MSstatsPTM model the input holds |
| `--lfc-shrinkage VALUE` | No (default `unknown`) | RNA only: `none\|apeglm\|ashr\|normal\|unknown` |
| `--sample-enrichment none\|phospho\|unknown` | No (default `unknown`) | `ms`/`phospho_site` only: enrichment of the MS acquisition, recorded as `provenance.sample_enrichment`. A real-mode protein layer is rejected unless it is `none` |

Baseline columns (`logFC=0`, `padj=1`) are derived placeholders recorded as
such in `layer.json`, not differential tests. Missing values stay NaN.

Input contrasts are checked before anything is written: a measured contrast at the
baseline timepoint (e.g. `TNF_T0 vs CTRL_T0`), a label without a contrast separator,
a reference other than `--baseline`, differing condition prefixes
(`TNF_T60 vs CTRL_T0`), or two labels for the same physical time (`T60` and `T60m`)
raise an error. A layer with no surviving rows is an error; timepoints whose rows were
all excluded are listed in `provenance.dropped_timepoints`. In real mode, RNA
`feature_id`s must be Ensembl gene IDs (optionally versioned, `ENSG….N`; the version
is stripped only for the crosswalk lookup, and `provenance.versioned_gene_ids` counts
them).

Phospho (`phospho_site`) feature metadata has `mapping_status =
site_assigned_unfiltered_localization`: sites are MaxQuant best-localization
assignments and **no localization-probability filter is applied**. Site strings that
cannot be keyed, or several source strings that canonicalize to the same site key, are
rejected (never merged) and written one row per input row to
`<out_prefix>_rejected_features.tsv` (`source_site_id`, `Label`, `reason`).

### Database write (Phase 5)

```bash
python etl/db_write.py \
    --lfc_matrix  results/clean/protein/protein_logFC_matrix.csv \
    --padj_matrix results/clean/protein/protein_padj_matrix.csv \
    --study_id    PXD028735 \
    --layer       protein \
    --organism    "Homo sapiens"
```

`--layer_json` and `--feature_metadata` default to the siblings of `--lfc_matrix`;
`--layer` must equal the `layer_id` in `layer.json`.
Set `API_BASE_URL` and `API_TOKEN` environment variables to upload to the API
(HTTP body `schema_version: "2.0"`, NaN sent as `null`); without them the script
writes a local layer directory under `--outdir` (default: `studies/`) containing
`layer.json` and `feature_metadata.tsv` (no `meta.json`).

### Study ingestion (Phase 5)

```bash
python apps/api/scripts/ingest_study.py \
    --study_id    TNF_timecourse \
    --protein-dir results/clean/protein \
    --rna-dir     results/clean/rna \
    --outdir      studies
```

Each `--protein-dir` / `--phospho-dir` / `--rna-dir` must contain exactly one ETL
bundle (the four files above) whose `layer_id` matches the flag. At least one layer
is required. The assembler refuses to write into an existing study directory.
`--no-combined` skips the combined view, which is a **non-integrated block-diagonal
union** (`protein:`/`phospho:`/`rna:` prefixed rows and columns, NaN kept), not
biological integration. `--ms_dir` is removed and exits with status 2.

### Migration to study schema 2.0

The study assembler now has three distinct layers: `protein`, `phospho`
(phosphosite) and `rna`, each with its own `layer.json` and `feature_metadata.tsv`.
Breaking changes:

1. `--ms_dir` / `prepare_study_dir(ms_dir=...)` is a hard error
   (`LegacyLayerError`, CLI exit 2). Use `--protein-dir` (and `--phospho-dir`).
2. Study layout is v2: `protein/`, `phospho/`, `rna/` directories (not `ms/`),
   `study.json` carries schema 2.0 and labels the combined view non-integrated.
3. RNA `feature_id` is the Ensembl gene ID. UniProt/symbol are crosswalk columns in
   `feature_metadata.tsv`; there is no legacy UniProt-keyed RNA mode.
4. `etl/db_write.py` writes `layer.json` + `feature_metadata.tsv` and no longer
   writes `meta.json`.
5. The HTTP body sent by `db_write.py` is schema 2.0.
6. `run_pipeline.sh --layer phospho` exits with status 2: the MS pipeline's
   default route is protein-level and must never be stored as phospho.
7. `run_pipeline.sh` defaults to `--execution-mode synthetic`; real runs must pass
   `--execution-mode real --ms-time-unit … --organism … --ms-enrichment none`.
8. The legacy converter requires `--organism` (no default).

Scientific status, stated plainly:

- Phospho layers are `not_validated`. The optional MSstatsPTM route
  (`--phospho_route msstatsptm`, see [`ms_pipeline/README.md`](ms_pipeline/README.md))
  is a stub-tested scaffold, not a validated pipeline: R was only syntax-checked,
  it was written against the MSstatsPTM 2.14.0 manual while the container is pinned
  to 2.12.0, and it has never run on real data.
- Synthetic/stub outputs are marked `synthetic` and are not experimental results.
- The combined view is a non-integrated block-diagonal union. `integration.status =
  compatible` is refused when any layer is synthetic, has `time_unit=unknown`, or the
  layers differ in organism, time unit or execution mode.
- Protein and phospho layers must come from **separate acquisitions**: a protein
  roll-up of phospho-enriched evidence is not global protein abundance. The protein
  layer records `provenance.sample_enrichment`, and a real-mode protein layer is
  rejected unless it is `none`.
- Phospho sites are MaxQuant best-localization assignments with no
  localization-probability filter (`mapping_status =
  site_assigned_unfiltered_localization`). The assembler copies the phospho ETL's
  `*_rejected_features.tsv` into `<study>/phospho/rejected_features.tsv`.

Legacy v1 studies (`ms/` + `rna/`, unversioned `study.json`) stay on disk
unchanged and are readable via `apps.api.contracts.legacy.read_v1_study`. To get a
v2 copy, write a **new** study directory with the converter:

```bash
python -m apps.api.contracts.legacy \
    --src    studies/OLD_STUDY \
    --outdir studies_v2 \
    --assert-protein-level \
    --note   "converted from v1; ms asserted protein-level by curator" \
    --organism "Homo sapiens"
```

`ms` becomes `protein` only with `--assert-protein-level`; a `phospho` layer is
never created. v1 `rna` is converted only if its IDs are Ensembl (UniProt-keyed v1
RNA is rejected). `--organism` is required (v1 recorded none). The time unit is
resolved from the timepoint labels when they carry one (`T6h` → `hours`); bare labels
such as `T60` give `time_unit=unknown`. Converted layers get
`execution_mode=synthetic`, `scientific_validation=not_validated` and record
`derived_from` (the resolved absolute source path and SHA-256 hashes of the source
files).

### HPC storage scripts

See [`hpc_storage/scripts/README.md`](hpc_storage/scripts/README.md) for full documentation of:
- `create_project_structure.py`
- `register_dataset.py`
- `validate_results_tree.py`
- `generate_manifest.py`
- `collect_provenance.py`
- `cleanup_processing.py`
- `cleanup_scratch.sh`

---

## 10. Results structure

Every analysis writes outputs under:
```
hpc_storage/results/<PROJECT_ID>/<DATASET_ID>/<ANALYSIS_ID>/<VERSION>/
├── qc/                   # Quality control reports and metrics
├── summaries/            # High-level summary tables
├── tables/               # Per-contrast fold-change tables (CSV/TSV)
├── figures/              # Publication-quality figures
├── exports/              # Downstream-ready exports
├── search/               # Search engine output (MaxQuant combined/txt/)
├── quant/                # Quantification intermediates
├── reports/              # Nextflow HTML report, timeline, trace
├── provenance.yaml       # Run provenance metadata
├── run_manifest.json     # File inventory with SHA-256 hashes
├── checksums.sha256      # sha256sum-format checksum file
└── config_used.yaml      # Parameters used for this run
```

After a run:
```bash
# Generate manifest
python hpc_storage/scripts/generate_manifest.py \
    --analysis-dir "${RESULTS_DIR}"

# Verify checksums
sha256sum --check "${RESULTS_DIR}/checksums.sha256"

# Validate compliance
python hpc_storage/scripts/validate_results_tree.py \
    --results-root "${RESULTS_DIR}"
```

---

## 11. Logs and debugging

| Location | Content |
|----------|---------|
| `.nextflow.log` | Nextflow engine log (in launch directory) |
| `work/<hash>/.command.log` | Per-process stdout |
| `work/<hash>/.command.err` | Per-process stderr |
| `work/<hash>/.command.run` | Exact shell script executed |
| `results/…/reports/` | HTML report, timeline, trace (if `-with-*` flags used) |
| `logs/run_pipeline_*.log` | Orchestration log from `run_pipeline.sh` |
| `hpc_storage/logs/pipeline/` | Long-term pipeline logs |
| `hpc_storage/logs/scheduler/` | SLURM stdout/stderr |

**Inspect a failed Nextflow process:**
```bash
# Find work hash in the log
grep "FAILED\|Error\|Caused by" .nextflow.log | tail -20

# Inspect process directory
ls -la work/<ab>/<cdefghij.../
cat work/<ab>/<hash>/.command.err
cat work/<ab>/<hash>/.command.log

# Re-run just the failed step
nextflow run ms_pipeline/main.nf -profile docker -resume [same params]
```

**Inspect Python script failures:**
```bash
# Run with verbose output
python -m pytest tests/ -v --tb=long

# Check a specific test
python -m pytest tests/test_phase4.py::test_ms_matrix_shape -v --tb=short
```

---

## 12. Provenance and manifests

Every versioned analysis directory must contain:

| File | Content |
|------|---------|
| `provenance.yaml` | Pipeline version, run date, input file hashes, operator |
| `run_manifest.json` | All output files with SHA-256 hashes |
| `checksums.sha256` | sha256sum-format file for standard verification |
| `config_used.yaml` | Copy of all parameter values used for the run |

Generate and verify after every run:
```bash
# Generate
python hpc_storage/scripts/generate_manifest.py --analysis-dir "${RESULTS_DIR}"

# Verify
sha256sum --check "${RESULTS_DIR}/checksums.sha256"

# Collect all provenance for a project
python hpc_storage/scripts/collect_provenance.py \
    --project-dir "${RESULTS_DIR%/*/*/*/*}" \
    --output      "${RESULTS_DIR%/*/*/*/*}/project_index.json"
```

Dataset registration:
```bash
python hpc_storage/scripts/register_dataset.py \
    --dataset-id  DATASET001 \
    --project-id  PXD028735 \
    --sample-id   HeLa_T0_rep1 \
    --condition   T0 \
    --replicate   1 \
    --raw-file    "${RAW_DIR}/20240315_HeLa_T0_rep1.raw" \
    --base-dir    hpc_storage
```

---

## 13. Cleanup policy

| Target | Script | Safety |
|--------|--------|--------|
| `processing/job_runs/` jobs older than N days | `cleanup_processing.py --days N` | Dry-run default; `PROTECTED` sentinel respected |
| `processing/scratch/` and `processing/staging/` | `cleanup_scratch.sh` | Dry-run default; `PROTECTED` sentinel respected |
| Nextflow `work/` cache | `rm -rf work/` | Only after confirming results are published |

```bash
# Dry-run cleanup of processing dir (list what would be removed)
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 14

# Execute cleanup
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 14 --force

# Dry-run scratch purge
bash hpc_storage/scripts/cleanup_scratch.sh \
    --processing-dir hpc_storage/processing

# Execute scratch purge
bash hpc_storage/scripts/cleanup_scratch.sh \
    --processing-dir hpc_storage/processing --force
```

**Never delete:**
- `raw_archive/` — immutable input data
- `results/` — curated outputs
- `metadata/` — dataset and analysis registries

---

## 14. Common workflows

### Validate setup
```bash
python -m pytest tests/ -v
bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
nextflow config ms_pipeline/main.nf -profile docker,test
```

### Run a toy test
```bash
cd ms_pipeline && nextflow run main.nf -profile docker,test && cd ..
nf-test test ms_pipeline/tests/ --profile docker,test
```

### Stage one dataset
```bash
# 1. Create directory structure
python hpc_storage/scripts/create_project_structure.py \
    --project PXD028735 --dataset DATASET001 \
    --analysis ANALYSIS001 --version v1.0.0 \
    --base-dir hpc_storage

# 2. Register each sample
python hpc_storage/scripts/register_dataset.py \
    --dataset-id DATASET001 --project-id PXD028735 \
    --sample-id HeLa_T0_rep1 --condition T0 --replicate 1 \
    --raw-file hpc_storage/raw_archive/PXD028735/DATASET001/file.raw \
    --base-dir hpc_storage

# 3. Fetch raw data
python data/ms/fetch_sample.py --project-accession PXD028735
python data/rna/fetch_sample.py
python data/idmap/build_idmap.py
```

### Run one dataset analysis
```bash
# --ms-enrichment none asserts the MS input is an unenriched (global-proteome) acquisition
bash run_pipeline.sh \
    --study-id PXD028735 \
    --layer    protein \
    --execution-mode real \
    --ms-time-unit minutes \
    --organism "Homo sapiens" \
    --ms-enrichment none
```

### Validate outputs
```bash
python hpc_storage/scripts/generate_manifest.py \
    --analysis-dir hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0
sha256sum --check \
    hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0/checksums.sha256
python hpc_storage/scripts/validate_results_tree.py \
    --results-root hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0
```

### Rerun with a new pipeline version
```bash
# Create new versioned directory
python hpc_storage/scripts/create_project_structure.py \
    --project PXD028735 --dataset DATASET001 \
    --analysis ANALYSIS001 --version v1.1.0 \
    --base-dir hpc_storage

# Re-run pipeline pointing to new outdir
nextflow run ms_pipeline/main.nf \
    -profile docker \
    --raw_dir    hpc_storage/raw_archive/PXD028735/DATASET001 \
    --fasta      hpc_storage/references/human_uniprot_2024.fasta \
    --annotation hpc_storage/configs/PXD028735/DATASET001/annotation.csv \
    --contrasts  hpc_storage/configs/PXD028735/DATASET001/contrasts.csv \
    --outdir     hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.1.0
```

### Clean temporary processing files safely
```bash
# Step 1: Verify results are published
python hpc_storage/scripts/validate_results_tree.py \
    --results-root hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0

# Step 2: Dry-run cleanup
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 7

# Step 3: Execute cleanup (only after confirming dry-run output)
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 7 --force

# Step 4: Clean Nextflow work/ cache (only if results are confirmed correct)
rm -rf work/
```

---

## 15. Troubleshooting

### Nextflow: "No .raw files found in directory"
```
Error executing process 'MSCONVERT'
No .raw files found in directory: ...
```
Check that `--raw_dir` points to a directory containing `.raw` files:
```bash
ls "${RAW_DIR}"/*.raw
```

### Nextflow: process fails with OOM
Increase memory in `ms_pipeline/conf/base.config` or pass:
```bash
nextflow run ms_pipeline/main.nf ... --max_memory 64.GB
```

### RNA-seq QC validation fails
```
ERROR: sample X failed mapping rate check (got 45 %)
```
Inspect MultiQC stats and confirm the samplesheet FASTQ paths are correct:
```bash
cat results/rna/rnaseq_qc_pass.json
cat data/rna/samplesheet.csv
```

### `validate_results_tree.py` exits non-zero
The results directory is missing mandatory files. Run `generate_manifest.py`
and ensure the pipeline completed without errors:
```bash
python hpc_storage/scripts/generate_manifest.py \
    --analysis-dir "${RESULTS_DIR}"
python hpc_storage/scripts/validate_results_tree.py \
    --results-root "${RESULTS_DIR}"
```

### pytest failures
```bash
python -m pytest tests/ -v --tb=long 2>&1 | head -80
```
Check that all dependencies are installed:
```bash
pip install -r requirements.txt
python -m pip check
```

### Docker not available
If Docker is not installed, build a Singularity/Apptainer image or use conda:
```bash
# Enable conda profile (requires adding conda profile to nextflow.config)
nextflow run ms_pipeline/main.nf -profile conda ...
```

### `run_pipeline.sh` fails at Phase N
Use `--skip-phases` to bypass already-completed phases:
```bash
bash run_pipeline.sh --study-id PXD028735 --layer protein --execution-mode real --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none --skip-phases 1,2,3
```

---

## Further reading

- [`hpc_storage/README.md`](hpc_storage/README.md) — HPC storage framework
- [`hpc_storage/scripts/README.md`](hpc_storage/scripts/README.md) — All utility scripts
- [`ms_pipeline/README.md`](ms_pipeline/README.md) — Mass spec pipeline
- [`rna_pipeline/README.md`](rna_pipeline/README.md) — RNA-seq pipeline
- [`hpc_storage/docs/naming_conventions.md`](hpc_storage/docs/naming_conventions.md) — ID naming rules
- [`hpc_storage/docs/SOP_hpc_usage.md`](hpc_storage/docs/SOP_hpc_usage.md) — HPC SOP
- [`ChronosForge_Curation_Reference.md`](ChronosForge_Curation_Reference.md) — Curation reference