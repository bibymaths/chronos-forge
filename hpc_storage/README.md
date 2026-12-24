# chronos-forge — HPC Storage Framework

This directory defines the **production-grade results directory and storage workflow**
for the chronos-forge large-scale proteomics pipeline running on a university HPC cluster.

---

## Design Principles

| Principle | Rule |
|-----------|------|
| Raw data is immutable | `raw_archive/` is read-only after ingestion |
| Processing is ephemeral | `processing/` can be purged safely at any time |
| Results are curated | `results/` holds only finalized, versioned outputs |
| Metadata is first-class | `metadata/` tracks every dataset, analysis, and job |
| Provenance is mandatory | Every analysis directory contains `provenance.yaml` |
| Cleanup is safe by design | Cleanup scripts default to dry-run mode |
| Re-runs do not overwrite | New analysis IDs / pipeline versions create new subdirectories |

---

## Top-Level Directory Tree

```
hpc_storage/
├── raw_archive/          # Immutable raw input files (do NOT modify)
├── processing/           # Ephemeral scratch & active job material
│   ├── job_runs/         # Per-job working directories
│   ├── scratch/          # Temporary scratch space (purge-safe)
│   └── staging/          # Pre-ingest staging area
├── results/              # Finalized, user-facing outputs (versioned)
│   └── <project_id>/
│       └── <dataset_id>/
│           └── <analysis_id>/
│               └── <pipeline_version>/
│                   ├── qc/
│                   ├── summaries/
│                   ├── tables/
│                   ├── figures/
│                   ├── exports/
│                   ├── search/
│                   ├── quant/
│                   ├── reports/
│                   ├── provenance.yaml
│                   ├── run_manifest.json
│                   ├── checksums.sha256
│                   └── config_used.yaml
├── metadata/             # Registries, sample sheets, provenance tables
│   ├── dataset_registry.csv
│   ├── analysis_registry.csv
│   └── job_registry.csv
├── manifests/            # Machine-readable file inventories
├── logs/                 # All pipeline and scheduler logs
│   ├── scheduler/        # SLURM stdout/stderr files
│   └── pipeline/         # Nextflow / tool-level logs
├── configs/              # All parameter files used for runs
├── references/           # Reference FASTA, annotations, libraries
├── scripts/              # Utility scripts (setup, validation, cleanup)
└── docs/                 # SOPs, naming conventions, user guides
```

---

## Quick-Start

```bash
# 1. Create a new project structure
python scripts/create_project_structure.py \
    --project PROJECT001 \
    --dataset DATASET001 \
    --analysis ANALYSIS001 \
    --version v1.0.0 \
    --base-dir /path/to/hpc_storage

# 2. Register a dataset in the metadata registry
python scripts/register_dataset.py \
    --dataset-id DATASET001 \
    --project-id PROJECT001 \
    --sample-id HeLa_T0_rep1 \
    --condition T0 \
    --replicate 1 \
    --raw-file /path/to/raw_archive/PROJECT001/DATASET001/file.raw

# 3. After a pipeline run, generate a manifest + checksums
python scripts/generate_manifest.py \
    --analysis-dir results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

# 4. Validate that a results directory is compliant
python scripts/validate_results_tree.py \
    --results-root results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

# 5. Clean up processing scratch (dry-run by default)
python scripts/cleanup_processing.py --processing-dir processing/

# 6. Force cleanup (irreversible)
python scripts/cleanup_processing.py --processing-dir processing/ --force
```

---

## Directory Rationale

| Directory | Purpose | Lifecycle |
|-----------|---------|-----------|
| `raw_archive/` | Immutable input files, checksummed on ingest | Permanent |
| `processing/` | Active job files, scratch, staging | Ephemeral — purge freely |
| `results/` | Curated, versioned analysis outputs | Permanent |
| `metadata/` | Dataset/analysis/job registries (CSV/YAML) | Permanent |
| `manifests/` | Machine-readable file inventories | Permanent |
| `logs/` | Scheduler + pipeline logs, all job IDs | Permanent |
| `configs/` | Versioned parameter files for all runs | Permanent |
| `references/` | Reference genomes, FASTA, annotations | Permanent |
| `scripts/` | Setup, validation, indexing, cleanup tools | Permanent |
| `docs/` | SOPs, naming guides, onboarding docs | Permanent |

---

## Example Paths

**Project**: `PROJECT001` (an illustrative example: these names do not describe a real dataset)

```
# Two datasets from the same project:
results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0/
results/PROJECT001/DATASET002/ANALYSIS001/v1.0.0/

# Raw inputs:
raw_archive/PROJECT001/DATASET001/20240315_HeLa_T0_rep1.raw
raw_archive/PROJECT001/DATASET002/20240315_HeLa_T6h_rep1.raw

# Logs for ANALYSIS001 job:
logs/pipeline/PROJECT001/ANALYSIS001_20240315T143000_job12345.log
logs/scheduler/PROJECT001/ANALYSIS001_20240315T143000_job12345.out

# Config used:
configs/PROJECT001/DATASET001/ANALYSIS001_v1.0.0_config.yaml
```

---

## Further Reading

- [`docs/naming_conventions.md`](docs/naming_conventions.md) — ID naming rules
- [`docs/SOP_hpc_usage.md`](docs/SOP_hpc_usage.md) — HPC standard operating procedure
- [`scripts/README.md`](scripts/README.md) — Script usage reference
- [`metadata/`](metadata/) — Registry CSV templates
