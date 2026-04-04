# scripts/

Utility scripts for setting up, validating, indexing, and maintaining the HPC
storage framework.  All Python scripts use `argparse` and `pathlib`.  Cleanup
scripts default to **dry-run mode** — pass `--force` to apply changes.

---

## Script Index

| Script | Language | Role |
|--------|----------|------|
| `create_project_structure.py` | Python | Create the full directory tree for a new project/dataset/analysis |
| `register_dataset.py` | Python | Append a new dataset row to `metadata/dataset_registry.csv` |
| `validate_results_tree.py` | Python | Check a results directory for compliance (mandatory files, naming) |
| `generate_manifest.py` | Python | Compute SHA-256 checksums and write `run_manifest.json` |
| `collect_provenance.py` | Python | Aggregate all `provenance.yaml` files into a project-level index |
| `cleanup_processing.py` | Python | Remove completed job directories from `processing/` (dry-run default) |
| `cleanup_scratch.sh` | Bash | Purge `processing/scratch/` and `processing/staging/` (dry-run default) |

---

## `create_project_structure.py`

### Purpose
Create the full HPC storage directory tree for a new project, dataset, and analysis.
Generates placeholder `provenance.yaml`, `run_manifest.json`, `checksums.sha256`,
and `config_used.yaml` templates under `results/<PROJECT>/<DATASET>/<ANALYSIS>/<VERSION>/`.

### Inputs
- `--project` — project ID (e.g. `PROJECT001`)
- `--dataset` — dataset ID (e.g. `DATASET001`)
- `--analysis` — analysis ID (e.g. `ANALYSIS001`)
- `--version` — pipeline version (e.g. `v1.0.0`)
- `--base-dir` — path to the `hpc_storage/` root

### Outputs
Full directory tree rooted at `<base-dir>/results/<PROJECT>/<DATASET>/<ANALYSIS>/<VERSION>/`
plus top-level directories (`raw_archive/`, `processing/`, `metadata/`, etc.) if missing.

### Usage
```bash
python hpc_storage/scripts/create_project_structure.py \
    --project  PROJECT001 \
    --dataset  DATASET001 \
    --analysis ANALYSIS001 \
    --version  v1.0.0 \
    --base-dir /path/to/hpc_storage
```

### Required arguments
- `--project PROJECT_ID`
- `--dataset DATASET_ID`
- `--analysis ANALYSIS_ID`
- `--version vMAJOR.MINOR.PATCH`
- `--base-dir PATH`

### Optional arguments
- `--dry-run` — print what would be created without touching disk
- `--force` — create even if directories already exist

### Example
```bash
export HPC_STORAGE=/scratch/hpc_storage
python hpc_storage/scripts/create_project_structure.py \
    --project  PXD028735 \
    --dataset  DATASET001 \
    --analysis ANALYSIS001 \
    --version  v1.0.0 \
    --base-dir "${HPC_STORAGE}"
```

### Test run
```bash
python hpc_storage/scripts/create_project_structure.py \
    --project  TEST001 \
    --dataset  DATASET001 \
    --analysis ANALYSIS001 \
    --version  v0.0.1 \
    --base-dir /tmp/hpc_test \
    --dry-run
```

### Logs
Prints created paths to stdout. No log file written.

### Notes
- IDs must match `^[A-Z][A-Z0-9_]{2,31}$`.
- Version must match `^v\d+\.\d+\.\d+$`.
- Use `--force` to re-create a directory tree that already exists.

---

## `register_dataset.py`

### Purpose
Append a new sample row to `metadata/dataset_registry.csv`.
Used to track every raw file that enters the system.

### Inputs
- `--dataset-id` — dataset identifier
- `--project-id` — project identifier
- `--sample-id` — sample name
- `--condition` — experimental condition (e.g. `T0`)
- `--replicate` — replicate number
- `--raw-file` — absolute path to the raw file in `raw_archive/`

### Outputs
One new row appended to `<base-dir>/metadata/dataset_registry.csv`.

### Usage
```bash
python hpc_storage/scripts/register_dataset.py \
    --dataset-id  DATASET001 \
    --project-id  PROJECT001 \
    --sample-id   HeLa_T0_rep1 \
    --condition   T0 \
    --replicate   1 \
    --raw-file    /scratch/hpc_storage/raw_archive/PROJECT001/DATASET001/file.raw \
    --base-dir    /scratch/hpc_storage
```

### Required arguments
- `--dataset-id DATASET_ID`
- `--project-id PROJECT_ID`
- `--sample-id SAMPLE_ID`
- `--condition CONDITION`
- `--replicate INT`
- `--raw-file PATH`

### Optional arguments
- `--base-dir PATH` — hpc_storage root (default: current directory)

### Example
```bash
export HPC_STORAGE=/scratch/hpc_storage
python hpc_storage/scripts/register_dataset.py \
    --dataset-id  DATASET001 \
    --project-id  PXD028735 \
    --sample-id   HeLa_T0_rep1 \
    --condition   T0 \
    --replicate   1 \
    --raw-file    "${HPC_STORAGE}/raw_archive/PXD028735/DATASET001/20240315_HeLa_T0_rep1.raw" \
    --base-dir    "${HPC_STORAGE}"
```

### Test run
```bash
python hpc_storage/scripts/register_dataset.py --help
```

### Logs
Prints confirmation to stdout. No log file written.

### Notes
- Creates `metadata/dataset_registry.csv` with a header row if it does not exist.
- Safe to run multiple times; duplicate rows are not checked — use caution.

---

## `validate_results_tree.py`

### Purpose
Check that a versioned results directory contains all mandatory files and
that IDs in the path conform to naming conventions.

### Inputs
- `--results-root PATH` — path to the versioned results directory
  (e.g. `results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0`)

### Outputs
Prints PASS / FAIL per check to stdout. Exits non-zero on any failure.

### Usage
```bash
python hpc_storage/scripts/validate_results_tree.py \
    --results-root hpc_storage/results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0
```

### Required arguments
- `--results-root PATH`

### Optional arguments
- `--strict` — treat warnings as errors

### Example
```bash
export RESULTS_DIR=/scratch/hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0
python hpc_storage/scripts/validate_results_tree.py \
    --results-root "${RESULTS_DIR}"
```

### Test run
```bash
python -m pytest tests/test_hpc_storage.py -v -k validate
```

### Logs
Validation summary printed to stdout. No log file written.

### Notes
- Mandatory files checked: `provenance.yaml`, `run_manifest.json`, `checksums.sha256`, `config_used.yaml`.
- Subdirectories checked: `qc/`, `summaries/`, `tables/`, `figures/`, `exports/`.

---

## `generate_manifest.py`

### Purpose
Recursively compute SHA-256 checksums for all files under an analysis directory
and write a `run_manifest.json` summary.

### Inputs
- `--analysis-dir PATH` — versioned analysis results directory

### Outputs
| Path | Description |
|------|-------------|
| `<analysis-dir>/run_manifest.json` | JSON manifest with file paths and SHA-256 hashes |
| `<analysis-dir>/checksums.sha256` | Standard sha256sum-format checksum file |

### Usage
```bash
python hpc_storage/scripts/generate_manifest.py \
    --analysis-dir hpc_storage/results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0
```

### Required arguments
- `--analysis-dir PATH`

### Optional arguments
- `--exclude GLOB` — glob pattern to exclude (repeatable)

### Example
```bash
export RESULTS_DIR=/scratch/hpc_storage/results/PXD028735/DATASET001/ANALYSIS001/v1.0.0
python hpc_storage/scripts/generate_manifest.py \
    --analysis-dir "${RESULTS_DIR}"
# Verify checksums
sha256sum --check "${RESULTS_DIR}/checksums.sha256"
```

### Test run
```bash
python hpc_storage/scripts/generate_manifest.py --help
```

### Logs
Prints file count and manifest path to stdout.

### Notes
- Run this after every pipeline run before archiving results.
- The manifest is required for `validate_results_tree.py` to pass.

---

## `collect_provenance.py`

### Purpose
Aggregate all `provenance.yaml` files across a project's results tree
into a single JSON index file for auditing and querying.

### Inputs
- `--project-dir PATH` — top-level project directory under `results/`

### Outputs
| Path | Description |
|------|-------------|
| `--output PATH` | JSON index of all provenance records (default: `<project-dir>/project_index.json`) |

### Usage
```bash
python hpc_storage/scripts/collect_provenance.py \
    --project-dir hpc_storage/results/PROJECT001 \
    --output      hpc_storage/results/PROJECT001/project_index.json
```

### Required arguments
- `--project-dir PATH`

### Optional arguments
- `--output PATH` — output JSON path (default: `<project-dir>/project_index.json`)

### Example
```bash
export HPC_STORAGE=/scratch/hpc_storage
python hpc_storage/scripts/collect_provenance.py \
    --project-dir "${HPC_STORAGE}/results/PXD028735" \
    --output      "${HPC_STORAGE}/results/PXD028735/project_index.json"
```

### Test run
```bash
python hpc_storage/scripts/collect_provenance.py --help
```

### Logs
Prints count of provenance files found to stdout.

### Notes
- Useful for auditing all analyses run within a project.
- Index is a JSON array; each entry contains fields from `provenance.yaml`.

---

## `cleanup_processing.py`

### Purpose
Remove completed job directories from `processing/job_runs/` that are older
than a specified number of days.  Protects `results/` and `metadata/`.
**Defaults to dry-run mode.**

### Inputs
- `--processing-dir PATH` — path to `processing/` directory
- `--days INT` — minimum age in days before deletion (default: `7`)

### Outputs
Prints deleted / would-delete paths to stdout. No files written.

### Usage
```bash
# Dry-run (default)
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 7

# Force delete
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 7 --force
```

### Required arguments
- `--processing-dir PATH`

### Optional arguments
- `--days INT` — age threshold (default: `7`)
- `--include-scratch` — also purge `scratch/` and `staging/` subdirectories
- `--force` — perform actual deletion (default: dry-run)

### Example
```bash
export HPC_STORAGE=/scratch/hpc_storage
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir "${HPC_STORAGE}/processing" \
    --days 14
# If output looks correct, add --force to execute
```

### Test run
```bash
python hpc_storage/scripts/cleanup_processing.py \
    --processing-dir hpc_storage/processing --days 0
```

### Logs
Deleted/skipped counts printed to stdout. No log file written.

### Notes
- A directory containing a file named `PROTECTED` will never be deleted.
- Safety check: refuses to delete anything outside `--processing-dir`.
- `results/` and `metadata/` are **never** touched regardless of arguments.

---

## `cleanup_scratch.sh`

### Purpose
Purge contents of `processing/scratch/` and `processing/staging/`.
**Defaults to dry-run mode** — pass `--force` to delete.

### Inputs
- `--processing-dir PATH` — path to `processing/` directory

### Outputs
Prints deleted / would-delete paths to stdout.

### Usage
```bash
bash hpc_storage/scripts/cleanup_scratch.sh \
    --processing-dir hpc_storage/processing

bash hpc_storage/scripts/cleanup_scratch.sh \
    --processing-dir hpc_storage/processing --force
```

### Required arguments
- `--processing-dir PATH`

### Optional arguments
- `--days INT` — minimum age in days (default: `0` = all)
- `--force` — perform actual deletion (default: dry-run)
- `--help` — show help and exit

### Example
```bash
export HPC_STORAGE=/scratch/hpc_storage
bash hpc_storage/scripts/cleanup_scratch.sh \
    --processing-dir "${HPC_STORAGE}/processing" \
    --days 3 \
    --force
```

### Test run
```bash
bash hpc_storage/scripts/cleanup_scratch.sh \
    --processing-dir hpc_storage/processing
```

### Logs
Summary line `Done. Deleted/would-delete: N | Skipped: N` printed to stdout.

### Notes
- Items containing a `PROTECTED` sentinel file are skipped.
- Safety check prevents deletion outside `--processing-dir`.
- Targets only `scratch/` and `staging/` subdirectories, not `job_runs/`.

