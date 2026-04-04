# scripts/

## Purpose

Utility scripts for setting up, validating, indexing, and maintaining the HPC
storage framework.  All Python scripts use `argparse` and `pathlib`.  Cleanup
scripts default to **dry-run mode** — pass `--force` to apply changes.

## Scripts

| Script | Language | Description |
|--------|----------|-------------|
| `create_project_structure.py` | Python | Create the full directory tree for a new project/dataset/analysis |
| `register_dataset.py` | Python | Append a new dataset row to `metadata/dataset_registry.csv` |
| `validate_results_tree.py` | Python | Check a results directory for compliance (mandatory files, naming) |
| `generate_manifest.py` | Python | Compute SHA-256 checksums and write `run_manifest.json` |
| `collect_provenance.py` | Python | Aggregate all `provenance.yaml` files into a project-level index |
| `cleanup_processing.py` | Python | Remove completed job directories from `processing/` (dry-run default) |
| `cleanup_scratch.sh` | Bash | Purge `processing/scratch/` (dry-run default; pass `--force`) |

## Usage Examples

```bash
# Create structure for a new analysis
python scripts/create_project_structure.py \
    --project PROJECT001 --dataset DATASET002 \
    --analysis ANALYSIS002 --version v1.1.0 \
    --base-dir /path/to/hpc_storage

# Validate results compliance
python scripts/validate_results_tree.py \
    --results-root results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

# Generate manifest + checksums
python scripts/generate_manifest.py \
    --analysis-dir results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

# Collect all provenance into project index
python scripts/collect_provenance.py \
    --project-dir results/PROJECT001 \
    --output results/PROJECT001/project_index.json

# Cleanup old processing directories (dry-run)
python scripts/cleanup_processing.py \
    --processing-dir processing/ --days 7

# Force cleanup
python scripts/cleanup_processing.py \
    --processing-dir processing/ --days 7 --force
```
