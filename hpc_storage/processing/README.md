# processing/

## Purpose

**Ephemeral** working space for active pipeline jobs.  Every file here is
considered temporary and can be deleted without affecting finalized results.

## Sub-directories

| Sub-directory | Contents |
|---------------|---------|
| `job_runs/` | Per-job working directories created by the scheduler wrapper. Layout: `job_runs/<project_id>/<analysis_id>_<SLURM_JOB_ID>/` |
| `scratch/` | Fast, short-lived scratch files (e.g. decompressed spectra, index files). Backed by HPC scratch quota. |
| `staging/` | Files being prepared for ingest into `raw_archive/` or `results/`. |

## Lifecycle Rules

- **Never finalize outputs into this directory.**  Copy completed files to
  `results/<project>/<dataset>/<analysis>/<version>/` before marking an
  analysis done.
- Job working directories in `job_runs/` are safe to delete after the
  corresponding analysis appears in `metadata/analysis_registry.csv` with
  status `FINALIZED`.
- `scratch/` can be purged unconditionally — the scheduler's epilog script
  should do this automatically.
- Run `scripts/cleanup_processing.py` regularly (e.g. via a weekly cron) to
  remove completed job directories older than N days.

## Concurrent-Job Safety

Each job creates a uniquely named subdirectory:
```
job_runs/<project_id>/<analysis_id>_<SLURM_JOB_ID>/
```
SLURM job IDs are globally unique, so concurrent jobs never collide.

## Purge Command

```bash
# Dry-run (default — prints what would be deleted)
python scripts/cleanup_processing.py --processing-dir processing/ --days 7

# Force delete (irreversible)
python scripts/cleanup_processing.py --processing-dir processing/ --days 7 --force
```
