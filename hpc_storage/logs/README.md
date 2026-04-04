# logs/

## Purpose

Centralized log storage for all scheduler and pipeline activity.  Logs are
**never** placed inside `results/` — they live here so failures can be
inspected without polluting the results tree.

## Sub-directories

| Sub-directory | Contents |
|---------------|---------|
| `scheduler/` | SLURM `%j.out` and `%j.err` files (stdout/stderr from `#SBATCH --output`) |
| `pipeline/` | Nextflow `.nextflow.log`, tool-level logs, per-task logs |

## Naming Convention

```
logs/scheduler/<project_id>/<analysis_id>_<timestamp>_<job_id>.out
logs/scheduler/<project_id>/<analysis_id>_<timestamp>_<job_id>.err
logs/pipeline/<project_id>/<analysis_id>_<timestamp>_<job_id>.log
```

Example:
```
logs/scheduler/PROJECT001/ANALYSIS001_20240315T143000_12345.out
logs/pipeline/PROJECT001/ANALYSIS001_20240315T143000_12345.log
```

## Inspecting Failures

```bash
# Find all failed jobs for a project
grep -l "FAILED\|ERROR\|exit code" logs/pipeline/PROJECT001/*.log

# Tail the most recent log
ls -t logs/pipeline/PROJECT001/*.log | head -1 | xargs tail -100
```

## Retention

Scheduler logs older than 90 days may be compressed with `gzip`.
Pipeline logs should be retained indefinitely alongside the analysis record.
