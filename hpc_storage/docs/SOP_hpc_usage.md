# Standard Operating Procedure: Running chronos-forge on HPC

**Version**: 1.0  
**Audience**: Pipeline operators, bioinformaticians  
**Scheduler**: SLURM (adapt for PBS/SGE as needed)

---

## 1. Pre-Run Checklist

Before submitting any job:

- [ ] Raw files are in `raw_archive/<project_id>/<dataset_id>/` and set to read-only (`chmod 444`)
- [ ] Dataset is registered in `metadata/dataset_registry.csv` (`python scripts/register_dataset.py ...`)
- [ ] Config file exists in `configs/<project_id>/<dataset_id>/<analysis_id>_<version>_config.yaml`
- [ ] Reference FASTA path in config points to an existing, checksummed file in `references/`
- [ ] Analysis directory does **not** already exist (or you intend a new `analysis_id`)
- [ ] You have write permissions to `processing/`, `results/`, `logs/`, and `metadata/`
- [ ] The pipeline container image is available on the cluster (pulled or in a local registry)

---

## 2. Setting Up Environment Variables

Add the following to your `~/.bashrc` or the job submission script:

```bash
export HPC_STORAGE_ROOT="/scratch/mylab/chronos-forge-hpc"
export NXF_WORK="${HPC_STORAGE_ROOT}/processing/job_runs"
export NXF_TEMP="${HPC_STORAGE_ROOT}/processing/scratch"

# Optional: point to singularity cache
export SINGULARITY_CACHEDIR="/scratch/mylab/.singularity"
export NXF_SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR}"
```

---

## 3. Creating the Analysis Directory

```bash
python ${HPC_STORAGE_ROOT}/scripts/create_project_structure.py \
    --project PROJECT001 \
    --dataset DATASET001 \
    --analysis ANALYSIS001 \
    --version v1.0.0 \
    --base-dir ${HPC_STORAGE_ROOT}
```

This creates:
- The results tree with all sub-directories
- Template `provenance.yaml`, `run_manifest.json`, `checksums.sha256`, `config_used.yaml`
- A config copy in `configs/`
- Log directories

---

## 4. Editing the Config and Provenance Templates

```bash
# Edit the config
nano ${HPC_STORAGE_ROOT}/configs/PROJECT001/DATASET001/ANALYSIS001_v1.0.0_config.yaml

# Copy config into results dir (done automatically by create_project_structure.py,
# but sync manually if you edited it after creation)
cp configs/PROJECT001/DATASET001/ANALYSIS001_v1.0.0_config.yaml \
   results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0/config_used.yaml
```

---

## 5. Submitting the Pipeline Job

Example SLURM submission script:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=CF_P001_D001_A001
#SBATCH --output=logs/scheduler/PROJECT001/ANALYSIS001_%j.out
#SBATCH --error=logs/scheduler/PROJECT001/ANALYSIS001_%j.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --partition=medium

set -euo pipefail

PROJECT=PROJECT001
DATASET=DATASET001
ANALYSIS=ANALYSIS001
VERSION=v1.0.0
BASE=${HPC_STORAGE_ROOT}

echo "Job ID: $SLURM_JOB_ID"
echo "Node: $SLURMD_NODENAME"
echo "Started: $(date -u +%Y-%m-%dT%H:%M:%SZ)"

# Update provenance.yaml with actual job ID (sed in-place)
PROV="${BASE}/results/${PROJECT}/${DATASET}/${ANALYSIS}/${VERSION}/provenance.yaml"
sed -i "s/\\\${SLURM_JOB_ID}/${SLURM_JOB_ID}/" "$PROV"
sed -i "s/\\\${SLURMD_NODENAME}/${SLURMD_NODENAME}/" "$PROV"
sed -i "s/\\\${USER}/${USER}/" "$PROV"

# Capture git commit hash
GIT_COMMIT=$(git -C "$BASE" rev-parse HEAD 2>/dev/null || echo "N/A")
sed -i "s/git_commit: \"FILL_IN\"/git_commit: \"${GIT_COMMIT}\"/" "$PROV"

# Run the pipeline (illustrative: ms_pipeline/ was removed, see tag v0.1.0-legacy;
# ChronosForge now runs the pipelines and writes provenance itself, see docs/step-release.md)
nextflow run ms_pipeline/main.nf \
    --input "${BASE}/raw_archive/${PROJECT}/${DATASET}/" \
    --outdir "${BASE}/results/${PROJECT}/${DATASET}/${ANALYSIS}/${VERSION}" \
    -params-file "${BASE}/configs/${PROJECT}/${DATASET}/${ANALYSIS}_${VERSION}_config.yaml" \
    -with-report "${BASE}/logs/pipeline/${PROJECT}/${ANALYSIS}_${SLURM_JOB_ID}_report.html" \
    -with-trace  "${BASE}/logs/pipeline/${PROJECT}/${ANALYSIS}_${SLURM_JOB_ID}_trace.tsv" \
    -profile slurm

# Post-run: generate manifest and update provenance status
python "${BASE}/scripts/generate_manifest.py" \
    --analysis-dir "${BASE}/results/${PROJECT}/${DATASET}/${ANALYSIS}/${VERSION}" \
    --output "${BASE}/manifests/${PROJECT}/${DATASET}_${ANALYSIS}_${VERSION}_manifest.json"

sed -i "s/status: \"RUNNING\"/status: \"FINALIZED\"/" "$PROV"

echo "Completed: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
```

Submit with:
```bash
mkdir -p logs/scheduler/PROJECT001
sbatch slurm_submit_analysis001.sh
```

---

## 6. Post-Run Validation

```bash
# Validate the results directory
python scripts/validate_results_tree.py \
    --results-root results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0 \
    --strict

# Collect provenance into project index
python scripts/collect_provenance.py \
    --project-dir results/PROJECT001 \
    --output results/PROJECT001/project_index.json \
    --update-registry metadata/analysis_registry.csv

# Set results to read-only after finalization
chmod -R a-w results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0/
```

---

## 7. Inspecting Failures

```bash
# Find recent failed logs
grep -rl "FAILED\|ERROR\|Caused by" logs/pipeline/PROJECT001/ | sort -t_ -k2 | tail -5

# Check SLURM exit code
sacct -j 12345 --format=JobID,State,ExitCode,Elapsed,MaxRSS

# Re-run a failed analysis (always use a new analysis_id or version)
python scripts/create_project_structure.py \
    --project PROJECT001 --dataset DATASET001 \
    --analysis ANALYSIS001 --version v1.0.1 \
    --base-dir ${HPC_STORAGE_ROOT}
```

---

## 8. Cleanup After Successful Runs

```bash
# Dry-run first
python scripts/cleanup_processing.py \
    --processing-dir processing/ --days 7

# Inspect the list, then force
python scripts/cleanup_processing.py \
    --processing-dir processing/ --days 7 --force

# Purge scratch (all of it)
bash scripts/cleanup_scratch.sh \
    --processing-dir processing/ --force
```

---

## 9. Concurrent Job Safety

Each Nextflow job uses `$NXF_WORK` = `processing/job_runs/` and is isolated
by the SLURM job ID embedded in Nextflow's work directory hash.  Multiple
analyses can run simultaneously without interfering.

To prevent two jobs from writing to the same analysis directory, always
increment `analysis_id` or `pipeline_version` before re-submitting.

---

## 10. Quota and Storage Notes

| Area | Lifecycle | Storage type |
|------|-----------|-------------|
| `raw_archive/` | Permanent | Project storage (backed up) |
| `processing/` | Ephemeral | HPC scratch (not backed up, may be auto-purged) |
| `results/` | Permanent | Project storage (backed up) |
| `metadata/` | Permanent | Project storage (backed up) |
| `logs/` | Permanent | Project storage (backed up) |

- **Never** run pipelines directly under `raw_archive/` or `results/`.
- Set `$NXF_TEMP` to a local scratch path to avoid quota issues.
- If scratch space is limited, run `cleanup_scratch.sh --force` after each job.
- Inform HPC admins if `raw_archive/` or `results/` quota is approaching its limit.

---

## 11. Safeguards Against Accidental Deletion

1. `results/` is set to `a-w` after finalization — accidental `rm -rf` will fail.
2. `raw_archive/` files are `444` (read-only) — cannot be modified or deleted without `chmod`.
3. `cleanup_processing.py` and `cleanup_scratch.sh` default to **dry-run mode**.
4. Both cleanup scripts refuse to operate outside `--processing-dir`.
5. A `PROTECTED` sentinel file in any directory prevents cleanup scripts from deleting it.
6. `validate_results_tree.py --strict` fails CI if mandatory provenance files are missing.
7. Never run cleanup scripts with `--force` inside `results/` or `metadata/`.

---

## 12. Quick Reference

```bash
# Create structure
python scripts/create_project_structure.py --project P --dataset D --analysis A --version vX.Y.Z --base-dir .

# Register dataset
python scripts/register_dataset.py --dataset-id D --project-id P --sample-id S --condition C --replicate N --raw-file path/to/file.raw

# Generate manifest
python scripts/generate_manifest.py --analysis-dir results/P/D/A/vX.Y.Z

# Validate
python scripts/validate_results_tree.py --results-root results/P/D/A/vX.Y.Z --strict

# Collect provenance
python scripts/collect_provenance.py --project-dir results/P --output results/P/project_index.json

# Cleanup (dry-run)
python scripts/cleanup_processing.py --processing-dir processing/ --days 7

# Cleanup (force)
python scripts/cleanup_processing.py --processing-dir processing/ --days 7 --force
```
