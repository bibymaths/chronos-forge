# rna_pipeline — RNA-seq & Differential Abundance (Phase 3)

Bash wrappers around nf-core pipelines and a Python output validator
for the RNA-seq arm of chronos-forge.

---

## `run_rnaseq.sh` — nf-core/rnaseq Wrapper

### Purpose
Runs nf-core/rnaseq (v3.14.0) on Phase 1 RNA-seq data to produce
STAR+Salmon gene counts and TPM matrices, plus MultiQC QC reports.

### Inputs
| File | Description |
|------|-------------|
| `data/rna/samplesheet.csv` | nf-core samplesheet (sample, fastq_1, fastq_2, strandedness) |

### Outputs
| Path | Description |
|------|-------------|
| `results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv` | Gene count matrix (used by Phase 4 and diffabundance) |
| `results/rna/rnaseq/star_salmon/salmon.merged.gene_tpm.tsv` | TPM matrix |
| `results/rna/rnaseq/multiqc/multiqc_data/multiqc_general_stats.txt` | MultiQC stats (used by validate_rnaseq_output.py) |

### Usage
```bash
bash rna_pipeline/run_rnaseq.sh [OPTIONS]
bash rna_pipeline/run_rnaseq.sh --help
```

### Required arguments
None — all paths default to project-relative locations.

### Optional arguments
- `--input PATH` — samplesheet CSV (default: `data/rna/samplesheet.csv`)
- `--outdir PATH` — output directory (default: `results/rna/rnaseq`)
- `--genome GENOME` — reference genome (default: `GRCh38`)
- `--profile PROFILE` — Nextflow profile (default: `docker`)
- `--dry-run` — print the Nextflow command without executing
- `--help` — show help and exit

### Example
```bash
export PROJECT_ROOT=/scratch/myproject
cd "${PROJECT_ROOT}"

bash rna_pipeline/run_rnaseq.sh \
    --input   data/rna/samplesheet.csv \
    --outdir  results/rna/rnaseq \
    --genome  GRCh38 \
    --profile docker
```

### Test run
```bash
# Dry-run to validate command construction
bash rna_pipeline/run_rnaseq.sh --dry-run

# Test with nf-core test profile (downloads small public dataset)
bash rna_pipeline/run_rnaseq.sh --profile docker,test \
    --outdir results/rna/rnaseq_test
```

### Logs
| Location | Content |
|----------|---------|
| `.nextflow.log` | Nextflow engine log |
| `work/<hash>/.command.log` | Per-process stdout |
| `work/<hash>/.command.err` | Per-process stderr |
| `results/rna/rnaseq/pipeline_info/` | nf-core execution report, timeline, trace |

### Notes
- `-resume` is always passed; Nextflow will skip already-completed steps on reruns.
- `--save_reference true` caches the genome index in `results/rna/rnaseq/genome/`.
- For SLURM: set `--profile slurm` and ensure `nextflow.config` has a `slurm` profile.
- Ensure `data/rna/samplesheet.csv` uses absolute paths or paths relative to the repo root.

---

## `run_diffabundance.sh` — nf-core/differentialabundance Wrapper

### Purpose
Runs nf-core/differentialabundance (v1.4.0) using DESeq2 to produce
per-contrast fold-change and adjusted p-value tables from the rnaseq count matrix.

### Inputs
| File | Description |
|------|-------------|
| `data/rna/samplesheet.csv` | nf-core samplesheet (same as rnaseq) |
| `results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv` | Gene count matrix from run_rnaseq.sh |
| `data/rna/contrasts.csv` | Contrasts definition CSV |

### Outputs
| Path | Description |
|------|-------------|
| `results/rna/diffabundance/deseq2/` | DESeq2 results per contrast (used by Phase 4 ETL) |
| `results/rna/diffabundance/plots/` | Volcano plots, heatmaps |
| `results/rna/diffabundance/pipeline_info/` | Execution report, timeline, trace |

### Usage
```bash
bash rna_pipeline/run_diffabundance.sh [OPTIONS]
bash rna_pipeline/run_diffabundance.sh --help
```

### Required arguments
None — all paths default to project-relative locations.

### Optional arguments
- `--input PATH` — samplesheet CSV (default: `data/rna/samplesheet.csv`)
- `--matrix PATH` — gene count TSV (default: `results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv`)
- `--contrasts PATH` — contrasts CSV (default: `data/rna/contrasts.csv`)
- `--outdir PATH` — output directory (default: `results/rna/diffabundance`)
- `--profile PROFILE` — Nextflow profile (default: `docker`)
- `--dry-run` — print the Nextflow command without executing
- `--help` — show help and exit

### Example
```bash
export PROJECT_ROOT=/scratch/myproject
cd "${PROJECT_ROOT}"

bash rna_pipeline/run_diffabundance.sh \
    --input     data/rna/samplesheet.csv \
    --matrix    results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv \
    --contrasts data/rna/contrasts.csv \
    --outdir    results/rna/diffabundance
```

### Test run
```bash
bash rna_pipeline/run_diffabundance.sh --dry-run
```

### Logs
| Location | Content |
|----------|---------|
| `.nextflow.log` | Nextflow engine log |
| `work/<hash>/.command.err` | Per-process stderr |
| `results/rna/diffabundance/pipeline_info/` | Execution report, timeline, trace |

### Notes
- Must be run **after** `run_rnaseq.sh` produces the count matrix.
- `-resume` is always passed for safe reruns.
- `--deseq2_vst true` uses variance-stabilising transformation for QC plots.

---

## `validate_rnaseq_output.py` — RNA-seq Output Validator

### Purpose
Validates nf-core/rnaseq outputs before running differential abundance.
Checks per-sample mapping rate (> 70 %), rRNA fraction (< 10 %), and gene count
(> 10 000 detected genes). Writes a QC summary JSON.

### Inputs
| File | Description |
|------|-------------|
| `results/rna/rnaseq/multiqc/multiqc_data/multiqc_general_stats.txt` | MultiQC stats |
| `results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv` | Gene count matrix |
| `data/rna/samplesheet.csv` | nf-core samplesheet (for expected sample count) |

### Outputs
| Path | Description |
|------|-------------|
| `results/rna/rnaseq_qc_pass.json` | Per-sample QC results (PASS/FAIL) |

### Usage
```bash
python rna_pipeline/validate_rnaseq_output.py
```

### Required arguments
None — paths are resolved relative to the repository root.

### Optional arguments
None — thresholds are currently hard-coded constants:
- `MIN_MAPPING_RATE = 70.0`
- `MAX_RRNA_PCT = 10.0`
- `MIN_GENE_COUNT = 10000`

### Example
```bash
cd /scratch/myproject
python rna_pipeline/validate_rnaseq_output.py
# Inspect QC results
cat results/rna/rnaseq_qc_pass.json
```

### Test run
```bash
python -m pytest tests/test_phase3.py -v -k validate
```

### Logs
Writes PASS/FAIL summary to stdout and exits non-zero on any failure.
QC JSON is written to `results/rna/rnaseq_qc_pass.json`.

### Notes
- Must be run after `run_rnaseq.sh` completes successfully.
- Exit code 1 means at least one sample failed QC; inspect the JSON for details.
- Thresholds are defined as module-level constants; edit the script to change them.
