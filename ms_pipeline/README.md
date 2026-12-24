# ms_pipeline — Mass Spectrometry Pipeline (Phase 2)

> **Legacy, known broken (2026-12-24).** `MSSTATS_FORMAT` and `MSSTATS_COMPARE`
> run in `rocker/tidyverse:4.3`, which does not install MSstats or
> MSstatsConvert, so a real run fails at the MSstats step; only `-stub-run`
> works. `run_pipeline.sh` runs this pipeline only with `-profile docker,test`
> (placeholder inputs) and refuses to do so in real mode. This folder is retired
> in favour of quantms/quantmsdiann/FragPipe driven by the `chronosforge`
> package (see `docs/DESIGN.md`).

DSL2 Nextflow pipeline that converts raw mass spectrometry files to
fold-change matrices via ProteoWizard → MaxQuant → MSstats.

---

## `main.nf` — MS Pipeline Entry Point

### Purpose
Orchestrates the full mass spectrometry quantification workflow:
raw `.raw` files → mzML conversion → QC → MaxQuant search → MSstats
**protein-level** group comparison → `results/ms/fold_changes.csv`.
An optional, separately gated site-level route (`--phospho_route msstatsptm`)
runs MSstatsPTM and writes to `results/phospho/` (see below).

### Inputs
| Parameter | Description |
|-----------|-------------|
| `--raw_dir` | Directory containing `.raw` instrument files |
| `--fasta` | Reference proteome FASTA |
| `--annotation` | MSstats annotation CSV (sample → condition/BioReplicate) |
| `--contrasts` | Contrasts CSV (label, numerator, denominator) |
| `--mqpar` | MaxQuant parameter XML template (default: `conf/mqpar_template.xml`) |

### Outputs
| Path | Description |
|------|-------------|
| `results/ms/fold_changes.csv` | MSstats protein-level group comparison result |
| `results/phospho/phospho_site_unadjusted.csv` | Only with `--phospho_route msstatsptm`: MSstatsPTM `PTM.Model` (site-level, unadjusted). **Not validated.** |
| `results/phospho/phospho_site_adjusted.csv` | Only with `--phospho_route msstatsptm` **and** all three `--ptm_global_*` inputs: MSstatsPTM `ADJUSTED.Model` (protein-adjusted site estimate; a distinct estimand, never merged with the unadjusted file). **Not validated.** |
| `results/ms/qc/` | Per-file mzQC JSON reports |
| `results/ms/search/` | MaxQuant `combined/txt/` output |
| `results/ms/reports/` | Nextflow HTML report, timeline, trace |

### Usage
```bash
# Standard run with Docker
nextflow run ms_pipeline/main.nf \
    -profile docker \
    --raw_dir   hpc_storage/raw_archive/PROJECT001/DATASET001 \
    --fasta     hpc_storage/references/human_uniprot_2024.fasta \
    --annotation data/ms/annotation.csv \
    --contrasts  data/ms/contrasts.csv \
    --outdir    hpc_storage/results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0

# Resume a failed run
nextflow run ms_pipeline/main.nf -profile docker \
    --raw_dir ... --fasta ... --annotation ... --contrasts ... -resume

# Test profile (uses data/ms/ toy data)
nextflow run ms_pipeline/main.nf -profile docker,test
```

### Required arguments
- `--raw_dir PATH` — directory with `.raw` files
- `--fasta PATH` — proteome FASTA file
- `--annotation PATH` — MSstats annotation CSV
- `--contrasts PATH` — contrasts CSV (`Name,Numerator,Denominator`, read as character). Every row must have `Name` equal to `<num_time>_vs_<den_time>`, the time tokens (last `_`-separated token) of `Numerator`/`Denominator` (e.g. `T60_vs_T0,TNF_T60,TNF_T0`); otherwise `msstats_compare.R` / `msstatsptm_compare.R` stop before loading MSstats (shared check in `bin/check_contrasts.R`).

### Optional arguments
- `--mqpar PATH` — MaxQuant XML template (default: `conf/mqpar_template.xml`)
- `--outdir PATH` — results root (default: `results`)
- `--phospho BOOL` — (stub/test only) whether the MaxQuant stub emits `Phospho (STY)Sites.txt` (default: `true`). This file is **ignored** by `msstats_format.R`: it is not site-level group-comparison evidence.
- `--phospho_route none|msstatsptm` — site-level phosphorylation route (default: `none`, which runs nothing extra). `msstatsptm` runs `bin/msstatsptm_compare.R` (MSstatsPTM `MaxQtoMSstatsPTMFormat` → `dataSummarizationPTM` → `groupComparisonPTM`) on the MaxQuant `evidence.txt`; any other value is an error. **Unvalidated scaffold**: written against the MSstatsPTM 2.14.0 manual, pinned container ships 2.12.0, argument compatibility unverified, never run on real data.
- `--ptm_global_evidence PATH`, `--ptm_global_protein_groups PATH`, `--ptm_global_annotation PATH` — optional unmodified global-profiling run for the protein-adjusted estimate; give all three or none (partial sets are an error). The global run must be a **separate, unenriched acquisition**: `msstatsptm_compare.R` stops if the global evidence file has the same content (md5) as the PTM evidence.
- `--qc_min_ms2 INT` — minimum MS2 spectrum count threshold (default: `1000`)
- `--qc_min_tic FLOAT` — minimum TIC threshold (default: `1e6`)
- `-profile PROFILE` — `docker`, `test`, or comma-joined (e.g. `docker,test`)
- `-resume` — resume from Nextflow cache on partial run
- `-with-report PATH` — generate HTML execution report
- `-with-timeline PATH` — generate timeline HTML
- `-with-trace PATH` — generate trace TSV

### Example
```bash
export PROJECT_ROOT=/scratch/myproject
export RAW_DIR=${PROJECT_ROOT}/hpc_storage/raw_archive/STUDY001/DATASET001
export REFERENCES_DIR=${PROJECT_ROOT}/hpc_storage/references
export RESULTS_DIR=${PROJECT_ROOT}/hpc_storage/results/STUDY001/DATASET001/ANALYSIS001/v1.0.0
export CONFIG_DIR=${PROJECT_ROOT}/hpc_storage/configs/STUDY001/DATASET001

nextflow run ${PROJECT_ROOT}/ms_pipeline/main.nf \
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

### Test run
```bash
# Uses conf/test.config — toy data under data/ms/
cd ms_pipeline
nextflow run main.nf -profile docker,test

# Run nf-test specs
nf-test test tests/ --profile docker,test
```

### Logs
| Location | Content |
|----------|---------|
| `.nextflow.log` | Nextflow engine log (in the launch directory) |
| `work/<hash>/` | Per-process working directory with `.command.log`, `.command.err` |
| `--outdir/reports/` | HTML report, timeline, trace (if `-with-report` flags used) |
| `hpc_storage/logs/pipeline/` | Move final logs here for long-term storage |

Inspect a failed process:
```bash
# Find the failed work directory
grep -n "FAILED\|Error" .nextflow.log | tail -20
ls work/<hash>/
cat work/<hash>/.command.err
```

### Notes
- Pipeline **exits with error** if `--raw_dir`, `--fasta`, `--annotation`, or `--contrasts` are missing.
- Pipeline **exits with error** if no `.raw` files are found in `--raw_dir`.
- Pipeline **exits with error** if `--phospho_route` is not `none`/`msstatsptm`, or if only some of the `--ptm_global_*` inputs are given.
- `-stub-run` outputs (including the 3-site MSstatsPTM stub) are synthetic placeholders that test orchestration only; they are not MSstats/MSstatsPTM results.
- Protein and phospho layers must come from **separate acquisitions**. `fold_changes.csv` is a protein-level roll-up of whatever `evidence.txt` was given: if the raw files are phospho-enriched, it is **not** global protein abundance and must not become a real protein layer (the ETL records `--sample-enrichment`, and a real-mode protein layer is rejected unless it is `none`).
- MSstatsPTM sites are MaxQuant best-localization assignments; **no localization-probability filter is applied** (the phospho layer's `mapping_status` is `site_assigned_unfiltered_localization`).
- Re-runs should use a new `--outdir` path (new `analysis_id` or `pipeline_version`) to avoid overwriting.
- The `test` profile sets `params.outdir = "results/ms_test"` and uses toy data from `data/ms/`.
- Docker images: `proteowizard:3.0.19302`, `maxquant/maxquant:2.4.2`, see `conf/docker.config` for full list.
- On SLURM clusters, add a `slurm` profile to `nextflow.config` and submit with `-profile slurm`.

---

## `conf/test.config` — Test Parameters

```groovy
params {
    raw_dir    = "${projectDir}/../data/ms"
    fasta      = "${projectDir}/../data/ms/human_small.fasta"
    annotation = "${projectDir}/../data/ms/annotation.csv"
    contrasts  = "${projectDir}/../data/ms/contrasts.csv"
    mqpar      = "${projectDir}/conf/mqpar_template.xml"
    outdir     = "results/ms_test"
    phospho    = true
}
```

---

## `bin/mzqc_check.py` — mzQC Quality Control

### Purpose
Validates mzQC JSON output files produced by the MZQC_CHECK process.
Checks per-file MS2 spectrum count and TIC against configurable thresholds.

### Inputs
- One or more `.mzqc` JSON files (positional arguments)

### Outputs
- Prints PASS/FAIL per file to stdout
- Exits non-zero if any file fails QC

### Usage
```bash
python ms_pipeline/bin/mzqc_check.py \
    --min-ms2 1000 \
    --min-tic 1e6 \
    results/ms/qc/sample1.mzqc results/ms/qc/sample2.mzqc
```

### Required arguments
- One or more `.mzqc` file paths (positional)

### Optional arguments
- `--min-ms2 INT` — minimum MS2 spectrum count (default: `1000`)
- `--min-tic FLOAT` — minimum total ion current (default: `1e6`)

### Notes
This script is called automatically inside the `MZQC_CHECK` Nextflow process.
Run it manually to re-inspect mzQC files after a pipeline run.
