> **Legacy.** This is the README of the old pipeline (`run_pipeline.sh`,
> `ms_pipeline/`, `etl/`, `apps/`), moved here from the repository root
> on 2026-12-24. That code is being retired (branch `feat/retire-legacy`).
> Relative links below point to the repository root. For ChronosForge
> itself, see the [README](../../README.md).

# ChronosForge

ChronosForge curates mass-spectrometry proteomics, phosphoproteomics and RNA-seq
time-course data into reproducible, versioned study outputs. It combines Nextflow
DSL2 pipelines (MaxQuant → MSstats, nf-core/rnaseq → nf-core/differentialabundance),
a Python ETL that turns fold-change tables into validated time-series matrices, a
study assembler with three independent data layers (`protein`, `phospho`, `rna`),
and an HPC results framework with manifests, SHA-256 checksums and atomic release
finalization.

> **Status (2026-12-24): legacy code, being replaced.** ChronosForge is becoming
> the raw-data front end of the PhosKinTime ecosystem: it runs public pipelines
> and hands their outputs to ptmcurve, and computes no statistics itself (see
> [`docs/DESIGN.md`](docs/DESIGN.md)). Everything below describes the old
> pipeline, which remains in the repository until it is retired. In particular:
> `data/ms/` and `data/rna/` hold **placeholders only** (`file1.raw`–`file4.raw`,
> `TNF_T0`/`TNF_T60`, and SRR runs that belong to an unrelated barnacle WGS
> study); `data/idmap/` is **unverified**; the MSstats steps run in an image
> that does not install MSstats; and the Phase 5 HTTP upload targets an endpoint
> that chronosptm does not have. [`docs/checked.md`](docs/checked.md) lists what
> was checked.

> **Scientific status.** The software contracts are tested; the statistics are not.
> CI and the bundled tests use synthetic fixtures and Nextflow `-stub-run`. They do
> **not** validate MSstats, MSstatsPTM or DESeq2 results. Phosphosite layers are
> always `not_validated`. See [§2](#2-scientific-status-and-limitations).

---

## Contents

1. [Overview](#1-overview)
2. [Scientific status and limitations](#2-scientific-status-and-limitations)
3. [Quick start](#3-quick-start)
4. [Repository layout](#4-repository-layout)
5. [Study data model (schema 2.0)](#5-study-data-model-schema-20)
6. [Pipeline phases](#6-pipeline-phases)
7. [End-to-end orchestration: `run_pipeline.sh`](#7-end-to-end-orchestration-run_pipelinesh)
8. [Migrating legacy `ms`/`rna` studies](#8-migrating-legacy-msrna-studies)
9. [HPC storage, results and provenance](#9-hpc-storage-results-and-provenance)
10. [Testing and verification](#10-testing-and-verification)
11. [Logs and debugging](#11-logs-and-debugging)
12. [Cleanup policy](#12-cleanup-policy)
13. [Common workflows](#13-common-workflows)
14. [Troubleshooting](#14-troubleshooting)
15. [Further reading](#15-further-reading)

---

## 1. Overview

ChronosForge processes one study in five phases:

| Phase | Component | What it does | Main output |
|-------|-----------|--------------|-------------|
| 1 | `data/` | Placeholders only: the fetch scripts are retired; `data/idmap` is unverified | none |
| 2 | `ms_pipeline/` | `.raw` → mzML (ProteoWizard) → MaxQuant → MSstats protein-level group comparison. Optional, gated MSstatsPTM site-level route | `results/ms/fold_changes.csv`, `results/phospho/*.csv` |
| 3 | `rna_pipeline/` | nf-core/rnaseq alignment/quantification → nf-core/differentialabundance (DESeq2) | `results/rna/diffabundance/deseq2/` |
| 4 | `etl/clean_to_timeseries.py` | Convert each assay's contrasts into a validated **layer bundle** (logFC/padj matrices + feature metadata + `layer.json`) | `results/clean/<layer>/` |
| 5 | `etl/db_write.py`, `apps/api/scripts/ingest_study.py` | Upload/write layers; assemble a schema-2.0 study directory | `results/studies/<study-id>/` |

The three layers are **three assays, not three labels for the same numbers**:

| Stored key | Display label | Feature unit | Primary `feature_id` |
|------------|---------------|--------------|----------------------|
| `protein` | Protein abundance | Protein or documented protein group | MSstats `ProteinName` verbatim (UniProt accession or `;`-joined group) |
| `phospho` | Phosphosite abundance | Site-resolved modified residue(s) | Site key, e.g. `Q04206_S536`, `P25963_S32_S36`, `P19838-2_S337` |
| `rna` | RNA expression | Gene | Ensembl gene ID; UniProt/symbol only as crosswalk metadata |

Every analysis is tracked in the `hpc_storage/` tree with provenance, a file
manifest and checksums ([§9](#9-hpc-storage-results-and-provenance)).

---

## 2. Scientific status and limitations

Read this before using any output for analysis.

- **No statistics are validated by the test suite.** All unit, integration and
  nf-test runs use synthetic fixtures or Nextflow stubs. They check orchestration and
  data contracts, not MSstats, MSstatsPTM or DESeq2 numerical validity.
- **Phosphosite (`phospho`) layers are always `scientific_validation: not_validated`.**
  - The default MS route is protein-level only. The MaxQuant `Phospho (STY)Sites.txt`
    file is ignored, because it is not site-level group-comparison evidence.
  - `run_pipeline.sh --layer phospho` therefore exits with status 2.
- **The MSstatsPTM route is an unvalidated scaffold.** It is enabled with
  `--phospho_route msstatsptm` in the MS pipeline.
  - Its R code is syntax-checked only and has never run on real data.
  - It was written against the MSstatsPTM 2.14.0 manual; the pinned container is
    2.12.0, and argument compatibility between the two is unverified.
  - No localization-probability filter is applied. Sites are MaxQuant
    best-localization assignments, recorded as
    `mapping_status = site_assigned_unfiltered_localization`.
- **Protein and phospho layers must come from separate acquisitions.**
  - A protein roll-up of phospho-enriched evidence is not global protein abundance.
  - The ETL records `provenance.sample_enrichment`, and a real-mode protein layer is
    rejected unless it is `none`.
  - The protein-adjusted site estimate needs a separate, unenriched global-profiling
    run.
- **Baseline columns are placeholders.** `logFC = 0` and `padj = 1` at the baseline
  timepoint are inserted by the ETL and declared as such in `layer.json`. They are
  not differential tests. Missing values stay `NaN`.
- **The `combined/` view is not biological integration.** It is a block-diagonal
  union of the layers with prefixed rows and columns and structural `NaN`.
  `integration.status` stays `not_assessed` unless real evidence is supplied.
- **Synthetic and stub outputs are labelled.** They carry `execution_mode: synthetic`
  and are never experimental results.

---

## 3. Quick start

Requirements:

- [pixi](https://pixi.sh) (it provides Python 3.12, Nextflow, Java 17 and mamba)
- Nextflow (CI uses 26.04.0 with Java 21)
- nf-test (CI uses 0.9.5)
- Docker for real pipeline runs; tests need no containers

```bash
git clone https://github.com/bibymaths/chronos-forge.git
cd chronos-forge

# Environment pinned by pixi.lock (Python 3.12, Nextflow, Java 17, mamba)
pixi install --locked

# Verify the installation (no real data, no containers needed)
pixi run python -m pytest tests/ -q
pixi run python -m pytest integration_tests/ -q      # needs nextflow on PATH
nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test     # Nextflow stub runs
bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
```

Optional environment variables used throughout this README:

```bash
export PROJECT_ROOT=/scratch/chronos-forge
export HPC_STORAGE=${PROJECT_ROOT}/hpc_storage
export RAW_DIR=${HPC_STORAGE}/raw_archive
export PROCESSING_DIR=${HPC_STORAGE}/processing
export RESULTS_DIR=${HPC_STORAGE}/results
export METADATA_DIR=${HPC_STORAGE}/metadata
export CONFIG_DIR=${HPC_STORAGE}/configs
export REFERENCES_DIR=${HPC_STORAGE}/references
```

---

## 4. Repository layout

```
chronos-forge/
├── run_pipeline.sh                  # End-to-end orchestrator (Phases 1–5)
├── pixi.toml, pixi.lock, pyproject.toml   # pixi environment; chronosforge package
│
├── data/                            # Phase 1
│   ├── ms/fetch_sample.py           #   retired (exits 2); data/ms holds placeholders
│   ├── rna/fetch_sample.py          #   retired (exits 2); data/rna holds placeholders
│   └── idmap/build_idmap.py         #   unverified Ensembl ↔ UniProt map (see data/idmap/README.md)
│
├── ms_pipeline/                     # Phase 2 — Nextflow DSL2
│   ├── main.nf, nextflow.config, conf/
│   ├── modules/                     #   msconvert, maxquant, msstats, msstatsptm, integrity, mzqc_check
│   ├── bin/                         #   msstats_format.R, msstats_compare.R, msstatsptm_compare.R,
│   │                                #   check_contrasts.R, mzqc_check.py
│   └── tests/                       #   nf-test spec + synthetic fixtures
│
├── rna_pipeline/                    # Phase 3 — nf-core wrappers + QC validation
│
├── etl/                             # Phases 4–5
│   ├── clean_to_timeseries.py       #   contrasts → validated layer bundles
│   └── db_write.py                  #   one layer → API (HTTP) or local layer directory
│
├── apps/api/
│   ├── contracts/                   # Shared layer/study contract (stdlib + pandas)
│   │   ├── layers.py, validate.py   #   LayerMeta/StudyMeta, validators
│   │   ├── bundle.py                #   bundle read/write
│   │   ├── phosphosite.py           #   site-key parsing
│   │   ├── timepoints.py            #   timepoint/unit parsing and ordering
│   │   ├── feature_md.py            #   feature metadata helpers
│   │   └── legacy.py                #   v1 reader and v1 → v2 converter
│   └── scripts/ingest_study.py      # Phase 5 study assembler
│
├── hpc_storage/                     # HPC directory framework + scripts/ + docs/
├── tests/                           # Unit tests (pytest)
├── integration_tests/               # Cross-phase tests (pytest + Nextflow stubs)
├── docs/                            # Architecture contract, migration design and plan
└── .github/workflows/e2e_test.yml   # CI
```

---

## 5. Study data model (schema 2.0)

### 5.1 Layer bundles

The ETL writes one **bundle** per layer: four files sharing a prefix. In a study
directory the same files appear without the prefix.

| File | Content |
|------|---------|
| `<prefix>_logFC_matrix.csv` | Index `feature_id`; columns `logFC_<timepoint>` in the layer's timepoint order |
| `<prefix>_padj_matrix.csv` | Same index and timepoints; columns `padj_<timepoint>` |
| `<prefix>_feature_metadata.tsv` | One row per feature: `feature_id, source_id, id_namespace, mapping_status, provenance` plus layer-specific columns |
| `<prefix>_layer.json` | Layer metadata (schema `2.0`) |

Layer-specific columns in `feature_metadata.tsv`:

| Layer | Additional columns |
|-------|--------------------|
| `protein` | `protein_ids`, `is_protein_group`, `gene_names` (protein groups are never split or collapsed) |
| `phospho` | `protein_accession, isoform, residues, positions, multiplicity, localization_prob, localization_class, source_site_id, global_protein, organism` |
| `rna` | `ensembl_gene_id, gene_symbol, uniprot_crosswalk, crosswalk_status (unique/multiple/none), shared_uniprot` |

`layer.json` records, among other fields:

- the layer identity: `layer_id`, `measurement_type`, `assay`, `feature_id_namespace`, `organism`;
- time: `time_unit`, `timepoints`, `time_values`, and `source_contrast_labels` (the original contrast label behind each column);
- the baseline policy: `{"logFC": "derived_zero", "padj": "not_tested_placeholder_one", "inserted_by": "etl"}`;
- statistics: `contrast` (log base 2, numerator vs denominator), `statistical_method`, `estimand` (phospho only), `lfc_shrinkage` (RNA only);
- missing-data semantics;
- status: `source_dataset`, `execution_mode` (`synthetic|real`), `scientific_validation`;
- `provenance`: generator, git commit, input SHA-256 hashes, `sample_enrichment`, and excluded or dropped rows.

### 5.2 Validation rules

Every writer and reader validates a bundle; a violation raises a `ContractError`.
The rules are:

- **Uniqueness:** `feature_id` is unique within a layer.
- **Alignment:** the logFC, padj and feature-metadata files have the same feature
  order, and the matrices have the same timepoint order as `layer.json`.
- **Values:** padj is finite in [0, 1] or `NaN`; logFC is finite or `NaN`. `NaN` is
  never coerced to a number.
- **Baseline:** the baseline columns are exactly 0 (logFC) and 1 (padj) and are
  declared in `layer.json`. A layer with no features, or with only the baseline
  timepoint, is rejected.
- **Phospho keys:** each phospho `feature_id` must parse as a site key and
  round-trip exactly. Its metadata columns must match the parsed key.
- **Real mode:** `execution_mode = real` rejects placeholders. These are
  `NOT_ESTABLISHED`, `REQUIRED_*`, `LEGACY_V1*`, `SYNTHETIC`, `time_unit = unknown`
  and an empty `source_dataset`.
  - A real `protein` layer additionally needs `sample_enrichment = none`.
  - A real `rna` layer needs Ensembl gene IDs.
- **Validation status:** `scientific_validation = validated` requires real mode and a
  `validation_record`. A phospho layer can never be validated.

### 5.3 Study directory

```
<outdir>/<STUDY_ID>/
├── study.json                 # schema 2.0: layer index, integration status, combined-view description
├── protein/   {logFC_matrix.csv, padj_matrix.csv, feature_metadata.tsv, layer.json}
├── phospho/   {..., rejected_features.tsv}   # rejected site rows, carried from the ETL
├── rna/       {...}
└── combined/  {logFC_matrix.csv, padj_matrix.csv}   # optional, non-integrated view
```

A study may contain any one, two or all three layers. A missing `phospho` layer
means no defensible phosphosite result exists; it is never filled with protein values.

The `combined/` view prefixes rows and columns (`protein:P25963`,
`rna:logFC_T6h`). It keeps `NaN` and is declared
`{"view_type": "block_diagonal_union", "integrated": false}` in `study.json`.

`integration.status` is `not_assessed` by default. `compatible` is refused unless
all of these hold:

- evidence is given;
- every layer is real;
- all layers share organism, time unit and execution mode;
- no layer has `time_unit = unknown`.

Matching column names such as `T60` and `T6h` never establish comparability.

---

## 6. Pipeline phases

### 6.1 Phase 1 — data fetching

```bash
pixi run python data/ms/fetch_sample.py    # refuses to run (see below)
pixi run python data/rna/fetch_sample.py   # refuses to run (see below)
```

Both fetch scripts are retired and exit with status 2. The MS script used to
download the first four `.raw` files of any PRIDE project, rename them
`file1.raw`–`file4.raw` and give them an invented `TNF_T0`/`TNF_T60` design;
the RNA script downloaded SRR11614566–69, which are *Balanus glandula* WGS runs
unrelated to GSE150318. `data/ms/` and `data/rna/` now hold placeholders only.

`data/idmap/build_idmap.py` queries UniProt for a hand-typed list of Ensembl
ids; running it overwrites the committed `data/idmap/*.tsv`. The committed
tables did not come from it unedited and are unverified (see
`data/idmap/README.md`).

### 6.2 Phase 2 — MS pipeline (Nextflow)

```bash
nextflow run ms_pipeline/main.nf \
    -profile docker \
    --raw_dir     "${RAW_DIR}/STUDY001/DATASET001" \
    --fasta       "${REFERENCES_DIR}/human_uniprot_2024.fasta" \
    --annotation  "${CONFIG_DIR}/STUDY001/DATASET001/annotation.csv" \
    --contrasts   "${CONFIG_DIR}/STUDY001/DATASET001/contrasts.csv" \
    --outdir      "${RESULTS_DIR}/STUDY001/DATASET001/ANALYSIS001/v1.0.0" \
    -with-report  "${RESULTS_DIR}/STUDY001/DATASET001/ANALYSIS001/v1.0.0/reports/nextflow_report.html" \
    -resume
```

- **Required inputs:** `--raw_dir`, `--fasta`, `--annotation`, `--contrasts`. The
  pipeline stops if any is missing or if no `.raw` files are found.
- **Contrasts check:** `contrasts.csv` must have the columns
  `Name,Numerator,Denominator`, and `Name` must equal
  `<numerator time>_vs_<denominator time>`. For example,
  `T60_vs_T0,TNF_T60,TNF_T0` is valid. This is checked before MSstats loads.
- **Output:** `<outdir>/ms/fold_changes.csv` holds the protein-level MSstats group
  comparison.
- **Optional site-level route (unvalidated):** add `--phospho_route msstatsptm`.
  - It writes `<outdir>/phospho/phospho_site_unadjusted.csv`, the MSstatsPTM
    `PTM.Model`.
  - If you also pass all three of `--ptm_global_evidence`,
    `--ptm_global_protein_groups` and `--ptm_global_annotation`, it writes
    `phospho_site_adjusted.csv`, the `ADJUSTED.Model`. That is a distinct estimand,
    in a separate file.
  - The global evidence must come from a separate, unenriched run. A file identical
    to the PTM evidence is rejected.
- **Profiles:**
  - `docker` uses containers for real runs.
  - `integration_test` runs local with no containers.
  - `test` uses `data/ms/` toy inputs, which need Phase 1 data and a
    `data/ms/human_small.fasta` that the repository does not ship.

Full parameter reference: [`ms_pipeline/README.md`](ms_pipeline/README.md).

### 6.3 Phase 3 — RNA-seq pipeline

```bash
bash rna_pipeline/run_rnaseq.sh --input data/rna/samplesheet.csv --outdir results/rna/rnaseq
pixi run python rna_pipeline/validate_rnaseq_output.py
bash rna_pipeline/run_diffabundance.sh \
    --input     data/rna/samplesheet.csv \
    --matrix    results/rna/rnaseq/star_salmon/salmon.merged.gene_counts.tsv \
    --contrasts data/rna/contrasts.csv \
    --outdir    results/rna/diffabundance
```

Both wrappers accept `--profile`, `--dry-run` and `--help`. See
[`rna_pipeline/README.md`](rna_pipeline/README.md).

### 6.4 Phase 4 — ETL to layer bundles

```bash
# Protein layer (MSstats protein-level output)
pixi run python etl/clean_to_timeseries.py \
    --mode ms --study_type protein \
    --input results/ms/fold_changes.csv --baseline T0 \
    --out_prefix results/clean/protein/protein \
    --time-unit minutes --organism "Homo sapiens" --sample-enrichment none \
    --source-dataset STUDY001 --execution-mode real

# RNA layer (DESeq2 *.deseq2.results.tsv contrasts; Ensembl IDs stay primary)
pixi run python etl/clean_to_timeseries.py \
    --mode rna \
    --input results/rna/diffabundance/deseq2 --idmap data/idmap/ensembl_to_uniprot.tsv \
    --baseline T0 --out_prefix results/clean/rna/rna \
    --organism "Homo sapiens" --source-dataset STUDY001_RNA --execution-mode real

# Phospho layer (MSstatsPTM output from --phospho_route msstatsptm; always not_validated)
pixi run python etl/clean_to_timeseries.py \
    --mode phospho_site --estimand unadjusted \
    --input results/phospho/phospho_site_unadjusted.csv --baseline T0 \
    --out_prefix results/clean/phospho/phospho --time-unit minutes \
    --organism "Homo sapiens" --sample-enrichment phospho --source-dataset STUDY001
```

| Argument | Applies to | Default | Description |
|----------|------------|---------|-------------|
| `--mode ms\|rna\|phospho_site` | all | required | Input type |
| `--input PATH` | all | required | MSstats CSV, DESeq2 directory, or MSstatsPTM CSV |
| `--out_prefix PATH` | all | required | Bundle prefix (parent directory is created) |
| `--baseline LABEL` | all | `T0` | Baseline timepoint; contrasts must use it as reference |
| `--time-unit minutes\|hours\|days\|unknown` | all | `unknown` | Unit of bare labels such as `T60`; never inferred. Labels such as `T6h` carry their own unit |
| `--organism NAME` | all | `Homo sapiens` (synthetic only) | Required in real mode |
| `--source-dataset NAME` | all | `SYNTHETIC` | Rejected as a placeholder in real mode |
| `--execution-mode synthetic\|real` | all | `synthetic` | Provenance mode |
| `--study_type protein\|phospho` | `ms` | `protein` | `phospho` is rejected: MSstats protein output is never phospho |
| `--idmap PATH` | `rna` | — | Ensembl/UniProt/symbol crosswalk TSV (ignored with a warning for `ms`) |
| `--lfc-shrinkage VALUE` | `rna` | `unknown` | `none\|apeglm\|ashr\|normal\|unknown` |
| `--estimand unadjusted\|protein_adjusted` | `phospho_site` | required | Which MSstatsPTM model the input holds |
| `--sample-enrichment none\|phospho\|unknown` | `ms`, `phospho_site` | `unknown` | Recorded as `provenance.sample_enrichment`; a real protein layer requires `none` |

The ETL rejects the following input. Nothing is written when any of them occurs:

- duplicate `(feature, timepoint)` rows (they are never averaged);
- a measured contrast at the baseline timepoint (`TNF_T0 vs CTRL_T0`);
- a label without a contrast separator;
- a reference other than `--baseline`;
- differing condition prefixes (`TNF_T60 vs CTRL_T0`);
- two labels for the same physical time (`T60` and `T60m`);
- mixed explicit units;
- an empty result.

Timepoints are ordered by value, so `T30 < T60 < T120`.

For phospho input, the ETL also:

- writes `<prefix>_rejected_features.tsv` (one row per rejected input row:
  `source_site_id, Label, reason`);
- rejects multi-protein IDs, non-STY residues and invalid positions;
- rejects any canonical site key that has more than one source string, instead of
  merging them.

### 6.5 Phase 5 — database write and study assembly

```bash
# Write or upload one layer
pixi run python etl/db_write.py \
    --lfc_matrix  results/clean/protein/protein_logFC_matrix.csv \
    --padj_matrix results/clean/protein/protein_padj_matrix.csv \
    --study_id STUDY001 --layer protein --outdir results/db_local

# Assemble a study from one, two or three layer directories
pixi run python apps/api/scripts/ingest_study.py \
    --study_id STUDY001 \
    --protein-dir results/clean/protein \
    --rna-dir     results/clean/rna \
    --outdir      results/studies
```

**`db_write.py`**:

- It reads the `layer.json` and `feature_metadata.tsv` next to `--lfc_matrix`. You
  can override them with `--layer_json` and `--feature_metadata`. `--layer` must
  equal the bundle's `layer_id`.
- When `API_BASE_URL` and `API_TOKEN` are set, it POSTs a schema-2.0 JSON body to
  `/api/v1/studies/<id>/layers/<layer>`, with `NaN` sent as `null`.
- Otherwise it writes a local layer directory under `--outdir`. It refuses to
  overwrite an existing one.

**`ingest_study.py`**:

- Each `--protein-dir`, `--phospho-dir` and `--rna-dir` must contain exactly one
  bundle whose `layer_id` matches the flag.
- All inputs are validated before anything is written. The study is then built
  atomically, and an existing study directory is never overwritten.
- `--no-combined` skips the combined view.
- `--ms_dir` has been removed and exits with status 2 (see [§8](#8-migrating-legacy-msrna-studies)).

---

## 7. End-to-end orchestration: `run_pipeline.sh`

`run_pipeline.sh` runs Phases 1–5 for one study and records provenance in each
layer's `layer.json`.

```bash
bash run_pipeline.sh --help
bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
bash run_pipeline.sh --study-id STUDY001 --layer protein --execution-mode real --skip-phases 1,2 --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none
bash run_pipeline.sh --study-id STUDY001 --layer protein --execution-mode real --ms-time-unit hours --organism "Mus musculus" --ms-enrichment none --skip-phases 1,2
```

| Argument | Required | Description |
|----------|----------|-------------|
| `--study-id ID` | yes | PRIDE/GEO accession or internal study ID |
| `--layer protein` | yes | MS layer. `--layer phospho` exits with status 2 before any phase: there is no validated site-level route |
| `--execution-mode synthetic\|real` | no | Default `synthetic`. Real runs must also pass the three flags below |
| `--organism NAME` | real mode | Species (synthetic default `Homo sapiens`) |
| `--ms-time-unit minutes\|hours\|days` | real mode | Unit of the MS timepoint labels (e.g. `T60`) |
| `--ms-enrichment none\|phospho\|unknown` | real mode | Curator assertion about the MS acquisition; real runs need `none` |
| `--source-dataset NAME` | no | Recorded source dataset (default: the study ID) |
| `--skip-phases LIST` | no | Comma-separated phases to skip, e.g. `1,3` |
| `--dry-run` | no | Print commands without running them |

Missing real-mode flags stop the run before any phase starts.

Outputs, under the repository root:

| Path | Contents |
|------|----------|
| `results/ms/` | MSstats output (Phase 2) |
| `results/clean/protein/`, `results/clean/rna/` | Layer bundles (Phase 4) |
| `results/db_local/<study-id>/` | Local `db_write` output (Phase 5) |
| `results/studies/<study-id>/` | Assembled schema-2.0 study (Phase 5) |
| `logs/run_pipeline_<study-id>_<timestamp>.log` | Orchestration log (`LOG_DIR` overrides) |

Phase 5 refuses existing output directories, so a re-run for the same study ID needs
those directories moved first or a new study ID.

---

## 8. Migrating legacy `ms`/`rna` studies

Breaking changes in study schema 2.0:

1. `--ms_dir` and `prepare_study_dir(ms_dir=...)` are hard errors
   (`LegacyLayerError`, CLI exit status 2). Use `--protein-dir` (and `--phospho-dir`).
2. Study layout is v2: `protein/`, `phospho/`, `rna/` directories (no `ms/`). Each
   has its own `layer.json` and `feature_metadata.tsv`, and `study.json` carries
   `schema_version: "2.0"`.
3. RNA `feature_id` is the Ensembl gene ID. UniProt and symbol are crosswalk
   columns. There is no UniProt-keyed RNA mode.
4. `db_write.py` writes `layer.json` and `feature_metadata.tsv`, not `meta.json`.
5. The HTTP body sent by `db_write.py` is schema 2.0.
6. `run_pipeline.sh --layer phospho` exits with status 2.
7. `run_pipeline.sh` defaults to `--execution-mode synthetic`. Real runs need
   `--execution-mode real --ms-time-unit … --organism … --ms-enrichment none`.

Legacy v1 studies (`ms/` + `rna/` with an unversioned `study.json`) are never
modified. Read them with `apps.api.contracts.legacy.read_v1_study`, or write a
**new** v2 copy:

```bash
pixi run python -m apps.api.contracts.legacy \
    --src      studies/OLD_STUDY \
    --outdir   studies_v2 \
    --assert-protein-level \
    --note     "converted from v1; ms asserted protein-level by curator" \
    --organism "Homo sapiens"
```

The converter behaves as follows:

- `ms` becomes `protein` only with `--assert-protein-level`. It never creates
  `phospho`.
- v1 `rna` is converted only when its IDs are Ensembl; UniProt-keyed v1 RNA is
  rejected.
- `--organism` is required, because v1 never recorded it.
- The time unit is taken from labels that carry one (`T6h` → hours). Bare labels
  give `time_unit = unknown`.
- Converted layers are `execution_mode = synthetic` and `not_validated`. They record
  `derived_from`: the absolute source path plus SHA-256 hashes of every source file.

---

## 9. HPC storage, results and provenance

### 9.1 Storage model

```
raw_archive/  →  processing/  →  results/  →  database
  (ingest)      (active jobs)   (curated)     (Phase 5)
```

| Directory | Purpose | Lifecycle |
|-----------|---------|-----------|
| `raw_archive/` | Immutable input files, checksummed on ingest | permanent |
| `processing/` | Job scratch, staging, working directories | ephemeral |
| `results/` | Curated, versioned analysis outputs | permanent |
| `metadata/` | Dataset/analysis/job registries (CSV/YAML) | permanent |
| `manifests/` | Machine-readable file inventories | permanent |
| `logs/` | Scheduler and pipeline logs | permanent |
| `configs/` | Versioned parameter files | permanent |
| `references/` | Reference genomes, FASTA, annotations | permanent |

### 9.2 Versioned results

Results live under `hpc_storage/results/<PROJECT>/<DATASET>/<ANALYSIS>/<vX.Y.Z>/`:

```
<VERSION>/
├── qc/  summaries/  tables/  figures/  exports/  search/  quant/  reports/
├── provenance.yaml      # operator, git commit, command, inputs, status
├── run_manifest.json    # every file with size and SHA-256 (schema 1.0)
├── checksums.sha256     # sha256sum format
└── config_used.yaml     # parameters used for the run
```

Studies are usually exported under `exports/studies/<STUDY_ID>/`. The manifest hashes
every file, including `study.json`, `layer.json`, `feature_metadata.tsv` and
`rejected_features.tsv`, so tampering is detected by `sha256sum --check`.

### 9.3 Create, register, manifest, validate

```bash
pixi run python hpc_storage/scripts/create_project_structure.py \
    --project STUDY001 --dataset DATASET001 --analysis ANALYSIS001 --version v1.0.0 \
    --base-dir hpc_storage            # add --dry-run to preview

pixi run python hpc_storage/scripts/register_dataset.py \
    --dataset-id DATASET001 --project-id STUDY001 --sample-id HeLa_T0_rep1 \
    --condition T0 --replicate 1 --raw-file "${RAW_DIR}/STUDY001/DATASET001/file.raw"

A=hpc_storage/results/STUDY001/DATASET001/ANALYSIS001/v1.0.0
pixi run python hpc_storage/scripts/generate_manifest.py --analysis-dir "$A"
sha256sum --check "$A/checksums.sha256"
pixi run python hpc_storage/scripts/validate_results_tree.py --results-root "$A"
pixi run python hpc_storage/scripts/collect_provenance.py \
    --project-dir hpc_storage/results/STUDY001 --output hpc_storage/results/STUDY001/project_index.json
```

### 9.4 Release finalization

`finalize_release.py publish` turns a staged analysis into an immutable release. It:

1. validates the staged analysis and stamps provenance as `FINALIZED`;
2. regenerates the manifest and checksums;
3. writes an external digest ledger entry;
4. renames the release into place with no-replace semantics.

`verify` re-checks a published release against its ledger.

```bash
pixi run python hpc_storage/scripts/finalize_release.py publish \
    --source <staged analysis dir> --destination <release dir> --ledger-dir <ledger dir>
pixi run python hpc_storage/scripts/finalize_release.py verify \
    --destination <release dir> --ledger-dir <ledger dir>
```

Finalized releases and their ledger entries are never modified in place; changes go
into a new version. Details:
[`hpc_storage/docs/release_finalization.md`](hpc_storage/docs/release_finalization.md).

---

## 10. Testing and verification

| Suite | Command | What it covers |
|-------|---------|----------------|
| Unit | `pixi run python -m pytest tests/ -q` | Contracts, ETL, assembler, `db_write` local/HTTP parity (mocked), legacy converter, phosphosite keys, `run_pipeline.sh` gates and documented examples, HPC storage/finalization, R contrast check |
| Integration | `pixi run python -m pytest integration_tests/ -v` | Nextflow stub → ETL → db_write/assembler, three-layer study from stubs, HPC release manifest and tamper detection |
| Nextflow | `nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test` | MS pipeline orchestration with stubs, incl. the MSstatsPTM route and invalid-parameter failures |
| RNA wrappers | `bash rna_pipeline/run_rnaseq.sh --dry-run` and `bash rna_pipeline/run_diffabundance.sh --dry-run` | Command construction only |
| R syntax | `Rscript -e 'for (f in Sys.glob("ms_pipeline/bin/*.R")) invisible(parse(file=f))'` | Parse check (MSstats/MSstatsPTM need not be installed) |

Two tests in `tests/test_phase1.py` are skipped unless the Phase 1 raw MS and FASTQ
data have been downloaded.

**CI** (`.github/workflows/e2e_test.yml`) runs on every push and pull request in two
jobs:

- **Python regression tests:** `pytest tests/`.
- **MS Nextflow integration (stub):** nf-test, then the four integration test
  modules.

A stub run of the MS pipeline on the bundled synthetic fixtures needs no containers
and no MaxQuant/R. Use absolute paths, because relative fixture paths fail to stage:

```bash
F="$PWD/ms_pipeline/tests/fixtures/ms"
nextflow run ms_pipeline/main.nf -profile test,integration_test -stub-run \
    --raw_dir "$F" --fasta "$F/human_small.fasta" \
    --annotation "$F/annotation.csv" --contrasts "$F/contrasts.csv" \
    --outdir /tmp/chronos_stub_out
```

### Checklist before curating a real dataset

```
[ ] pixi run python -m pytest tests/ -q                       passes
[ ] pixi run python -m pytest integration_tests/ -q           passes
[ ] nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test          passes
[ ] bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run    exits 0
[ ] bash rna_pipeline/run_rnaseq.sh --dry-run                        exits 0
[ ] bash rna_pipeline/run_diffabundance.sh --dry-run                 exits 0
[ ] nextflow config ms_pipeline/main.nf -profile docker              no errors
[ ] docker info                                                      daemon running
[ ] hpc_storage/ tree created (create_project_structure.py)          confirmed
[ ] annotation/contrasts reviewed; protein input is a global (unenriched) acquisition
[ ] organism, time unit and source accession known for every layer
```

---

## 11. Logs and debugging

| Location | Content |
|----------|---------|
| `.nextflow.log` | Nextflow engine log (launch directory) |
| `work/<hash>/.command.{log,err,run}` | Per-process stdout, stderr, exact script |
| `<outdir>/reports/` | Nextflow report/timeline/trace (when `-with-*` flags are used) |
| `logs/run_pipeline_*.log` | `run_pipeline.sh` orchestration log |
| `hpc_storage/logs/pipeline/`, `hpc_storage/logs/scheduler/` | Long-term pipeline and SLURM logs |

```bash
grep -n "FAILED\|Error\|Caused by" .nextflow.log | tail -20   # find the failed task hash
cat work/<ab>/<hash>/.command.err                              # inspect it
nextflow run ms_pipeline/main.nf -profile docker -resume ...   # resume with the same params

pixi run python -m pytest tests/test_phase4.py -v --tb=long   # verbose Python test output
```

The Python CLIs (`clean_to_timeseries.py`, `db_write.py`, `ingest_study.py`, and
`apps.api.contracts.legacy`) print `error: <message>` and exit with status 2 on
contract, input or existing-output errors.

---

## 12. Cleanup policy

| Target | Tool | Safety |
|--------|------|--------|
| `processing/job_runs/` older than N days | `cleanup_processing.py --days N` | Dry-run by default; `PROTECTED` sentinel respected |
| `processing/scratch/`, `processing/staging/` | `cleanup_scratch.sh` | Dry-run by default; `PROTECTED` sentinel respected |
| Nextflow `work/` cache | `rm -rf work/` | Only after results are published and verified |

```bash
pixi run python hpc_storage/scripts/cleanup_processing.py --processing-dir hpc_storage/processing --days 14           # dry run
pixi run python hpc_storage/scripts/cleanup_processing.py --processing-dir hpc_storage/processing --days 14 --force   # execute
bash hpc_storage/scripts/cleanup_scratch.sh --processing-dir hpc_storage/processing                                          # dry run
bash hpc_storage/scripts/cleanup_scratch.sh --processing-dir hpc_storage/processing --force                                  # execute
```

Never delete `raw_archive/`, `results/` or `metadata/`.

---

## 13. Common workflows

**Validate the setup**

```bash
pixi run python -m pytest tests/ -q
bash run_pipeline.sh --study-id TEST001 --layer protein --dry-run
nextflow config ms_pipeline/main.nf -profile docker
```

**Stage and run one dataset**

```bash
pixi run python hpc_storage/scripts/create_project_structure.py \
    --project STUDY001 --dataset DATASET001 --analysis ANALYSIS001 --version v1.0.0 --base-dir hpc_storage
# Phases 1 and 2 only handle placeholders and are refused in real mode; put real
# MS results in place yourself and skip them.
# --ms-enrichment none asserts the MS input is an unenriched (global-proteome) acquisition
bash run_pipeline.sh \
    --study-id STUDY001 \
    --layer protein \
    --execution-mode real \
    --skip-phases 1,2 \
    --ms-time-unit minutes \
    --organism "Homo sapiens" \
    --ms-enrichment none
```

**Rerun with a new pipeline version**: create a new version directory, then point
`--outdir` at it. Never write into an existing version.

```bash
pixi run python hpc_storage/scripts/create_project_structure.py \
    --project STUDY001 --dataset DATASET001 --analysis ANALYSIS001 --version v1.1.0 --base-dir hpc_storage
nextflow run ms_pipeline/main.nf -profile docker \
    --raw_dir hpc_storage/raw_archive/STUDY001/DATASET001 \
    --fasta hpc_storage/references/human_uniprot_2024.fasta \
    --annotation hpc_storage/configs/STUDY001/DATASET001/annotation.csv \
    --contrasts hpc_storage/configs/STUDY001/DATASET001/contrasts.csv \
    --outdir hpc_storage/results/STUDY001/DATASET001/ANALYSIS001/v1.1.0
```

**Clean up after a verified run**: validate the results tree, dry-run
`cleanup_processing.py`, re-run it with `--force`, and only then remove `work/`
([§12](#12-cleanup-policy)).

---

## 14. Troubleshooting

| Symptom | Cause and fix |
|---------|---------------|
| `run_pipeline.sh` exits 2 with "--layer phospho is blocked" | Intended: there is no validated site-level route. Use `--layer protein`; site-level data comes only from the unvalidated MSstatsPTM route ([§6.2](#62-phase-2--ms-pipeline-nextflow)) |
| `run_pipeline.sh` stops: `--ms-time-unit` / `--organism` / `--ms-enrichment` required | Real mode needs all three; for a test, omit `--execution-mode real` (synthetic default) |
| `error: … measured contrast at baseline timepoint` / `contrast compares different conditions` / `mixed time units` | Fix the contrast labels or pass `--time-unit`; the ETL never guesses (see [§6.4](#64-phase-4--etl-to-layer-bundles)) |
| `error: … ms_dir is no longer supported` | Use `--protein-dir`; convert old studies with the legacy converter ([§8](#8-migrating-legacy-msrna-studies)) |
| `FileExistsError` / "refusing to overwrite" from `ingest_study.py` or `db_write.py` | Outputs are never overwritten; choose a new `--outdir` or study ID |
| Real-mode `ContractError` mentioning `SYNTHETIC`, `enriched`, `time_unit` or `Ensembl` | Supply the real `--source-dataset`, `--sample-enrichment none` (global run only), a time unit, or Ensembl RNA IDs |
| `msstats_compare.R` / `msstatsptm_compare.R` stops on contrasts | `Name` must be `<num time>_vs_<den time>` matching `Numerator`/`Denominator` |
| Nextflow: "No .raw files found in directory" | `--raw_dir` must contain `.raw` files (`ls "$RAW_DIR"/*.raw`) |
| Nextflow stub run fails to stage inputs | Pass absolute paths (see [§10](#10-testing-and-verification)) |
| Nextflow task runs out of memory | Raise the process memory in a custom config, e.g. `process { withName: MAXQUANT { memory = '64 GB' } }`, passed with `-c custom.config` |
| Docker unavailable | Only `docker`, `test` and `integration_test` profiles exist; add an Apptainer/Singularity profile to `ms_pipeline/nextflow.config` for real runs. Tests need no containers |
| SLURM cluster | Add a profile with `process.executor = 'slurm'` (queue, memory, cpus, time) to `ms_pipeline/nextflow.config` and run with `-profile docker,slurm` |
| RNA-seq QC validation fails | Inspect `results/rna/rnaseq_qc_pass.json` and the samplesheet FASTQ paths |
| `validate_results_tree.py` exits non-zero | Run `generate_manifest.py` first and check that the pipeline completed |

---

## 15. Further reading

- [`docs/architecture/three-layer-contract.md`](docs/architecture/three-layer-contract.md): three-layer contract and scientific rules
- [`docs/superpowers/specs/2026-11-21-three-layer-migration-design.md`](docs/superpowers/specs/2026-11-21-three-layer-migration-design.md): approved migration design
- [`ms_pipeline/README.md`](ms_pipeline/README.md): MS pipeline parameters and outputs
- [`rna_pipeline/README.md`](rna_pipeline/README.md): RNA-seq wrappers
- [`hpc_storage/README.md`](hpc_storage/README.md), [`hpc_storage/scripts/README.md`](hpc_storage/scripts/README.md): HPC framework and scripts
- [`hpc_storage/docs/naming_conventions.md`](hpc_storage/docs/naming_conventions.md), [`hpc_storage/docs/SOP_hpc_usage.md`](hpc_storage/docs/SOP_hpc_usage.md), [`hpc_storage/docs/release_finalization.md`](hpc_storage/docs/release_finalization.md)
- [`ChronosForge_Curation_Reference.md`](ChronosForge_Curation_Reference.md): curation reference
