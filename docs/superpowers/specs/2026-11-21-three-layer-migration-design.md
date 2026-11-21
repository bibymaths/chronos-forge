# Three-layer study model (protein / phospho / rna) — approved design

Status: approved 2026-11-21 (plan review). Baseline `main@dc2d488`. Inputs:
`docs/architecture/three-layer-contract.md`, `docs/plans/three-layer-migration-brief.md`, `CLAUDE.md` invariants.
This is a software-contract design; nothing here asserts that any statistical output is scientifically validated.

## 1. Intent

Replace the `ms`/`rna` study assembler with three distinct, versioned assay layers — `protein`, `phospho`
(phosphosite; display label "Phosphosite abundance"), `rna` — sharing one contract across the ETL, the study
assembler, `db_write.py` (local + HTTP) and HPC releases. Each layer carries typed feature identity, per-layer
time/baseline/statistics provenance, and explicit synthetic/real status.

**Non-goals:** biological integration of layers; real-data validation of MSstats/MSstatsPTM/DESeq2 numerics;
changes to HPC `run_manifest.json` schema or finalization; mutation of any existing study or release.

**Anti-goals (failure even if tests pass):** protein statistics appearing under `phospho`; RNA Ensembl IDs
replaced or averaged; baseline placeholders indistinguishable from measured values; `T60` and `T6h` treated as
the same time; a phospho layer marked validated/real without a site-level statistical route and validation record.

## 2. Audit summary (observed)

- `msstats_format.R` calls the same protein-level `MaxQtoMSstatsFormat()` in both branches; the sites table is
  read and discarded. No site-level statistics exist anywhere.
- `run_pipeline.sh --layer phospho` labels protein-level MSstats output as `phospho` (invariant-1 violation).
- `clean_to_timeseries.py`: RNA `feature_id = uniprot.fillna(ensembl)`; `pivot_table(aggfunc="mean")` averages
  duplicates (incl. many Ensembl → one UniProt); lexical timepoint sort; unflagged baseline 0/1 rows.
- `prepare_study_dir` (`ms/`, unversioned `study.json`), `db_write._write_local` (`meta.json`), and the HTTP payload
  are three different shapes; HTTP payload serialises NaN as invalid JSON.
- `run_pipeline.sh` never calls the assembler; Phase 2 test-profile outdir ≠ Phase 4 input path.
- HPC: `generate_manifest.py` hashes all files (`rglob`), `verify_release_integrity` rejects unregistered files ⇒
  new metadata files are covered with no HPC code change. `finalize_release.py` is test-only wired.
- R packages MSstats/MSstatsConvert/MSstatsPTM are not installed locally; only stub runs are possible.

## 3. Decisions

| # | Decision | Chosen |
|---|---|---|
| Q1 | Legacy `ms_dir` / `--ms_dir` | **Hard error** (`LegacyLayerError`) pointing to `--protein-dir` and the v1→v2 converter. v1 studies on disk remain readable via a read-only reader + converter. |
| Q2 | RNA primary ID | **Ensembl gene ID by default**; UniProt/symbol crosswalk in `feature_metadata.tsv`; no legacy UniProt mode. |
| Q3 | Phospho scope | **Contract + validator + synthetic tests, and an MSstatsPTM Nextflow/R scaffold** (stub-tested, syntax-checked only, labelled unvalidated). |
| Q4 | `run_pipeline.sh --layer phospho` | **Hard error** (exit 2). |
| — | Schema tooling (my call) | stdlib dataclasses + explicit validators; no new dependency. |
| — | Combined view (my call) | Emitted by default (`--no-combined` to skip), `protein:`/`phospho:`/`rna:` prefixes, NaN kept, labelled non-integrated in `study.json`. |
| — | `db_write` local output (my call, follows Q1's clean-break stance) | Writes `layer.json` + `feature_metadata.tsv`; `meta.json` is no longer written (documented breaking change). |

### Approaches considered (Q1)

1. Frozen v1 writer + converter — least disruption, two writers to maintain.
2. `ms_dir` alias → `protein` — silently changes on-disk output for existing callers.
3. **Hard error (chosen)** — one writer, explicit failure; existing `--ms_dir` scripts must migrate.

## 4. Contract

### 4.1 Module `apps/api/contracts/` (stdlib only)

- `layers.py`: `LAYER_IDS = ("protein","phospho","rna")`; per-layer fixed `measurement_type`
  (`protein_abundance`, `phosphosite_abundance`, `gene_expression`), `assay` (`proteomics`, `phosphoproteomics`,
  `rnaseq`), `feature_id_namespace` (`uniprot_or_protein_group`, `site_key_v1`, `ensembl_gene`). Frozen dataclasses
  `LayerMeta`, `StudyMeta` with `to_dict()` / `from_dict()` (unknown keys rejected). `LAYER_SCHEMA_VERSION =
  STUDY_SCHEMA_VERSION = "2.0"` (independent of HPC `run_manifest.json` `"1.0"`).
- `validate.py`: `validate_layer(meta, lfc, padj, feature_md) -> list[str]`; `validate_study(study, layers) ->
  list[str]`; `ContractError(problems)` raised by `require_valid(...)`. All problems are collected before raising.
- `phosphosite.py`: parse/build site keys (§4.4).
- `legacy.py`: v1 reader and v1→v2 converter (§6).

### 4.2 `layer.json` (schema 2.0)

Required: `schema_version`, `layer_id`, `measurement_type`, `assay`, `feature_id_namespace`, `organism`,
`time_unit` (`minutes|hours|days|unknown`), `timepoints` (ordered labels, baseline first), `time_values` (numeric,
same order, `null` if unknown), `source_contrast_labels` (timepoint → original contrast label; baseline → `null`),
`baseline` `{label, logFC:"derived_zero", padj:"not_tested_placeholder_one", inserted_by:"etl"}`,
`contrast` `{log_base:2, direction:"numerator_vs_denominator"}`, `statistical_method`, `estimand` (phospho only:
`site_abundance_unadjusted|site_abundance_protein_adjusted`; `null` otherwise), `lfc_shrinkage` (rna:
`none|apeglm|ashr|normal|unknown`; `null` otherwise), `missing_data` `{logFC:"NaN = not estimated",
padj:"NaN = not tested or filtered"}`, `source_dataset`, `execution_mode` (`synthetic|real`),
`scientific_validation` (`not_validated|validated`), `validation_record` (`null` or non-empty string),
`feature_metadata_file`, `provenance` `{generator, git_commit, inputs:{basename: sha256}}`.

### 4.3 `feature_metadata.tsv`

Common columns: `feature_id, source_id, id_namespace, mapping_status, provenance`. Plus:

- protein: `protein_ids` (verbatim, `;`-joined), `is_protein_group` (`true|false`), `gene_names` (may be empty).
  `mapping_status ∈ {unique, protein_group}`. Groups are never split or collapsed.
- phospho: `protein_accession, isoform, residues, positions, multiplicity, localization_prob, localization_class,
  source_site_id, global_protein, organism`. `residues`/`positions` are `;`-joined for multi-site features.
  `localization_prob` empty and `localization_class = "not_reported_by_source"` when the source does not report it.
  `mapping_status ∈ {site_assigned_unfiltered_localization}` (renamed from `site_resolved` in the final fix wave: MaxQuant best-localization assignments, no localization-probability filter applied).
- rna: `ensembl_gene_id, gene_symbol, uniprot_crosswalk` (`;`-joined), `crosswalk_status ∈ {unique, multiple, none}`,
  `shared_uniprot` (`true` when the UniProt is also mapped from another Ensembl gene).

### 4.4 Phosphosite key

MSstatsPTM encodes sites in `Protein` as `<accession>_<residue><position>[_<residue><position>…]`, positions
zero-padded (e.g. `Q9UHD8_K028`, `P09938_S15_S22`) — confirmed in the MSstatsPTM 2.14 vignette.
Canonical `feature_id` = `<accession>[-<isoform>]_<R><pos>[_<R><pos>…]`, residues ∈ {S,T,Y}, integer positions
without padding, sites ordered by position; `multiplicity` = number of sites. `source_site_id` keeps the verbatim
source string. Rejected (written to `<prefix>_rejected_features.tsv` with reason, never keyed): multi-protein IDs
(`;`), non-STY residues, non-positive/non-integer positions, malformed accessions, duplicate canonical keys.

### 4.5 Matrix and value rules

- logFC/padj/feature_metadata share the same ordered index; `feature_id` unique within the layer.
- Matrix columns `logFC_<tp>` / `padj_<tp>` in exactly `layer.timepoints` order; no sorting downstream.
- padj finite in [0,1] or NaN; logFC finite or NaN; ±inf rejected; NaN never coerced.
- Baseline column must be exactly 0 (logFC) / 1 (padj) for every feature and declared in `layer.baseline`.
- Timepoints: ETL parses `T<number><unit?>` (`m|min` minutes, `h` hours, `d` days; bare number = `--time-unit`).
  Mixed units within a layer, or unparseable labels, raise. Order by numeric value.
- `execution_mode="real"` rejects placeholders (`NOT_ESTABLISHED`, `REQUIRED_*`, `time_unit="unknown"`,
  empty `source_dataset`).
- `scientific_validation="validated"` requires a `validation_record`; `phospho` may not be `validated` in this
  migration (hard-coded guard, test-pinned).

### 4.6 `study.json` (schema 2.0)

`schema_version`, `study_id`, `created`, `layers{<id>: {path, features, timepoints, time_unit, execution_mode,
logFC_range}}`, `integration{status ∈ not_assessed|compatible|partially_compatible|incompatible, reason,
evidence[]}` (default `not_assessed`; `compatible` requires non-empty evidence **and** equal organism and
`time_unit` across layers), `combined` `{view_type:"block_diagonal_union", integrated:false, note}` or `null`.

## 5. Components

- **ETL `etl/clean_to_timeseries.py`**: `--mode ms|rna|phospho_site`. `ms --study_type phospho` → error. New flags
  `--organism --time-unit --source-dataset --execution-mode --estimand --lfc-shrinkage`. Duplicate
  (feature, contrast) → error. Writes `<prefix>_{logFC_matrix.csv,padj_matrix.csv,feature_metadata.tsv,layer.json}`.
  MS `--idmap` accepted but warned as unused.
- **Assembler `apps/api/scripts/ingest_study.py`**: `prepare_study_dir(study_id, outdir, *, protein_dir=None,
  phospho_dir=None, rna_dir=None, combined=True, ms_dir=None)`; non-None `ms_dir` → `LegacyLayerError`. One
  `_load_layer()` loop over `LAYER_IDS`; each input dir must contain exactly one of each of the four sidecars;
  sidecar `layer_id` must equal the flag. CLI `--protein-dir --phospho-dir --rna-dir --no-combined`; `--ms_dir`
  parsed only to raise. Refuses to write into an existing study directory.
- **`etl/db_write.py`**: `--layer_json` (default: discovered beside `--lfc_matrix`); `--layer` must equal sidecar.
  Shared `build_layer_payload()` used for both local write and HTTP body (`schema_version:"2.0"`, NaN → `null`).
- **Nextflow MSstatsPTM scaffold**: `params.phospho_route = 'none' | 'msstatsptm'`; new `MSSTATS_PTM` process
  (`modules/msstatsptm.nf`, container `quay.io/biocontainers/bioconductor-msstatsptm:2.12.0--r45ha27e39d_0`),
  `bin/msstatsptm_compare.R` using `MaxQtoMSstatsPTMFormat(evidence, annotation, fasta_path, mod_id, …)` →
  `dataSummarizationPTM` → `groupComparisonPTM`, writing `phospho_site_unadjusted.csv` (`PTM.Model`) and, only when a
  global-profiling evidence + proteinGroups + protein annotation are supplied, `phospho_site_adjusted.csv`
  (`ADJUSTED.Model`). Per the manual, `sites_data` (Phospho (STY)Sites.txt) is only for TMT and "not recommended";
  the route uses `evidence.txt`. Signatures are from the 2.14.0 manual; the pinned container is 2.12.0 — argument
  compatibility is **unverified**. `msstats_format.R`'s phospho branch becomes an explicit protein-only no-op.
- **`run_pipeline.sh`**: `--layer phospho` → exit 2; Phase 4 passes metadata flags; Phase 5 runs `db_write` with
  `--layer_json` and the assembler with `--protein-dir/--rna-dir`; Phase 2/4 `fold_changes.csv` path aligned.
- **HPC**: unchanged code; new tests prove v2 metadata files are hashed and tamper-detected.

## 6. Compatibility and migration

Breaking (documented in README "Migration to study schema 2.0"): `--ms_dir`/`ms_dir=` error; study layout v2;
RNA `feature_id` Ensembl; `db_write` writes `layer.json` not `meta.json`; HTTP body schema 2.0;
`run_pipeline.sh --layer phospho` errors.

Legacy: `read_v1_study(path)` (read-only; detects unversioned `study.json` + `ms/`/`rna/`).
`migrate_v1_to_v2(src, dest, *, assert_protein_level, provenance_note)` writes a **new** directory only (refuses
existing/overlapping dest), maps `ms → protein` only with `assert_protein_level=True`, never creates `phospho`,
converts `rna` only if its IDs are Ensembl (UniProt-keyed v1 RNA is rejected — the original Ensembl IDs are not
recoverable), records `derived_from{schema_version:"1", path, files:{relpath: sha256}}`, and sets
`time_unit="unknown"`, `execution_mode="synthetic"`, `scientific_validation="not_validated"`. Baseline rows are
detected (all-0/all-1 columns named as baseline) or rejected.

## 7. Testing

Test-first per slice; all synthetic in `tmp_path`; HTTP mocked with `responses`. Acceptance per contract §7:
all 7 layer combinations; same UniProt in protein and RNA crosswalk stays separate; two sites of one protein stay
separate; duplicates/ambiguity/protein groups/multi-mapping/bad residue/position/invalid padj/mismatched
timepoints/index order rejected; NaN preserved; baseline flagged; mixed units never `compatible`; v1 unchanged
after conversion; db_write local/API parity; run_pipeline phospho gate; nf-test stubs incl. the new route; HPC
manifest/tamper tests for new metadata files.

## 8. Left to the builder

File-internal helper structure; exact error wording (tests match on stable substrings); fixture values.
