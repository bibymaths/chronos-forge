# ChronosForge — Claude Code repository instructions

## Mission and scope

ChronosForge (`bibymaths/chronos-forge`) curates MS proteomics, phosphoproteomics, and RNA-seq data into reproducible, versioned research outputs. This repository uses Python 3.12 (`uv`/`uv.lock`), Nextflow DSL2, R/MSstats, synthetic CI fixtures, and an HPC results/provenance framework. The current migration replaces the study assembler's legacy `ms`/`rna` model with distinct **`protein`**, **`phospho`** (phosphosite), and **`rna`** layers.

Read `docs/architecture/three-layer-contract.md` and `docs/plans/three-layer-migration-brief.md` before changing the multi-omics data model. Treat these as migration design requirements, then verify every implementation assumption in the actual source and tests.

## Repository map (inspect before editing)

- `apps/api/scripts/ingest_study.py`: schema-2.0 study assembly from `protein`/`phospho`/`rna` layer bundles (`--protein-dir`/`--phospho-dir`/`--rna-dir`) and the non-integrated `combined/` view; `--ms_dir` is a hard error (legacy v1 studies: `python -m apps.api.contracts.legacy`). Shared layer contract lives in `apps/api/contracts/`.
- `etl/clean_to_timeseries.py`: MSstats (`--mode ms`, protein only), MSstatsPTM (`--mode phospho_site`, site-level, always `not_validated`) and DESeq2 (`--mode rna`) to validated 4-file layer bundles (`*_logFC_matrix.csv`, `*_padj_matrix.csv`, `*_feature_metadata.tsv`, `*_layer.json`); RNA keeps Ensembl gene IDs as primary with the UniProt crosswalk in metadata; numeric timepoint ordering; no silent aggregation.
- `etl/db_write.py`: API/local ingestion of one layer bundle via the shared contract; local output is a `layer.json` layer dir (no `meta.json`), HTTP body is schema 2.0 built by the same `build_layer_payload()`.
- `ms_pipeline/main.nf`, `ms_pipeline/modules/*.nf`, `ms_pipeline/bin/*.R`: MS pipeline, MaxQuant, and MSstats.
- `rna_pipeline/`: nf-core wrappers, sample design, and RNA QC.
- `run_pipeline.sh`: top-level phase orchestration and CLI assumptions.
- `hpc_storage/scripts/`: manifests, SHA-256 verification, release validation, atomic finalization, external digest ledger.
- `tests/`, `integration_tests/`, `ms_pipeline/tests/`: unit, cross-phase, and nf-test suites.
- `.github/workflows/e2e_test.yml`: CI entry point.

## Scientific invariants (non-negotiable)

1. **Three layers mean three assays, not three labels for the same numbers.** Protein abundance, site-specific phosphorylation abundance, and RNA abundance are distinct measurements. Never copy protein logFC/padj into a phospho layer.
2. `phospho` is the canonical stored layer key for *phosphosite* data (matches the existing `db_write.py` interface). Display terminology may say “phosphosite”. Do not invent a fourth `phosphosite` storage layer or silently alias it without explicit, tested compatibility rules.
3. Inspect `ms_pipeline/bin/msstats_format.R` before claiming phosphosite quantification: both current branches call the same protein-level formatter. An optional MaxQuant `Phospho (STY)Sites.txt` is **not**, by itself, site-level group comparison evidence. Real phospho output must be gated on an independently validated site-level statistical route.
4. Preserve `feature_id` uniqueness *within each layer*. For protein use an evidenced protein/protein-group ID; for phospho use an unambiguous site-level key with protein accession, residue, position, isoform/ambiguity context as available; for RNA use a stable gene ID (prefer Ensembl as primary). Crosswalks (e.g. RNA gene ↔ UniProt protein) belong in metadata, not as a silent replacement of the primary identifier.
5. Preserve source identifiers and mapping provenance; do not collapse protein groups, multiply mapped genes, phosphosite isoforms, or ambiguous localization silently. Reject or flag ambiguous cases, and test them.
6. Preserve each layer's original timepoint labels, time units, baseline definition, treatment, sample/replicate context, and statistical method. Do not interpret `T60` and `T6h` as the same time. Do not claim that the existing block-diagonal combined matrix constitutes biological integration.
7. Baseline `logFC=0` and `padj=1` inserted by ETL are **derived placeholders**, not real differential tests. Record baseline derivation and missing-data semantics. Never turn NaN into zero by default.
8. Synthetic/stub outputs must be marked `synthetic`/`test` and never presented as experimentally validated. In particular, `-stub-run` tests check orchestration/contracts, not MSstats, MaxQuant, or DESeq2 numerical validity.
9. Preserve legacy `ms` studies as historical records. Prefer explicit, tested read compatibility or migration to a *new* version rather than in-place mutation. Do not silently infer a phospho layer from old `ms` data.
10. Never modify finalized HPC releases or their external digest ledger in place. Changes produce a new version through the existing finalization workflow.

## Engineering process

- Start with an audit of exact call sites, CLI options, schema consumers, fixtures, and tests. Distinguish observed behavior from proposals. Prefer small cohesive modules with type hints and explicit contracts over broad rewrites.
- For nontrivial changes, propose a design and staged plan before implementation. If Superpowers is installed, use its brainstorming, writing-plans, TDD, verification, and review workflows. Do not duplicate the Superpowers plugin in this repo.
- Implement test-first, in small vertical slices. Keep existing tests green. Report exact commands, counts, skipped tests, and scientific scope; do not assert success without logs.
- Confirm compatibility for `prepare_study_dir(...)`, CLI `--protein-dir`/`--phospho-dir`/`--rna-dir` (and the deliberate `--ms_dir`/`ms_dir=` hard error), `db_write.py --layer`, the schema-2.0 API payload, the legacy v1 converter, manifests, and `run_pipeline.sh` (`--layer phospho` deliberately exits 2). Changes to legacy behavior must be documented and tested, not assumed.
- Update user docs, test fixtures, CLI help, and CI as part of the corresponding implementation slice, not as a large afterthought.
- Avoid new dependencies unless clearly justified; pin with `uv.lock` if added. Keep Python 3.12 compatibility.
- Do not introduce new HPC scheduler/container requirements for tests. On the university host, Apptainer and SLURM may be unavailable. Existing local Nextflow `-stub-run` and Python tests are the default verification path.
- Do not run destructive cleanup, overwrite real `data/`, mutate published `studies/`/`hpc_storage/results/`, or perform external API writes without explicit user approval. Use `tmp_path` for tests.
- Before committing, show `git status`, `git diff --check`, tests and changed files. Do not push/merge unless explicitly requested.

## Verification commands

```bash
uv run --locked python -m pytest tests/ -q
uv run --locked python -m pytest integration_tests/ -v --tb=short
nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test --verbose
bash rna_pipeline/run_rnaseq.sh --dry-run
bash rna_pipeline/run_diffabundance.sh --dry-run
git diff --check
```

Run nf-test only when installed; if unavailable, report it as unverified rather than claiming a pass. If tests use local Nextflow, check availability with `command -v nextflow` first.

## Completion report format

Briefly state: changed files; scientific/data contract decisions; explicit migration/compatibility behavior; test commands with outcomes; remaining unvalidated scientific computations; and risks/blockers. Never conflate a green synthetic CI run with real data analysis validation.
