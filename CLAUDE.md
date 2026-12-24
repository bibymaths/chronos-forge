# ChronosForge: Claude Code repository instructions

## Mission and scope

ChronosForge (`bibymaths/chronos-forge`) is the raw-data front end of the PhosKinTime ecosystem. The `chronosforge` package (`src/chronosforge/`) reads a study file (`studies/<id>.toml`), runs public pipelines (nf-core/fetchngs, FragPipe headless, MaxQuant, bigbio/quantms, bigbio/quantmsdiann, nf-core/rnaseq) on raw MS and RNA-seq files, records exactly what ran, and hands over files that ptmcurve can read. It computes no statistics, fold changes, identifier mappings or imputation. Read `docs/DESIGN.md` first; `docs/checked.md` records every fact checked against a primary source and when.

The environment is pixi (`pixi.toml`, `pixi.lock`): Python 3.12, Nextflow, Java 17 and mamba. On the development server there is no container engine and no root; quantms and quantmsdiann are dry-run only there.

## Repository map (inspect before editing)

- `src/chronosforge/`: the package. `Raw` (steps `check`, `fetch`, `phospho`, `protein`, `mrna`, `adopt`, `exports`, `release`, `status`), the study-file schema and loader, design readers (SDRF, sample sheet), engines (one module per pipeline: builds the command, never runs our own Nextflow or R), the step ledger (sha256 of inputs, parameters, versions), the mRNA long-table writer, and provenance/release via `hpc_storage`.
- `studies/`: study files (`*.toml`) and their design files. Run outputs never go here.
- `hpc_storage/scripts/`: manifests, SHA-256 verification, release validation, atomic finalisation, external digest ledger. Keep its tests green.
- `tests/`: offline tests on invented files marked as invented. Live tests are marked `live` and skipped by default.
- `docs/`: one page per step, the study-file reference, `PILOT.md`, `not-validated.md`, `DESIGN.md`, `checked.md`. `examples/my_raw.py` is the seven-line script.
- Legacy: the old pipeline (`ms_pipeline/`, `run_pipeline.sh`, `rna_pipeline/`, `etl/`, `apps/`, `data/`) was removed; its last state is the tag `v0.1.0-legacy`. Its known defects are listed in `docs/checked.md`; do not restore or build on it.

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


## Rules for the front end

- Never invent an accession, design, time, unit, version, parameter, checksum or result. Check pipeline parameters in that release's `nextflow_schema.json` and docs, and dataset facts in the dataset's own record; add what you checked and when to `docs/checked.md`. What you cannot check is marked unverified.
- No Nextflow or R code of our own. Python builds the command, runs it and reads the outputs.
- Nothing is assumed silently: a missing time unit, enrichment, organism or replicate is an error that names the file and field. Nothing is dropped silently: every unusable run, gene or row is counted with its reason.
- Phospho-enriched and unenriched runs stay separate. A protein layer never comes from enriched runs.
- Every command is shown before it runs; the pipeline's own progress output stays visible.
- Never download a licensed tool (FragPipe, MSFragger, MaxQuant, DIA-NN) or accept its licence on the user's behalf; its path comes from the study file.
- The invariants above that name `ms_pipeline/bin/msstats_format.R`, `db_write.py`, the schema-2.0 layers or `run_pipeline.sh` apply to the legacy code at `v0.1.0-legacy` only; their scientific content (separate assays, no copied values, unique ids, no silent zeros) applies everywhere.

## Engineering process

- Start with an audit of exact call sites, CLI options, schema consumers, fixtures, and tests. Distinguish observed behavior from proposals. Prefer small cohesive modules with type hints and explicit contracts over broad rewrites.
- For nontrivial changes, propose a design and staged plan before implementation. If Superpowers is installed, use its brainstorming, writing-plans, TDD, verification, and review workflows. Do not duplicate the Superpowers plugin in this repo.
- Implement test-first, in small vertical slices. Keep existing tests green. Report exact commands, counts, skipped tests, and scientific scope; do not assert success without logs.
- Confirm compatibility for the study-file schema, the `Raw` methods and their return values, `exports()` columns, the ptmcurve long-table and design formats (`docs/checked.md`), and `hpc_storage` manifests and ledgers. Changes to legacy behaviour must be documented and tested, not assumed.
- Update user docs, test fixtures, CLI help, and CI as part of the corresponding implementation slice, not as a large afterthought.
- Avoid new dependencies unless clearly justified; pin with `pixi.lock` if added. Keep Python 3.12 compatibility.
- Do not introduce scheduler or container requirements for tests. On the development server there is no container engine (`unshare -Ur true` fails) and no SLURM. Offline Python tests are the default verification path.
- Do not run destructive cleanup, overwrite real `data/`, mutate published `studies/`/`hpc_storage/results/`, or perform external API writes without explicit user approval. Use `tmp_path` for tests.
- Before committing, show `git status`, `git diff --check`, tests and changed files. Do not push/merge unless explicitly requested.

## Verification commands

```bash
pixi run lint
pixi run typecheck
pixi run test            # offline; never downloads or runs a pipeline
pixi run docs
pixi lock --check        # pixi.lock is up to date
git diff --check
```

Live tests (`pytest -m live`) and pipeline test profiles are run only when the user asks. Report them as what they are: a pipeline's own test profile or `-stub-run` checks wiring, not the science.

## Completion report format

Briefly state: changed files; scientific/data contract decisions; explicit migration/compatibility behavior; test commands with outcomes; remaining unvalidated scientific computations; and risks/blockers. Never conflate a green synthetic CI run with real data analysis validation.
