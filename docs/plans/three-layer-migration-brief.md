# Implementation brief: independent protein / phospho / RNA layers

**Purpose:** Paste the launch prompt below into Claude Code after installing the project files and Superpowers. This is the requested implementation work, not a claim that implementation has already happened.

## Goal

Migrate ChronosForge from a study assembler hard-coded to `ms`/`rna` into a scientifically defensible, versioned 3-layer study model with separate `protein`, `phospho` (phosphosite), and `rna` data. Preserve legacy read/migration behavior and release cryptographic integrity. Do not mislabel protein statistics as phosphosite statistics.

## Work packages and expected gates

### Gate A — Baseline and gap audit (no edits)

- Read repo layout, active branch, `git status`, test results, current code and docs. Identify all consumers of `ms` keys, files, CLI flags, `ProteinName`, `feature_id`, RNA Ensembl-to-UniProt mapping, and study manifest fields; include scripts, tests and UI/API callers.
- Confirm what the R/MaxQuant path genuinely computes (protein only, site-level, or ambiguous). Record the gap; do not infer functional phospho calculations from optional MaxQuant sites output.
- Write a file-by-file impact matrix. Note whether release finalizer is wired and whether changes would mutate historical release artifacts.
- Propose a compact design, legacy compatibility policy, and a scientifically valid phased implementation. Use Superpowers brainstorming/writing-plans if installed. Do not start extensive implementation until a design is agreed.

### Gate B — Versioned, validated layer model (test-first)

- Create a small shared schema/validator for canonical keys `protein`, `phospho`, `rna`, with typed feature identity metadata, per-layer contrast/timepoint and source information, explicit missingness and baseline policy.
- Treat the `study.json` schema version separately from HPC release manifests. Define handling of missing layers, order, dataset provenance, and integration compatibility.
- Negative tests for malformed metadata, duplicated IDs, invalid padj, NaN semantics, and timepoint inconsistencies.

### Gate C — Assembler, CLI, and API/local parity

- Refactor `apps/api/scripts/ingest_study.py` with reusable layer iteration, no duplicate copy/pivot logic. Accept all 1/2/3-layer combinations via flags or a versioned layer manifest. Preserve or explicitly deprecate the `ms_dir` argument with tested compatibility.
- Refactor `etl/db_write.py` to use the exact shared schema for local JSON and mocked HTTP, avoiding an unimplemented server assumption.
- Audit `run_pipeline.sh`, README, release exports, and all existing consumers and fixtures.
- New combined view must use `protein:`, `phospho:`, `rna:` prefixes and remain *visibly non-integrated* unless biological alignment is actually established.

### Gate D — Real feature identity in ETL and phosphosite boundary

- Preserve Ensembl gene IDs as RNA primary identities; put UniProt mapping in metadata; version changed outputs rather than rewriting historical results.
- Preserve protein versus protein-group evidence; no silent group→unique-protein mapping.
- Add a site-resolved input contract and synthetic tests for distinct sites of the same protein, localization ambiguity, isoforms, residue/position, and source site IDs.
- **Separately** design and, if supported by validated method + source data, implement a legitimate site-level differential statistical pipeline. Do not output a `phospho` layer as real when only `ProteinName` group comparisons exist. State this as a blocker if necessary.

### Gate E — Migration and provenance

- Add a versioned v1 `ms` → v2 `protein` converter only for empirically protein-level records; reject ambiguous `ms` data and never infer `phospho`.
- Ensure study.json/layer.json/feature metadata are included in `hpc_storage` manifests, checksums and the release ledger. No mutation of finalized versions or ledgers.
- Add explicit biological compatibility statuses and complete data provenance.

### Gate F — CI, docs, and acceptance

- Run targeted and full tests, Nextflow synthetic stubs, RNA dry-run, and HPC release/finalization tests without SLURM/Apptainer/sudo or real dataset downloads.
- Update docs, CLI help, fixtures, CI workflow and examples in the same branches as changes.
- Request read-only `omics-science-reviewer` review and address findings.
- Present a concise report: modified files, canonical schema, compatibility changes, tests with exact results, and scientific caveats. Do not push/merge without explicit request.

## Launch prompt for Claude Code

> Read `CLAUDE.md`, `docs/architecture/three-layer-contract.md`, and this implementation brief. I want you to migrate ChronosForge to independent protein, phosphosite (`phospho`), and RNA layers, following the project's scientific invariants. First audit the actual code, identify the current limitations and call sites, and give me a design with staged test-first tasks and an explicit backwards-compatibility policy. Use the Superpowers brainstorming and writing-plans workflows if installed; otherwise follow the same design-review and TDD gates. Do not claim phosphosite statistics exist merely because the MaxQuant site table is optional: establish a real site-level data route or isolate it as a blocked scientific milestone. After I approve the design, implement small slices with focused and full tests, verify local/API contract parity and HPC release integrity, and request the omics-science-reviewer before completion. No destructive cleanup, real API writes, or overwriting finalized releases. Avoid invented results. Start with a read-only audit and a concrete impact matrix; do not edit yet.

For execution after plan approval, tell Claude to **follow the approved plan** and `/three-layer-migration` skill, reviewing each slice. Use `/validate-omics-contract` manually at completion. Do not paste `/plugin` commands into Bash; they are commands inside the interactive `claude` prompt.
