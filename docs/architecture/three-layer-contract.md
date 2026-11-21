# ChronosForge multi-omics layer contract — proposed v2 study schema

**Status:** implemented as software contract on branch feat/three-layer-layers; phosphosite statistics unvalidated. Consult the repository at the current commit before editing. **Do not call the phosphosite pathway scientifically validated.** This document describes the target **study** data model; it does not change the separate HPC `run_manifest.json` release-manifest schema.

## 1. Findings in the code at the design baseline

Baseline reviewed: GitHub `bibymaths/chronos-forge`, commit `dc2d4888e8e89422463d8d0e46830513e80d4cc4` (20 Nov 2026 review). Reconfirm against current HEAD before acting.

- `apps/api/scripts/ingest_study.py` takes `ms_dir` and `rna_dir`, stores `ms/` and `rna/`, emits `study.json` and a block-diagonal `combined/` view with layer-qualified row and column labels.
- `etl/db_write.py` already accepts `--layer protein|phospho|rna`, but it is a different local/API write path from `prepare_study_dir`. They must use the same canonical contracts.
- `etl/clean_to_timeseries.py` has an MS `--study_type protein|phospho` flag; that does **not** establish a separate phosphosite statistical result. Its RNA path converts Ensembl IDs to UniProt where available, risking loss of the primary RNA identifier.
- `ms_pipeline/modules/maxquant.nf` emits optional MaxQuant `Phospho (STY)Sites.txt`; `ms_pipeline/bin/msstats_format.R` currently calls the same protein-level `MaxQtoMSstatsFormat()` in both branches, and `msstats_compare.R` creates one `fold_changes.csv` with `ProteinName` identifiers. The stub has two synthetic protein rows, not a phosphosite result.
- Existing MS→ETL→ingest, RNA→ETL→ingest, combined-study, HPC release, and finalization tests cover *software contracts*; no real phosphosite-statistical benchmark has been established by those tests.

## 2. Canonical layer names

| Stored key | Display label | Feature unit | Example identifier namespace |
|---|---|---|---|
| `protein` | Protein abundance | Protein or documented protein group | UniProt accession or documented protein-group ID |
| `phospho` | Phosphosite abundance | Site-resolved modified residue (or qualified ambiguity) | stable protein/site key with accession, residue, coordinate and isoform context |
| `rna` | RNA expression | Gene | Ensembl gene ID; gene symbol and UniProt crosswalk in metadata |

`phospho` is chosen to preserve the currently supported `db_write.py --layer phospho` spelling. Do not automatically introduce `phosphosite` as a fourth key. `ms` is a **legacy assay label**, not a synonym for all future MS-derived measurements; explicit conversion of a known protein-only legacy study to `protein` may be supported, but `ms -> phospho` is scientifically invalid without source site-level observations.

## 3. Proposed on-disk contract

```text
studies/<STUDY_ID>/
  study.json
  protein/
    logFC_matrix.csv
    padj_matrix.csv
    feature_metadata.tsv
    layer.json
  phospho/
    logFC_matrix.csv
    padj_matrix.csv
    feature_metadata.tsv
    layer.json
  rna/
    logFC_matrix.csv
    padj_matrix.csv
    feature_metadata.tsv
    layer.json
  combined/                         # optional, explicitly labelled compatibility view
    logFC_matrix.csv
    padj_matrix.csv
```

A study may contain only one or two layers. A missing phospho layer means no defensible phosphosite result is available; do not fill it using protein values. Reuse `feature_id` and `logFC_<timepoint>` / `padj_<timepoint>` for the initial migration so existing ETL and table readers can adapt gradually. Require the same ordered feature index and the same ordered timepoint set in logFC/padj pairs. Do not permit more than one matrix pair per layer without a documented selection rule.

A `feature_metadata.tsv` maps each `feature_id` to its original ID(s) and assay-specific details, including provenance. For `phospho`, require supported protein accession, modified amino acid, site position, organism, source site identifier, and documented isoform/ambiguity and localization fields; never manufacture a unique site key when it cannot be justified. A `protein` record may be a protein *group* and should not be silently renamed a unique protein. An `rna` record must retain the source gene ID even if a protein cross-reference exists.

`layer.json` should be validated against a documented schema and contain at least:

```json
{
  "schema_version": "2.0",
  "layer_id": "phospho",
  "measurement_type": "phosphosite_abundance",
  "feature_id_namespace": "documented_site_key",
  "organism": "Homo sapiens",
  "assay": "phosphoproteomics",
  "time_unit": "minutes",
  "timepoints": ["T0", "T60"],
  "baseline": {"label": "T0", "logFC": "derived_zero", "padj": "not_tested_placeholder_one"},
  "statistical_method": "NOT_ESTABLISHED",
  "source_dataset": "REQUIRED_SOURCE_ACCESSION",
  "execution_mode": "synthetic_or_real",
  "scientific_validation": "not_validated",
  "feature_metadata_file": "feature_metadata.tsv"
}
```

**The example above is not a usable real layer**: `NOT_ESTABLISHED`, `REQUIRED_SOURCE_ACCESSION`, and `synthetic_or_real` are placeholders for the design. Production validators must reject unresolved placeholders for real/finalized data and must not invent sample provenance. Prefer reusable validators/dataclasses over duplicated ad-hoc JSON construction. Use only fields that the pipeline can legitimately populate; document nullable/unknown values explicitly.

For `study.json`, version the *study schema* separately, e.g. `schema_version: "2.0"`; include the layer index, source-study associations, compatibility/experimental-alignment assessment, and optional `combined` description. Example conceptual status:

```json
{
  "schema_version": "2.0",
  "study_id": "TEST_COMBINED001",
  "layers": {
    "protein": {"path": "protein/layer.json"},
    "rna": {"path": "rna/layer.json"}
  },
  "integration": {
    "status": "not_assessed",
    "reason": "Synthetic example; experimental comparability not established"
  }
}
```

Do not claim sample/time alignment based on matching column strings. `T60` (potentially 60 minutes) and `T6h` (6 hours) have different units and designs; even equal physical times do not establish biological comparability without condition/replicate/organism/sample provenance.

## 4. Cross-layer views

The historical `combined` matrix is a union of layer-specific observations with structural NaNs and `layer:feature_id` / `layer:column` namespace prefixes. It is **not** an integrated numerical assay matrix, and no cross-layer imputation or conversion is implied. For a transitional release:

- Preserve a clearly labeled legacy-compatible view only when requested by compatibility consumers.
- Emit `protein:`, `phospho:`, `rna:` namespaces for new studies and keep missing values as NaN.
- Keep native timepoint ordering/units in each layer metadata; do not sort times alphabetically and assume temporal order. Treat contrast labels as labels until mapped with validated time metadata.
- Permit `integration.status = not_assessed|compatible|incompatible|partially_compatible` (or an equally explicit documented set). Only evidence can justify `compatible`.

## 5. Statistical semantics

- Protein `logFC` may be MSstats group comparison; log base and contrast sign must be recorded and tested.
- Site-specific phosphorylation requires valid site-resolved quantification and group contrasts (e.g. scientifically justified phosphosite pipeline, possibly MSstatsPTM or another validated approach); choose the method only after inspecting actual source artifacts, dependencies, and primary method documentation. Site-specific differential abundance and protein-normalized phosphorylation changes are distinct estimands; do not conflate them.
- DESeq2 RNA `log2FoldChange` remains gene-level. Record whether values are original or shrunken and method for adjusted p-values where available.
- An ETL-added baseline zero/one pair is a structural reference convention, not statistical evidence or an observed p-value. Record it explicitly and test that it cannot be mistaken for measured data.
- Reject invalid adjusted p-values and duplicate rows; preserve legitimately missing p-values rather than silently replacing them.

## 6. Compatibility policy and migrations

- Existing finalized studies/releases and digest ledgers are immutable. Do not edit them to update schema; perform a new versioned conversion with recorded parent and original digests.
- Legacy `ms` studies remain readable under a documented v1 adapter. Map to canonical `protein` only when the source is known to be protein abundance and mark it as an explicit legacy conversion; do not use the same alias for site-specific outputs.
- Preserve existing `prepare_study_dir(ms_dir=..., rna_dir=...)` and `--ms_dir` functionality for a deprecation window, or supply an explicit converter/clear error and update all consumers/tests in one planned change.
- New CLI should accept independent inputs e.g. `--protein-dir`, `--phospho-dir`, `--rna-dir`, while ensuring tests for one/two/three-layer combinations. Validate mutually conflicting old/new flags.
- Existing `db_write.py --layer protein|phospho|rna` local output and HTTP JSON body must agree with the same schema. No live API posting in tests; mock HTTP calls.
- Existing HPC `run_manifest.json`, `verify_release_integrity.py`, and `finalize_release.py` stay authoritative for release file integrity; study schema changes should be versioned separately. Ensure newly added metadata files are included in release hashes and external ledger.

## 7. Minimum acceptance tests

1. Only protein, only phospho, only RNA; protein+RNA; protein+phospho; phospho+RNA; all three.
2. Same UniProt accession present in all layers must remain separate; two distinct phosphosites of one protein must remain separate.
3. Duplicate IDs, ambiguous localization, protein groups, multiple gene-to-protein mappings, wrong residue/position, invalid padj, missing/mismatched timepoints, mismatched index order.
4. Structural NaN stays missing; baseline structural values flagged derived; mixed time units and treatments do not silently become `compatible`.
5. v1 `ms` compatibility and controlled migration; v1 records are not overwritten.
6. `db_write.py` local/API parity; entrypoint help; `run_pipeline.sh` paths; no unguarded real network writes.
7. Existing Python, Nextflow stubs, and HPC release/finalization tests green. A separate **real-data scientific validation** is required before real phospho production can be called complete.
