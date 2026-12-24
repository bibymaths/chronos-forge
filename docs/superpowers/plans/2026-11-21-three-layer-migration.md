# Three-layer study model (protein / phospho / rna) Implementation Plan

> **Correction (2026-12-24).** This plan assumes `data/idmap` maps NFKB2 (ENSG00000077150) and REL (ENSG00000162924) to the same accession Q04864. That pairing was false: Q04864 is REL, NFKB2 is Q00653. The row was removed, and the test now uses invented identifiers (see `data/idmap/README.md`). `TNF_*` labels below are invented test labels, not data from any study.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the `ms`/`rna` study assembler with versioned, independently validated `protein`, `phospho` and `rna` layers that share one contract across the ETL, the assembler, `db_write.py` and HPC releases.

**Architecture:** A stdlib-only contract package (`apps/api/contracts/`) defines layer/study metadata, validators, phosphosite keys, bundle I/O and the legacy v1 converter. The ETL emits 4-file layer bundles. The assembler and `db_write` consume bundles through the same reader/validator. A gated MSstatsPTM Nextflow route provides a stub-tested site-level path.

**Tech Stack:** Python 3.12 (pandas, numpy, pytest, responses), `uv --locked`, Nextflow DSL2 + nf-test (`-stub-run`), R scripts (syntax-checked only), bash.

**Spec:** `docs/superpowers/specs/2026-11-21-three-layer-migration-design.md`. Also read `docs/architecture/three-layer-contract.md` and `CLAUDE.md` (scientific invariants).

## Global Constraints

- Canonical layer keys: exactly `protein`, `phospho`, `rna`. There is no `phosphosite` storage key and no `ms` key in v2 output.
- `LAYER_SCHEMA_VERSION = STUDY_SCHEMA_VERSION = "2.0"`. HPC `run_manifest.json` stays `"1.0"` and is untouched.
- No new dependencies. Do not edit `pyproject.toml` or `uv.lock`.
- Never coerce NaN to a value. padj must be finite in [0,1] or NaN. logFC must be finite or NaN.
- Baseline logFC=0 / padj=1 must be declared `{"logFC":"derived_zero","padj":"not_tested_placeholder_one","inserted_by":"etl"}`.
- Phospho layers always carry `scientific_validation="not_validated"`. Validators reject `validated` for phospho.
- No writes into existing study or layer directories. Refuse instead of overwriting.
- Tests use `tmp_path` only. HTTP is mocked with `responses`. There are no real network writes, and no SLURM, Apptainer or Docker in tests.
- Every commit ends with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. No push or merge.
- Scripts run as `python etl/x.py` must import repo modules. Each entry script (`etl/clean_to_timeseries.py`, `etl/db_write.py`, `apps/api/scripts/ingest_study.py`) inserts the repo root (`Path(__file__).resolve().parents[N]`) on `sys.path` before importing `apps.*`. This fixes the existing `run_pipeline.sh` Phase 5 import failure.

## Review Focus

1. **Real MSstatsPTM labels with condition prefixes and a hyphen separator.** Input `TNF_T60-TNF_T0` must become timepoint `T60`, and `source_contrast_labels["T60"]` must equal `"TNF_T60-TNF_T0"`. Test in Task 7.
2. **DESeq2 TSVs containing `NA` padj (independent filtering).** These must stay NaN in the matrix, pass validation, and be serialised as `null` over HTTP. Tests in Task 5 and Task 8.
3. **`--execution-mode real` without `--time-unit` on bare labels (`T60`).** This must fail with a message containing `time_unit`. It must not silently write `unknown`. Test in Task 4.
4. **Protein-group IDs containing `;` (e.g. `P1;P2`).** These must round-trip byte-identical through CSV/TSV bundles and stay one feature with `is_protein_group=true`. Test in Task 3 and Task 4.
5. **Re-running the assembler or `db_write` into an existing study or layer dir.** This must raise `FileExistsError` and leave existing files' SHA-256 unchanged. Tests in Task 6 and Task 8.

---

### Task 1: Layer/study metadata and validators

**Files:**
- Create: `apps/api/contracts/__init__.py`, `apps/api/contracts/layers.py`, `apps/api/contracts/validate.py`
- Test: `tests/test_contracts.py`

**Interfaces:**
- Produces, in `layers.py`:
  - `LAYER_IDS = ("protein","phospho","rna")`
  - `LAYER_SCHEMA_VERSION = STUDY_SCHEMA_VERSION = "2.0"`
  - `LAYER_FIXED: dict[str, dict[str,str]]` with these values:
    - protein → `measurement_type="protein_abundance"`, `assay="proteomics"`, `feature_id_namespace="uniprot_or_protein_group"`
    - phospho → `measurement_type="phosphosite_abundance"`, `assay="phosphoproteomics"`, `feature_id_namespace="site_key_v1"`
    - rna → `measurement_type="gene_expression"`, `assay="rnaseq"`, `feature_id_namespace="ensembl_gene"`
  - `TIME_UNITS=("minutes","hours","days","unknown")`
  - `EXECUTION_MODES=("synthetic","real")`
  - `VALIDATION_STATES=("not_validated","validated")`
  - `INTEGRATION_STATUSES=("not_assessed","compatible","partially_compatible","incompatible")`
  - `PHOSPHO_ESTIMANDS=("site_abundance_unadjusted","site_abundance_protein_adjusted")`
  - `LFC_SHRINKAGE=("none","apeglm","ashr","normal","unknown")`
  - `BASELINE_POLICY={"logFC":"derived_zero","padj":"not_tested_placeholder_one","inserted_by":"etl"}`
  - `MISSING_DATA_POLICY={"logFC":"NaN = not estimated","padj":"NaN = not tested or filtered"}`
  - `FEATURE_MD_COLUMNS: dict[str, tuple[str,...]]`, containing the common columns plus each layer's columns exactly as in spec §4.3
  - `MAPPING_STATUS={"protein":("unique","protein_group"),"phospho":("site_resolved",),"rna":("primary_id",)}`
  - `class ContractError(ValueError)` with attribute `problems: list[str]`
  - `@dataclass(frozen=True) class LayerMeta` with fields = every key of spec §4.2. `timepoints`/`time_values` are tuples. `provenance` is a dict. Methods: `to_dict() -> dict`, `classmethod from_dict(d: dict) -> LayerMeta`, which raises `ContractError` on missing or unknown keys.
  - `def new_layer_meta(layer_id: str, *, organism: str, time_unit: str, timepoints: Sequence[str], time_values: Sequence[float|None], source_contrast_labels: Mapping[str, str|None], baseline_label: str, statistical_method: str, source_dataset: str, execution_mode: str, provenance: Mapping, estimand: str|None=None, lfc_shrinkage: str|None=None, scientific_validation: str="not_validated", validation_record: str|None=None) -> LayerMeta`. It fills the fixed fields, `baseline`, `contrast={"log_base":2,"direction":"numerator_vs_denominator"}`, `missing_data`, and `feature_metadata_file="feature_metadata.tsv"`.
  - `@dataclass(frozen=True) class StudyMeta` with fields `schema_version, study_id, created, layers: dict, integration: dict, combined: dict|None`, plus `to_dict` and `from_dict`.
- Produces, in `validate.py`:
  - `validate_layer_meta(meta: LayerMeta) -> list[str]`
  - `validate_layer(meta, lfc: pd.DataFrame, padj: pd.DataFrame, feature_md: pd.DataFrame) -> list[str]`
  - `validate_study(study: StudyMeta, layer_metas: Mapping[str, LayerMeta]) -> list[str]`
  - `require_valid(problems: list[str], context: str) -> None`, which raises `ContractError(f"{context}: " + "; ".join(problems))` with `.problems` set

- [ ] **Step 1: Write failing tests** in `tests/test_contracts.py`. Use a helper `_good(layer_id="protein", **over)` that returns `(meta, lfc, padj, fmd)`:
  - ids `["P1","P2;P3"]`
  - timepoints `("T0","T60")`, time_values `(0.0,60.0)`, `time_unit="minutes"`
  - lfc `{"logFC_T0":[0,0],"logFC_T60":[1.0,nan]}`
  - padj `{"padj_T0":[1,1],"padj_T60":[0.01,nan]}`
  - fmd with the protein columns

  Tests:
  - `test_good_layer_has_no_problems`: `validate_layer(*_good()) == []`
  - `test_meta_roundtrip`: `LayerMeta.from_dict(m.to_dict()) == m`, and `from_dict({**d,"extra":1})` raises `ContractError`
  - `test_rejects_duplicate_ids`: problem contains `"duplicate feature_id"`
  - `test_rejects_index_order_mismatch`: padj index reversed gives a problem containing `"index"`
  - `test_rejects_fmd_index_mismatch`
  - `test_rejects_timepoint_mismatch`: meta timepoints `("T0","T30")` gives a problem containing `"timepoints"`
  - `test_rejects_padj_out_of_range[1.5, -0.1, inf]`: problem contains `"padj"`
  - `test_rejects_logfc_inf`
  - `test_nan_padj_accepted_and_preserved`: after validation, `padj.loc["P2;P3","padj_T60"]` is NaN
  - `test_rejects_bad_baseline_values`: `logFC_T0=[0,0.3]` gives a problem containing `"baseline"`
  - `test_rejects_undeclared_baseline`: `meta.baseline["logFC"]="observed"`
  - `test_real_mode_rejects_placeholders[statistical_method="NOT_ESTABLISHED" | source_dataset="" | source_dataset="REQUIRED_SOURCE_ACCESSION" | time_unit="unknown"]`
  - `test_synthetic_mode_allows_unknown_time_unit`
  - `test_phospho_cannot_be_validated`: phospho meta with `scientific_validation="validated", validation_record="x"` gives a problem containing `"phospho"`
  - `test_validated_requires_record`: protein `validated` with `validation_record=None`
  - `test_phospho_requires_estimand`
  - `test_rna_requires_lfc_shrinkage`
  - `test_bad_mapping_status`
  - `test_study_compatible_requires_evidence`
  - `test_study_compatible_rejects_mixed_time_units`: protein minutes plus rna hours with evidence `["x"]` still gives a problem containing `"time_unit"`
  - `test_study_not_assessed_ok`
  - `test_require_valid_raises_with_problems`

- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_contracts.py -q` → FAIL (ImportError).
- [ ] **Step 3: Implement `layers.py` and `validate.py`.**
  - Validators append human-readable strings and never raise.
  - Baseline check: the column `logFC_<baseline.label>` is all exactly 0.0 and `padj_<label>` is all exactly 1.0, and `meta.baseline == BASELINE_POLICY | {"label": ...}`.
  - Placeholder check: string fields equal to `NOT_ESTABLISHED`, starting with `REQUIRED_`, empty `source_dataset`, or `time_unit=="unknown"`, when `execution_mode=="real"`.
- [ ] **Step 4:** Rerun → PASS. Then `uv run --locked python -m pytest tests/ -q` → baseline count + new tests, 0 failures.
- [ ] **Step 5: Commit** `feat(contracts): add versioned layer/study metadata and validators`.

### Task 2: Phosphosite key parsing

**Files:**
- Create: `apps/api/contracts/phosphosite.py`
- Test: `tests/test_phosphosite.py`

**Interfaces:**
- Produces:
  - `@dataclass(frozen=True) class SiteKey` with fields `accession: str`, `isoform: str|None`, `residues: tuple[str,...]`, `positions: tuple[int,...]`, `source_site_id: str`
  - Property `feature_id -> str`: `ACC[-iso]_R<pos>[_R<pos>…]`, sites sorted by position, no zero-padding
  - Property `multiplicity -> int`
  - `@dataclass(frozen=True) class SiteRejection` with fields `source_site_id: str`, `reason: str`
  - `def parse_site_key(source: str) -> SiteKey | SiteRejection`
  - `UNIPROT_ACCESSION_RE`, the official UniProt regex `[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}`, with an optional `-\d+` isoform

- [ ] **Step 1: Failing tests.**
  - `parse_site_key("Q04206_S536").feature_id == "Q04206_S536"`
  - `parse_site_key("Q9UHD8_S028").feature_id == "Q9UHD8_S28"`, and its `source_site_id == "Q9UHD8_S028"`
  - `parse_site_key("P09938_S22_S15")` gives feature_id `"P09938_S15_S22"` and `multiplicity == 2`
  - `parse_site_key("P12345-2_T20")` gives `isoform == "2"` and feature_id `"P12345-2_T20"`
  - `test_distinct_sites_same_protein_distinct_keys`: `S15` ≠ `S22`
  - Rejections, each with `reason` substring:
    - `"P1;P2_S15"` → `"multiple proteins"`
    - `"Q04206_K536"` → `"residue"`
    - `"Q04206_S0"` → `"position"`
    - `"Q04206_Sx"` → `"position"`
    - `"NOTANACC_S5"` → `"accession"`
    - `"Q04206"` → `"no site"`
    - `"Q04206_S15_S15"` → `"duplicate site"`
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_phosphosite.py -q` → FAIL.
- [ ] **Step 3: Implement.** Split on `_`. The first token is the accession (with optional `-iso`). The rest must match `^([STY])(\d+)$` after an initial `^([A-Z])(\d+)$` capture, so non-STY residues give a `residue` rejection rather than a `position` one.
- [ ] **Step 4:** Rerun → PASS.
- [ ] **Step 5: Commit** `feat(contracts): add phosphosite key parsing with explicit rejections`.

### Task 3: Layer bundle I/O

**Files:**
- Create: `apps/api/contracts/bundle.py`
- Test: `tests/test_bundle.py`

**Interfaces:**
- Consumes: Task 1.
- Produces:
  - `BUNDLE_SUFFIXES = {"lfc":"_logFC_matrix.csv","padj":"_padj_matrix.csv","feature_md":"_feature_metadata.tsv","meta":"_layer.json"}`
  - `LAYER_DIR_FILES = {"lfc":"logFC_matrix.csv","padj":"padj_matrix.csv","feature_md":"feature_metadata.tsv","meta":"layer.json"}`
  - `@dataclass(frozen=True) class LayerBundle` with fields `meta: LayerMeta`, `lfc: pd.DataFrame`, `padj: pd.DataFrame`, `feature_md: pd.DataFrame`
  - `def write_bundle(bundle: LayerBundle, out_prefix: Path) -> dict[str, Path]`. Validates first, then writes `<prefix><suffix>`.
  - `def write_layer_dir(bundle: LayerBundle, layer_dir: Path) -> None`. Validates first; raises `FileExistsError` if `layer_dir` exists.
  - `def find_bundle(directory: Path) -> dict[str, Path]`. Exactly one per suffix; otherwise `FileNotFoundError` mentioning `"No"` or `"Multiple"` and the suffix.
  - `def bundle_paths_for(lfc_path: Path) -> dict[str, Path]`. Derives sidecars from `<prefix>_logFC_matrix.csv`.
  - `def read_bundle(paths: Mapping[str, Path]) -> LayerBundle`. Validates via `require_valid`.
  - `def read_layer_dir(layer_dir: Path) -> LayerBundle`
  - `def sha256_file(path: Path) -> str`
- I/O rules:
  - matrices: `to_csv` with index label `feature_id`, `na_rep=""`; read with `index_col=0`, `keep_default_na=True`, and the index forced to `str`
  - feature_md: TSV with `dtype=str`, `keep_default_na=False`, index `feature_id`
  - meta: `json.dumps(meta.to_dict(), indent=2, allow_nan=False) + "\n"`

- [ ] **Step 1: Failing tests.**
  - `test_roundtrip_identical`: use `_good()` from Task 1, moved to a shared `tests/contract_fixtures.py` helper module that both test files import. Assert frames are equal and `"P2;P3"` survives.
  - `test_write_refuses_invalid` raises `ContractError`.
  - `test_find_bundle_none_and_multiple`
  - `test_write_layer_dir_refuses_existing` raises `FileExistsError`.
  - `test_read_rejects_tampered_padj`: write a bundle, edit padj to 2.0, then `read_bundle` raises `ContractError`.
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_bundle.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Rerun → PASS.
- [ ] **Step 5: Commit** `feat(contracts): add validated layer bundle read/write`.

### Task 4: ETL protein layer, time parsing, no silent aggregation

**Files:**
- Create: `apps/api/contracts/timepoints.py` (holds `parse_time_value`, `order_timepoints`; re-exported by the ETL)
- Modify: `etl/clean_to_timeseries.py` (whole file restructured; keep `parse_timepoint`)
- Test: `tests/test_phase4.py` (MS parts), `integration_tests/test_ms_to_ingest.py` (ETL assertions only; db_write parts move in Task 8)

**Interfaces:**
- Consumes: Tasks 1 and 3.
- Produces:
  - `def parse_time_value(tp: str, default_unit: str) -> tuple[float, str]`:
    - `T60` → `(60.0, default_unit)`
    - `T6h` → `(6.0, "hours")`
    - `T30m` or `T30min` → `(30.0, "minutes")`
    - `T2d` → `(2.0, "days")`
    - anything else → `ValueError` containing `"timepoint"`
  - `def order_timepoints(tps: Iterable[str], baseline: str, default_unit: str) -> tuple[list[str], list[float], str]`:
    - baseline first, then ascending by value
    - a bare `0` baseline is unit-neutral
    - mixed explicit units → `ValueError` containing `"mixed time units"`
    - returns the resolved unit
  - `def long_to_bundle(long: pd.DataFrame, feature_md: pd.DataFrame, *, layer_id: str, baseline: str, default_unit: str, meta_kwargs: dict) -> LayerBundle`:
    - `long` has columns `feature_id, timepoint, logFC, padj, source_label`
    - a duplicate `(feature_id, timepoint)` raises `ValueError` containing `"Duplicate"`
    - uses `DataFrame.pivot`, never `pivot_table`
    - inserts the baseline column
    - columns follow `order_timepoints`
  - `def ms_to_matrix(csv_path, idmap_path=None, baseline="T0", out_prefix=None, study_type="protein", *, organism="Homo sapiens", time_unit="unknown", source_dataset="SYNTHETIC", execution_mode="synthetic") -> LayerBundle`:
    - `study_type="phospho"` → `ValueError` containing `"protein-level MSstats output cannot be a phospho layer"`
    - `idmap_path` not None → `warnings.warn(... "ignored")`
    - writes the bundle when `out_prefix` is given
    - `statistical_method="MSstats::groupComparison"`
    - provenance `inputs={basename: sha256}`, plus `git_commit` from `git rev-parse HEAD` (`"unknown"` on failure)
  - CLI:
    - `--mode {ms,rna,phospho_site}`
    - `--study_type {protein,phospho}` (MS only)
    - `--organism`
    - `--time-unit {minutes,hours,days,unknown}` (default `unknown`)
    - `--source-dataset` (default `SYNTHETIC`)
    - `--execution-mode {synthetic,real}` (default `synthetic`)
    - `--estimand {unadjusted,protein_adjusted}`
    - `--lfc-shrinkage` (default `unknown`)
    - `--baseline`, `--idmap`, `--input`, `--out_prefix`
  - Feature metadata for protein:
    - `feature_id=source_id=ProteinName`
    - `id_namespace="uniprot_or_protein_group"`
    - `protein_ids=ProteinName`
    - `is_protein_group="true"` iff `";"` in the name
    - `gene_names=""`
    - `mapping_status` = `protein_group` or `unique`
    - `provenance=f"msstats:{basename}"`
  - Rows with a non-empty `issue` are excluded (existing behaviour). Record the count as `provenance["excluded_model_issues"]`.

- [ ] **Step 1: Failing tests.** Update `tests/test_phase4.py`. Fixtures now return `LayerBundle`; use `b.lfc` and `b.padj`. Add:
  - `test_ms_writes_four_sidecars`: the 4 files exist and `layer.json["layer_id"]=="protein"`
  - `test_ms_phospho_study_type_rejected`
  - `test_ms_duplicate_rows_rejected` (same ProteinName and Label twice)
  - `test_timepoints_numeric_order`: labels T120/T30/T60 → columns `["logFC_T0","logFC_T30","logFC_T60","logFC_T120"]`
  - `test_mixed_units_rejected`: `T6h` and `T30m` in one input
  - `test_protein_group_kept_whole`: `"P1;P2"` is one row with `is_protein_group=="true"`
  - `test_real_mode_requires_time_unit`: `execution_mode="real"`, bare labels → `ContractError` whose message contains `"time_unit"`
  - `test_baseline_declared`: `meta.baseline["logFC"]=="derived_zero"`
  - `test_parse_time_value` (parametrized)

  In `integration_tests/test_ms_to_ingest.py`, change only the ETL assertions to read `layer.json` and assert `timepoints==["T0","T60"]` and `execution_mode=="synthetic"`.
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_phase4.py -q` → FAIL.
- [ ] **Step 3:** Implement as specified.
- [ ] **Step 4:** Run `uv run --locked python -m pytest tests/ integration_tests/test_ms_to_ingest.py -q`. Expect PASS: the old `db_write` still reads the new matrices, and its `meta.json` assertions stay unchanged until Task 8.
- [ ] **Step 5: Commit** `feat(etl): emit validated protein layer bundles without silent aggregation`.

### Task 5: ETL RNA layer with Ensembl primary IDs

**Files:**
- Modify: `etl/clean_to_timeseries.py`
- Test: `tests/test_phase4.py` (RNA parts), `integration_tests/test_rna_to_ingest.py` (ETL assertions)

**Interfaces:**
- Produces:
  - `def load_crosswalk(path) -> pd.DataFrame`:
    - index `ensembl_gene_id`
    - columns `gene_symbol` (`;`-joined unique), `uniprot_crosswalk` (`;`-joined sorted unique), `crosswalk_status ∈ {unique, multiple}`, `shared_uniprot ∈ {"true","false"}` (true when any of its UniProts maps from >1 Ensembl gene)
    - replaces `load_idmap`
  - `def rna_to_matrix(contrast_dir, idmap_path, baseline, out_prefix, *, organism="Homo sapiens", time_unit="unknown", source_dataset="SYNTHETIC", execution_mode="synthetic", lfc_shrinkage="unknown") -> LayerBundle`:
    - `feature_id = gene_id`, verbatim
    - genes absent from the crosswalk get `crosswalk_status="none"` and empty crosswalk
    - `mapping_status="primary_id"`, `id_namespace="ensembl_gene"`
    - `statistical_method="DESeq2 (nf-core/differentialabundance)"`
    - padj read with default NA parsing, so NaN is kept

- [ ] **Step 1: Failing tests.**
  - Replace `test_idmap_applied_rna` with `test_rna_feature_ids_are_source_ensembl`: index == the set of input `gene_id`s.
  - `test_rna_crosswalk_in_metadata`: `fmd.loc["ENSG00000100906","uniprot_crosswalk"]=="P25963"`
  - `test_shared_uniprot_flagged_not_collapsed`: input contains ENSG00000077150 and ENSG00000162924, which both map to Q04864 in `data/idmap/ensembl_to_uniprot.tsv`. Both rows are present with distinct logFC values, and both have `shared_uniprot=="true"`.
  - `test_rna_nan_padj_preserved`: an input `padj` of `NA` stays NaN.
  - `test_rna_duplicate_gene_rejected`
  - `test_unmapped_gene_status_none`

  In `integration_tests/test_rna_to_ingest.py` ETL assertions:
  - `lfc.loc["ENSG00000100906","logFC_T6h"]==1.25`
  - `lfc.loc["ENSG00000109320","logFC_T6h"]==-0.75`
  - `lfc.loc["ENSG_TEST_UNMAPPED","logFC_T6h"]==0.5`
  - `layer.json["time_unit"]=="hours"`
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_phase4.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Rerun the Task 4 command plus `integration_tests/test_rna_to_ingest.py` → PASS.
- [ ] **Step 5: Commit** `feat(etl): keep Ensembl gene IDs as RNA primary identity with crosswalk metadata`.

### Task 6: Study assembler v2 (hard `ms_dir` error)

**Files:**
- Modify: `apps/api/scripts/ingest_study.py`
- Test: `tests/test_phase5.py` (rewrite), `integration_tests/test_combined_study.py`, `integration_tests/test_hpc_release.py`

**Interfaces:**
- Consumes: Tasks 1, 3, 4 and 5.
- Produces:
  - `class LegacyLayerError(ValueError)`. Message contains `"ms_dir is no longer supported"`, `"--protein-dir"` and `"migrate"`.
  - `def prepare_study_dir(study_id: str, outdir: Path, *, protein_dir: Path|None=None, phospho_dir: Path|None=None, rna_dir: Path|None=None, combined: bool=True, ms_dir: Path|None=None) -> Path`:
    - no layers → `ValueError` containing `"At least one"`
    - existing study root → `FileExistsError`
    - each source dir goes through `find_bundle` + `read_bundle`; a sidecar `layer_id` that differs from the flag → `ContractError` containing `"layer_id"`
    - writes `<layer>/` via `write_layer_dir`
    - writes `study.json` per spec §4.6, with `integration={"status":"not_assessed","reason":"Experimental comparability not assessed","evidence":[]}`
    - the combined view uses `f"{layer}:{fid}"` rows and `f"{layer}:{col}"` columns, in `LAYER_IDS` order, NaN kept
    - `combined={"view_type":"block_diagonal_union","integrated":False,"note":"Union of independent layers; structural NaN; not an integrated assay matrix"}`
    - validates the study via `validate_study`
  - `validate_matrix(path)` is kept, and adds the padj [0,1]/NaN check for `padj_` files.
  - `_find_matrix_pair` is removed.
  - CLI: `--study_id --protein-dir --phospho-dir --rna-dir --outdir --no-combined`, plus `--ms_dir`, which raises `LegacyLayerError`. `main(argv) -> Path`.

- [ ] **Step 1: Failing tests.** Rewrite `tests/test_phase5.py` using a helper `_bundle_dir(tmp, layer_id, ids, tps, unit)` that writes a valid bundle with `write_bundle`:
  - `test_all_layer_combinations`, parametrized over the 7 non-empty subsets of `LAYER_IDS`: each layer dir has 4 files, `study.json["layers"]` keys equal the subset, and `schema_version=="2.0"`
  - `test_ms_dir_hard_error` (function and CLI): `pytest.raises(LegacyLayerError, match="--protein-dir")`
  - `test_wrong_layer_sidecar_rejected`: a protein bundle passed as `phospho_dir`
  - `test_combined_prefixes_and_nan`: protein `P25963` and phospho `Q04206_S536` and rna `ENSG00000100906`; the index is `{"protein:P25963","phospho:Q04206_S536","rna:ENSG00000100906"}` and cross-layer cells are NaN
  - `test_same_accession_across_layers_stays_separate`: protein `P25963` plus an RNA crosswalk to `P25963` gives 2 combined rows
  - `test_timepoints_not_resorted`: T0, T30, T120 are preserved in `study.json`
  - `test_mixed_units_study_not_assessed`
  - `test_existing_study_refused_and_untouched`: SHA-256 is equal before and after
  - `test_no_combined_flag`
  - The `validate_matrix` error tests are kept, plus `test_validate_matrix_rejects_padj_gt1`

  Integration tests:
  - `test_combined_study.py`: rewrite the expected keys to `protein:`/`rna:` with Ensembl RNA IDs; the CLI uses `--protein-dir`/`--rna-dir`; the hand-built UniProt test builds bundles via `write_bundle`.
  - `test_hpc_release.py`: build bundles with `write_bundle`; call `prepare_study_dir(protein_dir=…, rna_dir=…)`; assert `"protein:P25963"` and `"rna:ENSG00000100906"`. Add assertions that `run_manifest.json` paths include `protein/layer.json` and `protein/feature_metadata.tsv`. Corrupt `protein/layer.json` → `sha256sum --check` fails. Corrupt `rna/feature_metadata.tsv` (separate copy of the release) → fails.
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_phase5.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `uv run --locked python -m pytest tests/ -q && uv run --locked python -m pytest integration_tests/ -q` → PASS.
- [ ] **Step 5: Commit** `feat(ingest): assemble schema-2.0 studies from protein/phospho/rna bundles; ms_dir now errors`.

### Task 7: Phospho site ETL

**Files:**
- Modify: `etl/clean_to_timeseries.py`
- Create: `tests/fixtures/msstatsptm/ptm_model.csv`, `tests/fixtures/msstatsptm/adjusted_model.csv` (synthetic; header comment is not allowed in CSV, so document it in `tests/fixtures/msstatsptm/README.md` as synthetic)
- Test: `tests/test_phospho_etl.py`

**Interfaces:**
- Consumes: Tasks 2, 3 and 4.
- Produces `def phospho_site_to_matrix(csv_path, baseline="T0", out_prefix=None, *, estimand: str, organism="Homo sapiens", time_unit="unknown", source_dataset="SYNTHETIC", execution_mode="synthetic") -> LayerBundle`:
  - Required columns: `Protein, Label, log2FC, adj.pvalue`.
  - `estimand="unadjusted"` → input must NOT have an `Adjusted` column (`ValueError` containing `"ADJUSTED.Model"`). Layer estimand is `site_abundance_unadjusted`; `statistical_method="MSstatsPTM::groupComparisonPTM PTM.Model"`.
  - `estimand="protein_adjusted"` → requires `GlobalProtein` and `Adjusted`. Rows with `Adjusted` not TRUE are rejected with reason `"not protein-adjusted"`. Estimand is `site_abundance_protein_adjusted`; method `"… ADJUSTED.Model"`.
  - Rows whose `parse_site_key` returns `SiteRejection` are excluded. Rejections are written to `<prefix>_rejected_features.tsv` (columns `source_site_id, reason`), and the count goes to `provenance["rejected_features"]`.
  - Feature metadata columns per spec §4.3: `localization_class="not_reported_by_source"`, empty `localization_prob`, `global_protein` from `GlobalProtein` or `""`, `mapping_status="site_resolved"`.
  - Always `scientific_validation="not_validated"`.
  - CLI: `--mode phospho_site --estimand …`.
- Fixture `ptm_model.csv` (MSstatsPTM `PTM.Model` columns `Protein,Label,log2FC,SE,Tvalue,DF,pvalue,adj.pvalue,issue,MissingPercentage,ImputationPercentage`) has these rows:
  - `Q04206_S536`, `Q04206_S468` (two sites, one protein)
  - `P25963_S32_S36` (doubly modified)
  - `P19838-2_S337` (isoform)
  - `P1;P2_S5` (reject)
  - `Q04206_K310` (reject)
  - all with Label `TNF_T60-TNF_T0`, plus one `Q04206_S536` row at `TNF_T120-TNF_T0`

- [ ] **Step 1: Failing tests.**
  - `test_distinct_sites_kept`: index ⊇ `{"Q04206_S536","Q04206_S468","P25963_S32_S36","P19838-2_S337"}`
  - `test_multisite_multiplicity`: `fmd.loc["P25963_S32_S36","multiplicity"]=="2"`
  - `test_isoform_recorded`
  - `test_rejections_written`: the rejected TSV has 2 rows with reasons `"multiple proteins"` and `"residue"`
  - `test_hyphen_label_parsed`: columns `logFC_T0, logFC_T60, logFC_T120`, and `meta.source_contrast_labels["T60"]=="TNF_T60-TNF_T0"`
  - `test_unadjusted_rejects_adjusted_input`
  - `test_adjusted_requires_global_protein`
  - `test_phospho_always_not_validated`
  - `test_protein_csv_not_accepted_as_phospho`: feeding the MSstats `fold_changes.csv` shape → `ValueError` mentioning the missing `Protein`/`log2FC` columns
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_phospho_etl.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Rerun → PASS. Run the full `tests/` suite → PASS.
- [ ] **Step 5: Commit** `feat(etl): add site-resolved phospho ETL for MSstatsPTM outputs (unvalidated)`.

### Task 8: `db_write` on the shared contract (local/API parity)

**Files:**
- Modify: `etl/db_write.py`
- Test: `tests/test_db_write.py`, `integration_tests/test_ms_to_ingest.py`, `integration_tests/test_rna_to_ingest.py`

**Interfaces:**
- Consumes: Tasks 1 and 3.
- Produces:
  - `def build_layer_payload(bundle: LayerBundle, study_id: str) -> dict`. Returns `{"schema_version":"2.0","study_id","layer":meta.layer_id,"layer_meta":meta.to_dict(),"features":[...],"timepoints":[...],"logFC":[[float|None]],"padj":[[float|None]],"feature_metadata":[{col: str}]}`. NaN → `None`. The result must satisfy `json.dumps(payload, allow_nan=False)`.
  - `def _post_to_api(payload: dict, api_base_url: str, api_token: str) -> None`. Same URL `…/api/v1/studies/{study_id}/layers/{layer}` and `timeout=60`.
  - `def _write_local(bundle: LayerBundle, study_id: str, outdir: Path) -> Path`. Uses `write_layer_dir(bundle, outdir/study_id/layer)`, which raises `FileExistsError` if present. No `meta.json`.
  - CLI:
    - `--lfc_matrix --padj_matrix --study_id --layer --outdir`
    - `--layer_json` (default `bundle_paths_for(lfc)["meta"]`)
    - `--feature_metadata` (default `bundle_paths_for(lfc)["feature_md"]`)
    - `--organism` (optional; must equal `meta.organism` if given)
    - `--layer` ≠ `meta.layer_id` → `ContractError` containing `"layer"`

- [ ] **Step 1: Failing tests** in `tests/test_db_write.py`. The fixture builds via `ms_to_matrix(..., out_prefix=tmp/"protein")`.
  - `test_local_writes_v2_layer_dir`: 4 files present, no `meta.json`
  - `test_payload_parity`: mock POST with `responses`. Assert `json.loads(call.request.body) == build_layer_payload(read_layer_dir(local_dir), "STUDY001")`, where `local_dir` comes from a separate local run.
  - `test_nan_serialised_as_null`: inject NaN padj, then the posted body contains `null` and no `NaN`
  - `test_layer_mismatch_rejected`: `--layer rna` on a protein bundle
  - `test_organism_mismatch_rejected`
  - `test_missing_sidecar_errors`
  - `test_local_refuses_existing_layer_dir`
  - Keep the 403 and missing-token tests, adapted.

  Integration tests: assert `layer.json` keys (`layer_id`, `timepoints`, `execution_mode`) instead of `meta.json`.
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_db_write.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `uv run --locked python -m pytest tests/ -q && uv run --locked python -m pytest integration_tests/ -q` → PASS.
- [ ] **Step 5: Commit** `feat(db_write): share validated layer contract between local output and HTTP payload`.

### Task 9: Legacy v1 reader and v1→v2 converter

**Files:**
- Create: `apps/api/contracts/legacy.py`
- Test: `tests/test_legacy_migration.py`

**Interfaces:**
- Consumes: Tasks 1, 3, 6 (`prepare_study_dir`), and `apps/api/contracts/timepoints.order_timepoints` from Task 4.
- Produces:
  - `@dataclass(frozen=True) class V1Study` with fields `root: Path`, `manifest: dict`, `layers: dict[str, tuple[pd.DataFrame, pd.DataFrame]]`.
  - `def read_v1_study(path: Path) -> V1Study`. Read-only. Requires `study.json` without `schema_version`, layer keys ⊆ `{"ms","rna"}`, and per-layer `logFC_matrix.csv`/`padj_matrix.csv`. Otherwise `ContractError` containing `"not a v1 study"`.
  - `def migrate_v1_to_v2(src: Path, dest_outdir: Path, *, assert_protein_level: bool, provenance_note: str, organism: str="Homo sapiens") -> Path`:
    - refuses if `dest_outdir/<study_id>` exists or if dest is inside src (`FileExistsError` / `ValueError`)
    - `ms` without `assert_protein_level` → `ContractError` containing `"assert_protein_level"`
    - `rna` whose IDs are not all `^ENS[A-Z]*G\d{11}$` → `ContractError` containing `"UniProt-keyed v1 RNA cannot be converted"`
    - baseline = the single column with all logFC 0 and all padj 1, otherwise rejected
    - timepoints reordered via `order_timepoints`
    - layer meta: `execution_mode="synthetic"`, `time_unit` resolved or `"unknown"`, `statistical_method="LEGACY_V1_UNRECORDED"`, `source_dataset="LEGACY_V1:<study_id>"`
    - `provenance={"generator":"legacy.migrate_v1_to_v2","note":…,"derived_from":{"schema_version":"1","path":str(src),"files":{rel: sha256}}}`
    - builds via `prepare_study_dir` on temporary bundles in a temp dir
  - `def main(argv: list[str]|None=None) -> Path`. CLI: `python -m apps.api.contracts.legacy --src --outdir --assert-protein-level --note`.

- [ ] **Step 1: Failing tests.** Use a helper that hand-writes a v1 study in `tmp_path` (`study.json` `{"study_id","created","layers":{"ms":{…},"rna":{…}},"combined":{…}}`, `ms/` and `rna/` matrices with an Ensembl RNA index).
  - `test_read_v1`
  - `test_read_rejects_v2`
  - `test_ms_requires_assertion`
  - `test_converts_ms_to_protein_never_phospho`: output layers == `{"protein","rna"}`
  - `test_v1_untouched`: SHA-256 of every src file is equal before and after
  - `test_derived_from_digests_recorded`
  - `test_uniprot_rna_rejected`
  - `test_dest_exists_refused`
  - `test_converted_is_synthetic_and_cannot_pass_real` (`validate_layer_meta` on a copy with `execution_mode="real"` has problems)
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_legacy_migration.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Rerun → PASS.
- [ ] **Step 5: Commit** `feat(contracts): add read-only v1 study reader and protein-only v1→v2 converter`.

### Task 10: MSstatsPTM Nextflow scaffold

**Files:**
- Create: `ms_pipeline/bin/msstatsptm_compare.R`, `ms_pipeline/modules/msstatsptm.nf`, `ms_pipeline/tests/fixtures/ms/global_evidence.txt`, `global_proteinGroups.txt`, `global_annotation.csv` (synthetic, tiny)
- Modify: `ms_pipeline/main.nf`, `ms_pipeline/nextflow.config` (params `phospho_route='none'`, `ptm_global_evidence=null`, `ptm_global_protein_groups=null`, `ptm_global_annotation=null`), `ms_pipeline/bin/msstats_format.R` (the phospho branch is removed. The script prints `"msstats_format.R: protein-level only; Phospho (STY)Sites input ignored (site-level route: --phospho_route msstatsptm)"` when the 4th arg is given; the argument signature is unchanged)
- Test: `ms_pipeline/tests/test_ms_pipeline.nf.test`, `integration_tests/test_combined_study.py`

**Interfaces:**
- `MSSTATS_PTM`:
  - inputs `path evidence, path fasta, path annotation, path contrasts, path global_files` (list, may be empty)
  - outputs `path "phospho_site_unadjusted.csv", emit: unadjusted` and `path "phospho_site_adjusted.csv", emit: adjusted, optional: true`
  - `publishDir "${params.outdir}/phospho"`
  - container `quay.io/biocontainers/bioconductor-msstatsptm:2.12.0--r45ha27e39d_0`
- Stub:
  - unadjusted: 3 rows (`Q04206_S536`, `Q04206_S468`, `P25963_S32_S36`, Label `T60_vs_T0`) with the PTM.Model header `Protein,Label,log2FC,SE,Tvalue,DF,pvalue,adj.pvalue,issue,MissingPercentage,ImputationPercentage`
  - adjusted: written only when global files were given, with header + `GlobalProtein,Adjusted`
- `main.nf`:
  - `params.phospho_route` ∉ {`none`,`msstatsptm`} → `error`
  - for `msstatsptm`, require that either all three or none of the `ptm_global_*` params are set
  - invoke `MSSTATS_PTM(MAXQUANT.out.evidence, params.fasta, params.annotation, params.contrasts, globals)`
  - the protein path is unchanged
- R script args: `evidence annotation fasta contrasts outdir [global_evidence global_pg global_annotation]`.
  - Use `MaxQtoMSstatsPTMFormat(evidence=, annotation=, fasta_path=, fasta_protein_name="uniprot_ac", mod_id="\\(Phospho \\(STY\\)\\)", evidence_prot=, proteinGroups=, annotation_protein=, use_unmod_peptides=FALSE, labeling_type="LF", which_proteinid_ptm="Proteins")`, then `dataSummarizationPTM(fmt, use_log_file=FALSE)`, then `groupComparisonPTM(summ, ptm_label_type="LF", protein_label_type="LF", contrast.matrix=cmat, use_log_file=FALSE)`.
  - Build `cmat` from `contrasts.csv` against `levels(summ$PTM$ProteinLevelData$GROUP)`.
  - Write `PTM.Model` → unadjusted. Write `ADJUSTED.Model` → adjusted only when `nrow > 0` and global inputs were given.
  - `stop()` if expected columns are missing.
  - The header comment states the source manual version (2.14.0) versus the container (2.12.0), and that the script is unvalidated.

- [ ] **Step 1: Failing tests.** In `test_ms_pipeline.nf.test`, add:
  - test `"MSstatsPTM route emits site-level stub"` (`phospho_route="msstatsptm"`): success, 17 tasks, `phospho/phospho_site_unadjusted.csv` header exact, `phospho_site_adjusted.csv` absent
  - test `"MSstatsPTM route with global profiling emits adjusted stub"`: 17 tasks, adjusted header ends with `,GlobalProtein,Adjusted`
  - test `"invalid phospho_route fails"`: `workflow.failed`
  - The existing 2 tests are unchanged.

  In `integration_tests/test_combined_study.py`, add `test_three_layer_study_from_stubs`: Nextflow `--phospho_route msstatsptm`, then the `--mode ms` and `--mode phospho_site --estimand unadjusted` ETL, then synthetic DESeq2 through `--mode rna`, then the ingest CLI with all three dirs. Assert:
  - `study.json` layers == {protein, phospho, rna}
  - phospho `layer.json["scientific_validation"]=="not_validated"`
  - no feature id is shared between the `protein:` and `phospho:` rows
- [ ] **Step 2:** `nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test --verbose` → new tests FAIL.
- [ ] **Step 3:** Implement. Then run `Rscript -e 'invisible(parse(file="ms_pipeline/bin/msstatsptm_compare.R")); invisible(parse(file="ms_pipeline/bin/msstats_format.R"))'` → exit 0.
- [ ] **Step 4:** Run the nf-test command → 5/5 PASS. `uv run --locked python -m pytest integration_tests/test_combined_study.py -v` → PASS.
- [ ] **Step 5: Commit** `feat(ms_pipeline): add gated MSstatsPTM site-level route (stub-tested, unvalidated)`.

### Task 11: `run_pipeline.sh` gate and wiring

**Files:**
- Modify: `run_pipeline.sh`
- Test: `tests/test_run_pipeline.py` (new)

**Interfaces:**
- New options:
  - `--ms-time-unit {minutes,hours,days}`, required for Phase 4 when `--execution-mode real`
  - `--execution-mode {synthetic,real}`, default `real`
  - `--source-dataset`, default `$STUDY_ID`
- `--layer phospho` → stderr contains `"no validated site-level (phosphosite) statistical route"` and exit 2. This is checked before any phase runs.
- Phase 2 passes `--outdir "${ROOT_DIR}/results"`.
- Phase 4:
  - MS ETL without `--idmap`, `--out_prefix results/clean/protein/protein`
  - RNA `--out_prefix results/clean/rna/rna`
  - both receive `--organism --source-dataset --execution-mode`, and MS also gets `--time-unit`
  - the `mkdir -p` lines for both dirs are run through `run`
- Phase 5:
  - `db_write` per layer with `--layer_json …_layer.json --outdir results/db_local`
  - then `apps/api/scripts/ingest_study.py --study_id $STUDY_ID --protein-dir results/clean/protein --rna-dir results/clean/rna --outdir results/studies`
- Help text is updated.

- [ ] **Step 1: Failing tests.** Run via `subprocess` with `env={**os.environ, "LOG_DIR": str(tmp_path), "PYTHON_BIN": sys.executable}`:
  - `test_phospho_layer_hard_error`: returncode 2
  - `test_protein_dry_run_wiring`: `--study-id TEST001 --layer protein --ms-time-unit minutes --dry-run`. Exit 0. stdout contains `ingest_study.py`, `--protein-dir`, `--rna-dir`, `--layer_json`, `--outdir ${ROOT}/results` and `--time-unit minutes`, and does not contain `uniprot_to_ensembl.tsv`.
  - `test_real_mode_requires_ms_time_unit`: real mode without `--ms-time-unit` and phase 4 not skipped → non-zero
- [ ] **Step 2:** `uv run --locked python -m pytest tests/test_run_pipeline.py -q` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Rerun → PASS. `bash -n run_pipeline.sh` → exit 0.
- [ ] **Step 5: Commit** `fix(run_pipeline): block protein-as-phospho runs and wire schema-2.0 assembly`.

### Task 12: Documentation and CI

**Files:**
- Modify:
  - `README.md`:
    - CLI tables and examples at ~535-585
    - remove the nonexistent `test_ms_to_matrix` reference at ~668
    - add a "Migration to study schema 2.0" section listing every breaking change from spec §6
  - `ms_pipeline/README.md`: `phospho_route` and the unvalidated status
  - `ChronosForge_Curation_Reference.md`:
    - the nonexistent `etl/prepare_study_dir.py` → `apps/api/scripts/ingest_study.py`
    - the `ptm:` key → `phospho`
  - `docs/architecture/three-layer-contract.md`: status line → "implemented as software contract on branch feat/three-layer-layers; phosphosite statistics unvalidated"
  - `.github/workflows/e2e_test.yml`: ensure `tests/test_run_pipeline.py` runs in the `python-tests` job, which it does via `tests/`; no change is needed unless bash is missing
- Also: `--help` text for all three Python CLIs.

- [ ] **Step 1:** `grep -rn -- "--ms_dir\|ms_dir=\|\"ms\":\|ms:P\|meta.json\|prepare_study_dir.py\|ptm:" README.md ms_pipeline/README.md ChronosForge_Curation_Reference.md docs/architecture` → only intentional migration-note hits remain after editing.
- [ ] **Step 2:** `for s in etl/clean_to_timeseries.py etl/db_write.py apps/api/scripts/ingest_study.py; do uv run --locked python $s --help >/dev/null || echo FAIL $s; done` → no FAIL.
- [ ] **Step 3: Commit** `docs: document study schema 2.0, migration, and phosphosite route status`.

### Task 13: Full verification and science review

- [ ] **Step 1:** Run each command and record its output:
  - `uv run --locked python -m pytest tests/ -q`
  - `uv run --locked python -m pytest integration_tests/ -v --tb=short`
  - `nf-test test ms_pipeline/tests/test_ms_pipeline.nf.test --verbose`
  - `bash rna_pipeline/run_rnaseq.sh --dry-run`
  - `bash rna_pipeline/run_diffabundance.sh --dry-run`
  - `git diff --check main...HEAD`
  - `git status`
- [ ] **Step 2:** Dispatch a read-only reviewer: a general-purpose agent briefed with `CLAUDE.md` invariants, the contract doc and the spec, given `git diff main...HEAD`. Ask for invariant violations only. Also run `superpowers:requesting-code-review`. Fix findings test-first and re-run Step 1.
- [ ] **Step 3:** Write the completion report in the CLAUDE.md format: changed files, contract decisions, compatibility, exact test counts, unvalidated science (MSstats/MSstatsPTM/DESeq2 numerics, R syntax-only, container 2.12 vs manual 2.14), risks. No push or merge.
