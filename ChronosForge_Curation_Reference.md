# ChronosForge — Dataset Curation Reference

> **Scope:** End-to-end reference for finding, validating, tracking, and ingesting
> multi-omics time series datasets into ChronosPTM via ChronosForge.
> Covers: dataset discovery → YAML checklist format → PRISMA curation flow → post-pipeline action sequence.

---

## Part 1 — Finding Datasets

### Primary Sources

| Source | Type | API / URL |
|---|---|---|
| PRIDE / ProteomeXchange | Mass spec (phospho + proteome) | `proteomecentral.proteomexchange.org` |
| GEO / SRA (NCBI) | RNA-seq | `ncbi.nlm.nih.gov/geo` |
| OmicsDI | Matched multi-omics | `omicsdi.org/ws/dataset/search` |

**OmicsDI** is the key resource for finding studies with **both** proteomics and transcriptomics layers from the same biological system:

```
GET https://www.omicsdi.org/ws/dataset/search?
    query=omics_type:"Transcriptomics" AND omics_type:"Proteomics"
    &filterQuery=TAXONOMY:9606
    &size=20
```

### Programmatic Discovery Script

```python
import requests
from Bio import Entrez

# PRIDE REST API — phosphoproteomics time series
r = requests.get(
    "https://www.ebi.ac.uk/pride/ws/archive/v2/projects",
    params={"keyword": "phosphoproteomics time series",
            "species": "Homo sapiens", "pageSize": 20}
)
for proj in r.json()["_embedded"]["projects"]:
    print(proj["accession"], proj["title"])

# OmicsDI — matched multi-omics
r2 = requests.get(
    "https://www.omicsdi.org/ws/dataset/search",
    params={"query": 'omics_type:"Transcriptomics" AND omics_type:"Proteomics"',
            "filterQuery": "TAXONOMY:9606", "size": 20}
)
for ds in r2.json()["datasets"]:
    print(ds["id"], ds["name"])

# GEO — RNA-seq time series
Entrez.email = "you@email.com"
handle = Entrez.esearch(db="gds",
    term="time series[Title] AND RNA-seq[Title] AND Homo sapiens[Organism]",
    retmax=20)
record = Entrez.read(handle)
print(record["IdList"])
```

### Pre-Screened Starting Datasets

| Dataset | Type | Accession | Notes |
|---|---|---|---|
| MCF10A EGFR/MAPK | Phospho + proteome | PXD030304 | TMT, 4 replicates, dose-response — ideal reference |
| PhosR benchmark HeLa | Phospho | PXD019127 | Used by PhosR pipeline — **recommended first study** |
| C2C12 myogenesis | Phospho + proteome | PXD (search) | Time-resolved kinase signaling |
| GEO COVID-19 | RNA-seq time series | GSE212041 | Longitudinal, well-annotated |
| GEO Crohn's disease | RNA-seq time series | GSE112366 | Multi-timepoint clinical |

### Pre-Screening Gates (check before creating YAML)

- SDRF file present in PRIDE submission (`factor value[time]` column exists)
- Raw files available (`.raw`/`.d`/`.wiff`) — not just processed tables
- Biological replicates ≥ 2 per timepoint (required by MSstats)
- Matched experiment: same cell line, same timepoints in both PRIDE and GEO
- OmicsDI cross-link exists for multi-omics studies

---

## Part 2 — YAML Checklist Format

Every dataset gets exactly **one YAML file** at `datasets/{accession}.yaml`.
It is the single source of truth across discovery, validation, pipeline execution, and DB ingestion.

```yaml
# datasets/PXD028735.yaml
# ═══════════════════════════════════════════
# SECTION 1: IDENTITY
# ═══════════════════════════════════════════
accession:
  ms:   "PXD028735"
  rna:  "GSE150318"
  doi:  "10.1038/s41467-..."

study_name: "TNF-alpha time series HeLa phosphoproteomics"
organism:   "Homo sapiens"
taxon_id:   9606
tissue:     "HeLa cells"
condition:  "TNF-alpha stimulation"
status:     "pending"   # pending | approved | rejected | ingested

# ═══════════════════════════════════════════
# SECTION 2: TIME SERIES VALIDITY
# ═══════════════════════════════════════════
time_series:
  confirmed: true
  timepoints: ["T0", "T15min", "T30min", "T1h", "T3h", "T6h"]
  unit: "minutes"       # minutes | hours | days
  baseline: "T0"
  n_timepoints: 6
  n_replicates: 3       # biological replicates per timepoint (must be >= 2)
  replicates_sufficient: true

# ═══════════════════════════════════════════
# SECTION 3: MASS SPEC LAYER
# ═══════════════════════════════════════════
ms_layer:
  present: true
  type: "phosphoproteomics"     # proteomics | phosphoproteomics | both
  acquisition: "DDA"            # DDA | DIA | TMT | iTRAQ
  instrument: "Orbitrap Fusion Lumos"
  instrument_cv: "MS:1002732"   # PSI-MS CV accession
  raw_files_available: true
  raw_format: ".raw"            # .raw | .d | .wiff
  sdrf_present: true
  sdrf_factor_time: true        # factor value[time] column present
  n_raw_files: 18               # timepoints × replicates
  proteowizard_compatible: true
  localization_score: ">=0.75"

# ═══════════════════════════════════════════
# SECTION 4: RNA-SEQ LAYER
# ═══════════════════════════════════════════
rna_layer:
  present: true
  type: "bulk RNA-seq"
  fastq_available: true
  srr_accessions:
    - "SRR11614566"
    - "SRR11614567"
    - "SRR11614568"
    - "SRR11614569"
  library_layout: "paired"
  strandedness: "reverse"
  genome_build: "GRCh38"

# ═══════════════════════════════════════════
# SECTION 5: MULTI-OMICS MATCHING
# ═══════════════════════════════════════════
matched_omics:
  same_cell_line: true
  same_timepoints: true
  same_stimulus: true
  same_lab: true
  id_mapping_possible: true
  cross_linked_in_omicsdi: true
  omicsdi_link: "https://www.omicsdi.org/dataset/pride/PXD028735"

# ═══════════════════════════════════════════
# SECTION 6: DATA INTEGRITY
# ═══════════════════════════════════════════
integrity:
  ms_checksums_api_verified: false   # filled by fetch_sample.py
  rna_checksums_api_verified: false
  ms_sha256: {}                      # {filename: sha256_hash}
  rna_md5: {}
  sdrf_validated: false              # filled by sdrf-pipelines validate

# ═══════════════════════════════════════════
# SECTION 7: PIPELINE COMPATIBILITY
# ═══════════════════════════════════════════
pipeline:
  ms_pipeline_compatible: true
  rna_pipeline_compatible: true
  maxquant_version_tested: null      # filled after run: e.g. "2.4.2"
  nfcore_rnaseq_version: null        # filled after run: e.g. "3.14.0"
  rnaseq_mapping_rate_ok: null       # filled after QC
  mzqc_pass: null                    # filled after mzQC check

# ═══════════════════════════════════════════
# SECTION 8: CURATION DECISION
# ═══════════════════════════════════════════
curation:
  curated_by: "Abhinav Mishra"
  date_added: "2026-03-27"
  date_approved: null
  rejection_reason: null
  notes: >
    Well-characterized benchmark. Used in PhosR paper.
    RNA-seq from same lab but separate GEO submission.
    Timepoints confirmed matching in publication.
  priority: "high"     # high | medium | low
  db_study_id: null    # filled after DB insert by run_pipeline.sh

# ═══════════════════════════════════════════
# SECTION 9: PHASE 5 PIPELINE META — ASPIRATIONAL, NOT IMPLEMENTED
# apps/api/scripts/ingest_study.py reads NO YAML: it takes --protein-dir /
# --phospho-dir / --rna-dir CLI arguments. The meta.layers block below is a
# planned format only; in particular no PXD028735 phospho layer can be
# produced today (run_pipeline.sh --layer phospho exits 2; the MSstatsPTM
# route is an unvalidated scaffold).
# ═══════════════════════════════════════════
meta:
  study_name:    "TNF-alpha time series HeLa phosphoproteomics"
  description:   "HeLa cells stimulated with TNF-alpha sampled at T0 to T6h"
  time_unit:     "hours"
  baseline:      "T0"
  taxon_id:      9606
  tissue_bto:    "BTO:0000567"
  disease_mondo: "MONDO:0004979"
  publication:
    doi:     "10.1038/s41467-xxx"
    pmid:    "12345678"
    journal: "Nature Communications"
    year:    2024
  layers:
    phospho:
      lfc_matrix:  "results/clean/phospho/phospho_logFC_matrix.csv"
      pride:       "PXD028735"
      out_dir:     "/data/storage/PXD028735"
    rna:
      lfc_matrix:  "results/clean/rna/rna_logFC_matrix.csv"
      geo:         "GSE150318"
      out_dir:     "/data/storage/GSE150318"
```

### YAML Status Lifecycle

```
pending  →  approved  →  ingested
               ↓
            rejected  (reason in rejection_reason field)
```

`run_pipeline.sh` automatically writes back `status: ingested`, `db_study_id`,
`maxquant_version_tested`, and all integrity hashes on successful completion.

### validate_checklist.py (run before every pipeline trigger)

```python
import yaml, sys, glob

REQUIRED_FIELDS = {"accession","organism","taxon_id","status","time_series","curation"}

def validate(path):
    with open(path) as f:
        d = yaml.safe_load(f)
    errors = []
    for field in REQUIRED_FIELDS:
        if field not in d:
            errors.append(f"Missing required field: {field}")
    ts = d.get("time_series", {})
    if not ts.get("confirmed"):
        errors.append("time_series.confirmed must be true")
    if ts.get("n_replicates", 0) < 2:
        errors.append("n_replicates must be >= 2")
    if ts.get("baseline") not in ts.get("timepoints", []):
        errors.append("baseline must be in timepoints list")
    ms  = d.get("ms_layer",  {}).get("present", False)
    rna = d.get("rna_layer", {}).get("present", False)
    if not ms and not rna:
        errors.append("At least one layer (ms or rna) must be present")
    if ms:
        if not d["ms_layer"].get("raw_files_available"):
            errors.append("ms_layer.raw_files_available must be true")
        if not d["ms_layer"].get("sdrf_factor_time"):
            errors.append("ms_layer.sdrf_factor_time must be true")
    if rna:
        if not d["rna_layer"].get("fastq_available"):
            errors.append("rna_layer.fastq_available must be true")
        if not d["rna_layer"].get("srr_accessions"):
            errors.append("rna_layer.srr_accessions must not be empty")
    if ms and rna:
        mo = d.get("matched_omics", {})
        if not mo.get("same_timepoints"):
            errors.append("matched_omics.same_timepoints must be true")
        if not mo.get("id_mapping_possible"):
            errors.append("matched_omics.id_mapping_possible must be true")
    return errors

if __name__ == "__main__":
    files = glob.glob("datasets/*.yaml")
    all_pass = True
    for f in files:
        errors = validate(f)
        if errors:
            print(f"FAIL {f}:")
            for e in errors: print(f"  - {e}")
            all_pass = False
        else:
            print(f"PASS {f}")
    sys.exit(0 if all_pass else 1)
```

### counts.yaml — PRISMA audit trail

Update at each stage to maintain a reproducible, publishable record:

```yaml
identified:      142   # total API hits across all 3 sources
after_dedup:      89   # after DOI deduplication
after_screen:     34   # passed title screen
after_checklist:  21   # passed validate_checklist.py
after_integrity:  19   # passed checksum + SDRF
after_qc:         16   # passed mzQC + MultiQC
after_harmonise:  15   # ID mapping > 50%
ingested:         12   # curator approved + in DB
```

---

## Part 3 — PRISMA Curation Flow

Each stage maps to a script or process in ChronosForge:

| Stage | Script / Process | Pass Criterion |
|---|---|---|
| API Search | `data/ms/fetch_sample.py`, `data/rna/fetch_sample.py`, OmicsDI API | Returns results |
| Deduplication | DOI/accession match across sources | Unique accessions only |
| Title Screen | Keyword filter on API metadata | time_series + correct organism |
| YAML Checklist | `datasets/validate_checklist.py` | All mandatory gates pass |
| Data Integrity | `fetch_sample.py` SHA-1/MD5 + `sdrf-pipelines validate` | Hashes match PRIDE API |
| Pipeline QC | MaxQuant → mzQC thresholds, STAR → MultiQC mapping rate | mzqc_pass + mapping_rate > 70% |
| Harmonisation | `etl/clean_to_timeseries.py` UniProt ↔ Ensembl ID map | > 50% feature IDs resolved |
| Curator Approval | Manual YAML review, `priority` + `notes` set | Human sign-off |
| DB Ingestion | `apps/api/scripts/ingest_study.py` | status: ingested |

---

## Part 4 — Action Sequence (Current Status: Pre-Curation)

### Now — Before First Study

1. **Run Phases 1–5 on PXD019127** (PhosR benchmark — smallest, best-documented):
   ```bash
   bash run_pipeline.sh --study-id PXD019127 --layer protein --execution-mode real --ms-time-unit minutes --organism "Homo sapiens" --ms-enrichment none
   ```
   (The default `--execution-mode` is `synthetic`; real runs must pass
   `--execution-mode real`, `--ms-time-unit` (from the study design), `--organism`
   and `--ms-enrichment none`. `--ms-enrichment none` asserts that the MS input is an
   **unenriched global-proteome acquisition**: protein and phospho layers must come
   from separate acquisitions, and a protein roll-up of phospho-enriched evidence is
   not global protein abundance. If PXD019127 provides only phospho-enriched runs, no
   real protein layer can be built from it. `--layer phospho` is blocked and exits 2
   until a validated site-level statistical route exists; the MSstatsPTM route is an
   unvalidated scaffold.)
   Fix every bug before touching curation. Common failures:
   - MaxQuant `mqpar.xml` path injection via `xml.etree` fails → use Copilot prompt below
   - nf-core/rnaseq genome index times out → add `--save_reference true` from the start

   **Copilot prompt if MaxQuant fails:**
   ```
   MaxQuant throws "No spectra found" on mzML files from ProteoWizard.
   Debug mqpar_template.xml path injection via xml.etree, fix MAXQUANT
   process in modules/maxquant.nf. Add PRE_FLIGHT process that validates
   each mzML has >0 MS2 spectra using pymzml before MaxQuant submission.
   Fail with clear error message if any mzML is empty.
   ```

2. **Commit `datasets/_template.yaml`** — the canonical starting point every
   new study copies. Includes all 9 sections + meta block from Phase 5.
   ```bash
   cp datasets/_template.yaml datasets/PXD019127.yaml
   python datasets/validate_checklist.py   # must pass
   ```

### After First Successful Ingest

3. **Add Slack alerting** (silent failures on study 5 are worse than noisy ones on study 1):
   ```
   Add Nextflow process ALERT_ON_FAILURE that triggers on any INTEGRITY_CHECK
   or MZQC_CHECK failure: POST to Slack webhook with failed file name, stage,
   expected vs actual hash, Nextflow task ID. Read SLACK_WEBHOOK_URL from env.
   Add pytest test with mocked webhook asserting correct payload on failure.
   ```

### After 3–5 Studies

4. **Add provenance endpoint** (useful for curator dashboard and debugging):
   ```
   Build FastAPI GET /api/provenance/{study_id} that reads
   full_prov_graph.jsonld from /data/storage/{accession}/ro_crate/,
   parses with Python prov library, returns JSON:
   {pipeline_stages: [{name, start, end, container, input_files,
   output_files, sha256}]}. Add GET /api/provenance/{study_id}/file/{filename}
   returning full hash chain for one file across all stages.
   Write pytest tests using a fixture RO-Crate JSON-LD file.
   ```

5. **Add multi-organism support** when first non-human study is ready:
   ```
   Extend ms_pipeline/main.nf and rna_pipeline/run_rnaseq.sh with --organism
   param: human (GRCh38), mouse (GRCm39), rat (Rnor6). Auto-select FASTA,
   genome index, UniProt ID mapping source per organism.
   ```

### After 10+ Studies

6. **Automate PRIDE onboarding** from the web UI:
   ```
   Add FastAPI POST /api/studies/import/pride accepting {accession, study_name,
   organism}. Call pridepy to fetch metadata + SDRF, validate with sdrf-pipelines,
   auto-generate datasets/{accession}.yaml meta block from SDRF factor value[time]
   and instrument CV terms. Enqueue Celery task running run_pipeline.sh.
   Stream progress via WebSocket at /ws/ingest/{task_id}. Include Celery task
   definition, error states (PENDING/RUNNING/FAILED/COMPLETE), pytest tests
   with mocked pridepy responses.
   ```

### When Scaling

7. **Batch MaxQuant** for large datasets (>30 raw files):
   ```
   MAXQUANT process exceeds 32GB RAM on 48 raw files. Implement batching:
   split into groups of 12, run MaxQuant in parallel, merge evidence.txt
   with MERGE_EVIDENCE process before MSstats. Preserve Run numbers across batches.
   ```

### Summary Table

| When | Action |
|---|---|
| Now | Phases 1–5 on PXD019127, fix bugs, commit `_template.yaml` |
| After first ingest | Slack alerting |
| After 3–5 studies | Provenance endpoint, multi-organism |
| After 10+ studies | PRIDE import automation, SDRF auto-annotation |
| When scaling | MaxQuant file batching |

---

*ChronosForge curation reference — Abhinav Mishra, March 2026*
