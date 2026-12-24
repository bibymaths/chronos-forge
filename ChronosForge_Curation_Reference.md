# ChronosForge: dataset curation reference

> **Scope:** how to find a public time-course dataset, screen it, and decide
> whether ChronosForge should process it. A study that passes is written down
> as a study file, `studies/<id>.toml` (see `docs/study-file.md`). Every dataset
> fact in a study file must be checked in the dataset's own record; record what
> you checked and when (see `docs/checked.md`).

This guide replaces an older version that described PXD028735 as a TNF
phosphoproteomics time course in HeLa cells, PXD019127 as HeLa, PXD030304 as an
MCF10A EGFR/MAPK phospho study, and GSE150318 with SRR11614566–69 as matching
RNA-seq. None of that was true; `docs/checked.md` lists what those records
actually say.

---

## Part 1: finding datasets

### Primary sources

| Source | Type | API / URL |
|---|---|---|
| PRIDE / ProteomeXchange | mass spectrometry (phospho and proteome) | `https://www.ebi.ac.uk/pride/ws/archive/v3/` |
| GEO / SRA / ENA | RNA-seq | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/`, `https://www.ebi.ac.uk/ena/portal/api/` |
| OmicsDI | matched multi-omics | `https://www.omicsdi.org/ws/dataset/search` |

To read a PRIDE record: `GET .../v3/projects/<PXD>` (title, organisms,
instruments, references) and `GET .../v3/projects/<PXD>/files/all` (file names,
sizes, categories and, when the archive has them, checksums). To read a GEO
series: `esearch db=gds term=<GSE>[ACCN]`, then `esummary`. To check SRA runs:
the ENA `filereport` endpoint with `result=read_run`.

### Datasets that have been checked

| Dataset | Accession | What the record says (checked 2026-12-24) | Use |
|---|---|---|---|
| Trk signalling in neuroblastoma (Maher et al. 2024) | PXD054441 | human; timsTOF Pro DDA; label-free; total proteome and TiO2 phosphoproteome; 0, 10 min, 45 min, 24 h; 3 biological × 2 technical replicates; FragPipe search tables deposited | **pilot**: `studies/trk_neuroblastoma.toml`, `docs/PILOT.md` |
| LFQ benchmark (doi:10.1038/s41597-022-01216-6) | PXD028735 | "A comprehensive LFQ benchmark dataset to validate data analysis pipelines"; organisms human, yeast (*Candida albicans* in the record) and *E. coli*; "No PTMs are included in the dataset" | not a time course: do not use |
| PhosR | PXD019127 | rat | not checked further |
| ProCan-DepMapSanger | PXD030304 | proteome map of 949 cancer cell lines, SWATH DIA | not a time course: do not use |
| COVID-19 neutrophils | GSE212041 | human; longitudinal; RNA-seq ("Expression profiling by high throughput sequencing"); 781 samples | candidate only: design not checked |
| Crohn's disease epithelium | GSE112366 | human; **microarray** ("Expression profiling by array") | not RNA-seq: do not use with `mrna()` |
| killifish fin biopsies | GSE150318 | *Nothobranchius furzeri*; two time points in early adult life | not related to any MS study here |

### Screening gates

`Raw("studies/<id>.toml").check()` applies these as checks. A study cannot
be `approved` while one of them fails.

1. **Raw files available** (`.raw`, `.d`/`.d.zip`, `.wiff`, `.mzML`, FASTQ),
   or an existing table that `adopt()` can take instead.
2. **A design for every run**: condition, replicate and time, from an SDRF
   (MS) or a sample sheet (RNA). A design copied from a paper names the paper
   and table it came from.
3. **A time unit for every layer** (`s`, `min` or `h`). Days are converted to
   hours and the conversion is reported.
4. **At least two biological replicates per condition and time.** Fewer is
   reported; it is not an error, because ptmcurve can still read the data,
   but its replicate statistics will be missing.
5. **Enrichment declared for every MS run.** Phospho-enriched and unenriched
   runs stay in separate layers. A protein layer never comes from enriched runs.
6. **Organism and taxon id** stated, and the same in every layer.
7. **Matched layers** (when there are several): the same biological system
   and the same time points. ChronosForge does not merge layers; this gate only
   says whether a comparison downstream makes sense.

### Status

Each study file has a `status`:

```
pending  →  approved
   ↓
rejected   (the reason goes in `rejection_reason`)
```

- `pending`: being curated; the pipelines may be run with `dry_run=True` only.
- `approved`: the gates pass and a person has signed off; steps may run.
- `rejected`: kept as a record of why the dataset was not used.

### PRISMA-style counts

When screening many datasets, keep a count at each step (identified, after
de-duplication, after title screen, after the gates, approved) in
`studies/screening_counts.toml`, with the date and the query used. Counts are
written by hand; ChronosForge does not search archives for you.
