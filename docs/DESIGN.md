# ChronosForge: design

ChronosForge is the raw-data front end of the PhosKinTime ecosystem. It runs
public pipelines on raw MS and RNA-seq files, records exactly what ran, and
hands over files that ptmcurve can read. That is where it ends.

```python
from chronosforge import Raw

raw = Raw("studies/trk_neuroblastoma.toml")
raw.check()     # files, design, versions, engines; lists everything missing at once
raw.fetch()     # download the raw files the design names
raw.phospho()   # search the phospho-enriched runs (site localisation on)
raw.protein()   # search the unenriched runs only
raw.mrna()      # nf-core/rnaseq, then the long table for ptmcurve
raw.exports()   # what to hand to the next tool, and whether it can read it
raw.release()   # checksums, provenance, finalised copy
```

## What it does

- **Reads one study file** (`studies/<id>.toml`): organism, accessions,
  references, and one table per layer (acquisition, label, enrichment, design
  file, time unit). The design for MS comes from an SDRF, for RNA from a
  sample sheet.
- **Builds and runs a command** for each step, prints it before running it,
  and leaves Nextflow's, FragPipe's or MaxQuant's own progress output alone. Python
  builds the command and reads the outputs; there is no Nextflow or R code of
  our own.
- **Engines.** `fetch()`: nf-core/fetchngs 2.0.0, or aria2 over FTP for a
  subset of a PRIDE project. `phospho()`/`protein()`: FragPipe headless or MaxQuant for
  DDA (where no container engine is available), bigbio/quantms 1.10.0
  (DDA) or bigbio/quantmsdiann v2.3.0 (DIA). `mrna()`: nf-core/rnaseq 3.28.0.
  quantms and quantmsdiann have no conda profile, so without Docker,
  Singularity, Apptainer or Podman they can only be dry-run.
- **Adopts existing tables.** `raw.adopt(layer, file)` takes a table that
  somebody already produced (for example the authors' FragPipe output on
  PRIDE) instead of running a pipeline, and records its source, checksum and
  tool version.
- **Records the run**: command, parameters, pipeline release and commit,
  Nextflow version, container digests when there are any, input checksums,
  times and exit status, in the `hpc_storage` provenance format. A step that
  finished with unchanged inputs, parameters and versions is skipped.
- **Releases** a finished, validated run through `hpc_storage`'s manifest,
  SHA-256, atomic finalisation and ledger.

## What it does not do

No statistics. No fold changes. No identifier mapping. No imputation. No
normalisation. No merging of layers or of enriched and unenriched runs. No
silent defaults: a missing time unit, enrichment, organism or replicate is an
error that names the file and the field. Nothing is dropped without being
counted, with its reason.

## The hand-off to ptmcurve

| layer | what ChronosForge hands over | read by ptmcurve today |
|---|---|---|
| phospho, adopted FragPipe 18/19 `<mod>.tsv` or 21–24 `combined_site_<mod>.tsv` | the table as it is, plus a design file | yes |
| protein, adopted FragPipe `combined_protein.tsv` | the table as it is, plus a design file | no: ptmcurve reads site tables |
| phospho / protein from quantms or quantmsdiann | the QPX dataset and the SDRF, unconverted | planned (ptmcurve does not read QPX yet) |
| phospho from FragPipe run here | FragPipe's site table, plus a design file | yes for 21–24 `combined_site_<mod>.tsv`; no for FragPipe 25's single `combined_site.tsv` |
| protein from FragPipe run here | `combined_protein.tsv`, plus a design file | no |
| phospho from MaxQuant run here | `combined/txt/Phospho (STY)Sites.txt`, plus a design file | yes, by ptmcurve's README; its tests use MaxQuant 1.3.0.5 files, not 2.9.0 |
| protein from MaxQuant run here | `combined/txt/proteinGroups.txt`, plus a design file | no |
| mRNA | a long table from `salmon.merged.gene_tpm.tsv`: log2 TPM, one row per gene × sample | yes (ptmcurve long table) |

The design file for `ptmcurve --design` has the columns ptmcurve documents:
`sample, condition, replicate, time, time_unit`, with `tech_replicate` and
`exclude` where needed. `exports()` returns one row per file: layer, file,
whether ptmcurve reads it today, and the line that hands it on.

mRNA values: a TPM of 0 is left missing (no pseudocount) and counted per gene
and time. A gene name that occurs twice is reported and left out, never
merged. The Ensembl id is kept next to the table, because ptmcurve rejects any
column it does not know.

## Where it runs

On a laptop, a server or a cluster, chosen by Nextflow profile only. No
scheduler is assumed. The environment is pinned with pixi (`pixi.toml`,
`pixi.lock`); conda/mamba profiles serve fetchngs and rnaseq.

## Status

The code is tested offline, on invented files marked as invented. No pipeline
has been run on real data by this project. See `docs/checked.md` for every
fact that was checked against a primary source, and `docs/not-validated.md`
for what has not been validated.
