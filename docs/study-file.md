# Study file reference

A study is one TOML file, `studies/<id>.toml`, plus its design files. Copy
`studies/_template.toml` to start. The pilot, `studies/trk_neuroblastoma.toml`,
is a complete example.

Relative paths are resolved against the folder of the study file. `~` and
`$VARS` are expanded. Unknown keys are errors (a misspelt key would otherwise
be silently ignored).

## Fields

`<layer>` is `phospho`, `protein` or `mrna`. "Required" inside a
`[layers.<layer>]` or `[adopt.<layer>]` table means required when that table
exists.

| key | type | required | allowed | meaning |
|---|---|---|---|---|
| `schema_version` | integer | yes | `1` | Version of this schema. |
| `id` | string | yes |  | Study id; must equal the file name without .toml. |
| `title` | string | yes |  | Short title of the study. |
| `status` | string | yes | `pending`, `approved`, `rejected` | Curation status. |
| `rejection_reason` | string | no |  | Why the study was rejected (required if rejected). |
| `curated_by` | string | no |  | Who curated the study file. |
| `organism.name` | string | yes |  | Scientific name, as in the dataset's record. |
| `organism.taxon` | integer | yes |  | NCBI taxon id. |
| `accessions.pride` | list | no |  | PRIDE / ProteomeXchange ids (PXD...). |
| `accessions.geo` | list | no |  | GEO series (GSE...). |
| `accessions.sra` | list | no |  | SRA / ENA run or project ids. |
| `accessions.doi` | list | no |  | Publications describing the data. |
| `references.protein_fasta` | string | no |  | Protein FASTA for MS searches. |
| `references.genome_fasta` | string | no |  | Genome FASTA for nf-core/rnaseq. |
| `references.annotation_gtf` | string | no |  | Gene annotation (GTF) for nf-core/rnaseq. |
| `run.profile` | string | yes |  | Nextflow profile(s), e.g. 'mamba' or 'apptainer'. |
| `run.work` | string | yes |  | Nextflow work folder. |
| `run.outdir` | string | yes |  | Folder for every output of this study. |
| `run.conda_cache` | string | no |  | NXF_CONDA_CACHEDIR (default: the pixi one). |
| `run.nextflow_config` | list | no |  | Extra -c config files (institutional). |
| `run.profiles` | table | no |  | Profile per pipeline, e.g. {quantms = 'apptainer'}. |
| `pipelines.fetchngs` | string | no | `2.0.0` | nf-core/fetchngs release. |
| `pipelines.quantms` | string | no | `1.10.0` | bigbio/quantms release. |
| `pipelines.quantmsdiann` | string | no | `v2.3.0` | bigbio/quantmsdiann release. |
| `pipelines.rnaseq` | string | no | `3.28.0` | nf-core/rnaseq release. |
| `fragpipe.executable` | string | no |  | Path to fragpipe/bin/fragpipe (you install it). |
| `fragpipe.version` | string | no |  | FragPipe version you installed, e.g. '25.0'. |
| `fragpipe.workflow_phospho` | string | no |  | Workflow file for phospho, e.g. LFQ-phospho. |
| `fragpipe.workflow_protein` | string | no |  | Workflow file for protein, e.g. LFQ-MBR. |
| `fragpipe.threads` | integer | no |  | --threads (0: FragPipe chooses). |
| `fragpipe.ram` | integer | no |  | --ram in GB (0: FragPipe chooses). |
| `maxquant.dir` | string | no |  | MaxQuant folder holding bin/MaxQuantCmd.dll (you install it). |
| `maxquant.version` | string | no |  | MaxQuant version you installed, e.g. '2.9.0.0'. |
| `maxquant.threads` | integer | no |  | numThreads in mqpar.xml (0: MaxQuant's default). |
| `params.fetchngs` | table | no |  | Extra fetchngs parameters (name = value). |
| `params.quantms` | table | no |  | Extra quantms parameters. |
| `params.quantmsdiann` | table | no |  | Extra quantmsdiann parameters. |
| `params.rnaseq` | table | no |  | Extra rnaseq parameters. |
| `params.fragpipe` | table | no |  | Workflow overrides (key = value) for FragPipe. |
| `params.maxquant` | table | no |  | mqpar.xml overrides (element = value) for MaxQuant. |
| `release.root` | string | no |  | Folder named 'results' that releases go under. |
| `release.ledger_dir` | string | no |  | External digest ledger (outside release.root). |
| `release.project` | string | no |  | Project id, e.g. 'TRK_NB' (A-Z, 0-9, _; 3-32). |
| `release.dataset` | string | no |  | Dataset id, e.g. 'PXD054441'. |
| `release.analysis` | string | no |  | Analysis id, e.g. 'SHSY5Y_NTRK1'. |
| `release.version` | string | no |  | Release version vX.Y.Z; never reused. |
| `layers.<layer>.design` | string | yes |  | SDRF (MS) or sample sheet (mRNA). |
| `layers.<layer>.time_unit` | string | yes |  | Unit of bare times: s, min or h (d -> h). |
| `layers.<layer>.engine` | string | yes |  | fragpipe, maxquant, quantms, quantmsdiann or rnaseq. |
| `layers.<layer>.raw_dir` | string | yes |  | Where the raw files are, or will be downloaded. |
| `layers.<layer>.acquisition` | string | no | `DDA`, `DIA` | MS only: DDA or DIA. |
| `layers.<layer>.label` | string | no |  | MS only: 'label free', 'TMT', ... as in the SDRF. |
| `layers.<layer>.enrichment` | string | no | `phospho`, `none` | MS only: phospho or none. |
| `layers.<layer>.condition_columns` | list | no |  | MS only: SDRF columns of the condition. |
| `layers.<layer>.time_column` | string | no |  | MS only: SDRF column holding the time. |
| `layers.<layer>.replicate_column` | string | no |  | MS only: SDRF column of the biological replicate. |
| `layers.<layer>.tech_replicate_column` | string | no |  | MS only: SDRF column of the technical replicate. |
| `layers.<layer>.exclude` | table | no |  | Runs to leave out: {sample = 'reason'}. |
| `adopt.<layer>.file` | string | yes |  | Where the adopted table is (or will be) on disk. |
| `adopt.<layer>.source` | string | yes |  | Where it came from, in words. |
| `adopt.<layer>.url` | string | no |  | Download URL of the table. |
| `adopt.<layer>.tool` | string | yes |  | Tool that produced it, e.g. FragPipe. |
| `adopt.<layer>.tool_version` | string | yes |  | Its version, or 'unknown' and why. |
| `adopt.<layer>.design` | string | yes |  | ptmcurve design file for its samples. |
| `adopt.<layer>.sha256` | string | no |  | Expected SHA-256, if known. |

## Rules checked when the file is loaded

All problems are reported together. Each names the file and the field and
says how to fix it.

- `id` equals the file name without `.toml`.
- `status = "rejected"` needs `rejection_reason`.
- At least one accession or DOI is given.
- **MS layers** (`phospho`, `protein`) need `acquisition`, `label`,
  `enrichment`, `condition_columns` and `time_column`.
  - The `phospho` layer has `enrichment = "phospho"`; the `protein` layer has
    `enrichment = "none"`. A protein layer never comes from enriched runs.
  - `engine`: `quantms` is for DDA, `quantmsdiann` for DIA, and the FragPipe
    and MaxQuant routes here are for DDA.
  - Searching needs `references.protein_fasta`.
- **The mRNA layer** uses `engine = "rnaseq"` and needs
  `references.genome_fasta` and `references.annotation_gtf`.
- A layer's engine needs its release in `[pipelines]`. The release must be
  the one ChronosForge was checked against: fetchngs `2.0.0`, quantms
  `1.10.0`, quantmsdiann `v2.3.0` (with the `v`), rnaseq `3.28.0`.
- `engine = "fragpipe"` needs `fragpipe.executable`, `fragpipe.version` and
  the workflow for that layer. ChronosForge never downloads FragPipe and never
  accepts its licence for you.
- `engine = "maxquant"` needs `maxquant.dir` (the unpacked MaxQuant folder,
  with `bin/MaxQuantCmd.dll`) and `maxquant.version`. ChronosForge never
  downloads MaxQuant and never accepts its licence for you. Its runs must be
  all `.d`/`.d.zip` (Bruker timsTOF) or all `.raw` (Thermo), and no sample
  name may contain `___`.
- `time_unit` is `s`, `min` or `h`; `d` is accepted and stored as hours.

## Rules checked when a design is read

### MS: an SDRF (tab-separated)

One row per raw file. Columns (names are matched case-insensitively):

| column | use |
|---|---|
| `source name` | required by the SDRF specification |
| `comment[data file]` | the raw file; the sample name is the file name without `.d.zip`, `.d`, `.raw`, `.mzML`, `.wiff` |
| `characteristics[enrichment process]` | must be `enrichment of phosphorylated protein` (phospho) or `no enrichment` (none), and must match the layer |
| `layers.<layer>.replicate_column` | the biological replicate (default `characteristics[biological replicate]`) |
| `layers.<layer>.tech_replicate_column` | the technical replicate, if any (default `comment[technical replicate]`) |
| `layers.<layer>.time_column` | the time: `T60`, `T6h`, `10 min`, `24 h`, or a bare number in the layer's unit |
| `layers.<layer>.condition_columns` | joined with `+` to give the condition |
| `comment[file uri]` | where `fetch()` downloads the file from, if present |
| `comment[proteomics data acquisition method]`, `comment[label]` | if present, must agree with the layer |

### mRNA: a sample sheet (CSV or TSV)

`sample, condition, replicate, time, strandedness`, and `fastq_1` (plus
`fastq_2` for paired reads) or `run_accession` (downloaded by `fetch()`).
ChronosForge writes the sample sheet that nf-core/rnaseq reads, with only the
columns its schema knows.

### Both

- A time with its own unit is converted to the layer's unit, and the
  conversion is reported (for example `1 time value(s) converted h -> min`).
- Two runs with the same condition, replicate, time and technical replicate
  are an error.
- Fewer than two biological replicates for a condition and time is a
  warning.
- `exclude = { sample = "reason" }` leaves runs out; they are counted with
  their reason. Naming a sample that is not in the design is an error.
- A sample name that occurs twice is an error.

## Status

`pending` → `approved`, or `rejected` with a reason. While a study is
`pending`, steps run only with `dry_run=True`. See the screening gates in
`ChronosForge_Curation_Reference.md`.

## Release

`[release]` is needed only by `raw.release()`. The release goes to
`<root>/<project>/<dataset>/<analysis>/<version>`, where `root` is a folder
named `results`, as hpc_storage requires. The digest ledger goes in
`ledger_dir`, which must lie outside `root`. A version that already exists is
never overwritten: set a new `version`.
