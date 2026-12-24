# What was checked, where, and when

Every dataset fact, pipeline parameter and release used by ChronosForge is
listed here with its source and the date it was read. Anything not listed is
**unverified**. All checks below were made on **2026-12-24** unless a row says
otherwise.

## Datasets

The legacy files named in this section (`data/idmap`, `ms_pipeline/`, `etl/`)
were removed on `feat/retire-legacy`; their last state is tagged
`v0.1.0-legacy`.


| claim in the old repository | what the record says | source |
|---|---|---|
| PXD028735 is a TNF phospho time course in HeLa | "A comprehensive LFQ benchmark dataset to validate data analysis pipelines on modern day acquisition strategies in proteomics"; organisms *Candida albicans* (yeast), *Escherichia coli*, *Homo sapiens*; "No PTMs are included in the dataset"; doi:10.1038/s41597-022-01216-6 | PRIDE API v3 `projects/PXD028735` |
| PXD019127 is HeLa (PhosR benchmark) | organism *Rattus norvegicus* (rat); title "PhosR enables processing and functional analysis of phosphoproteomic data" | PRIDE API v3 `projects/PXD019127` |
| PXD030304 is MCF10A EGFR/MAPK phospho, TMT | "Pan-cancer proteomic map of 949 human cell lines (ProCan-DepMapSanger)", SWATH DIA, TripleTOF 6600; doi:10.1016/j.ccell.2022.06.010 | PRIDE API v3 `projects/PXD030304` |
| GSE150318 is the matching RNA-seq time course | "Longitudinal RNA-Seq study of *Nothobranchius furzeri* fin biopsies", taxon *Nothobranchius furzeri*, 228 samples | NCBI E-utilities `esummary db=gds id=200150318` |
| SRR11614566–SRR11614569 are four runs of GSE150318 | all four are *Balanus glandula* WGS runs of PRJNA628613 / SRP258684 (HiSeq X Ten), unrelated to GSE150318 | ENA portal `filereport result=read_run` |
| Q04864 is NFKB2 | Q04864 is "Proto-oncogene c-Rel", gene REL; NFKB2 is Q00653 (Ensembl ENSG00000077150) | UniProt REST, release 2026_04 |
| `data/idmap` was built from UniProt | 19 of 167 rows disagree with UniProt; see `data/idmap/README.md` | UniProt REST, release 2026_04 |
| `rocker/tidyverse:4.3` runs MSstats | the image is the rocker tidyverse stack; MSstats and MSstatsConvert are Bioconductor packages that it does not install (see the note below) | `ms_pipeline/modules/msstats.nf`; rocker-versioned2 |
| ingestion posts to chronosptm at `POST /api/v1/studies/{id}/layers/{layer}` | chronosptm `backend/main.py` at e60d13a defines only GET routes (`/health`, `/api/v1/studies`, `/search`, `/visualize`, `/export`, `/records`, `/export/ptmcurve`, `/export/ptmcurve/metadata`, `/studies/{id}/upload`) | github.com/bibymaths/chronosptm @ e60d13a40a70 |

Note on the MSstats image: `ms_pipeline/modules/msstats.nf` runs
`msstats_format.R` and `msstats_compare.R` in `rocker/tidyverse:4.3`; both
scripts start with `library(MSstats)` (`msstats_format.R` also loads
`MSstatsConvert`). rocker-versioned2's `scripts/install_tidyverse.sh` (master
branch, read 2026-12-24) installs tidyverse, devtools, rmarkdown, BiocManager,
vroom, gert and database back-ends, and no Bioconductor proteomics package.
The image itself was not pulled, because containers cannot run on the
development server, and the 4.3 tag was not checked separately.

## PXD054441 (the pilot)

| fact | value | source |
|---|---|---|
| title | "Temporal (phospho-)proteomic profiling of neurotrophic receptor tyrosine kinase signalling in neuroblastoma cells" | PRIDE API v3 |
| organism, instrument | *Homo sapiens*; timsTOF Pro | PRIDE API v3 |
| files on PRIDE | 444: 439 RAW (`.d.zip`), 4 SEARCH, 1 EXPERIMENTAL DESIGN; 792.07 GB in total | PRIDE API v3 `files/all` |
| checksums on PRIDE | an MD5 for every file: 445 entries, none empty, including all 48 pilot raw files, `STY_79.9663.tsv` (`4c8e8a23dc1fb9febac48f781bf65407`) and `Proteome_combined_protein.tsv` (`30d99fa4c3659a6a663582ee4c3eaa2b`). **Corrected 2026-12-24**: this row first said "none", from the `checksum` field of `files/all`, which is empty; the MD5s are in a separate list | PRIDE API v3 `files/checksum/PXD054441`, 2026-12-24 |
| SEARCH files | `STY_79.9663.tsv` (84 157 089 B), `Phosphoproteome_combined_modified_peptide.tsv` (310 883 887 B), `Phosphoproteome_combined_protein.tsv` (22 198 055 B), `Proteome_combined_protein.tsv` (29 048 950 B) | PRIDE API v3 |
| SDRF on PRIDE | `PXD054441_community_annotated.sdrf.tsv`, 439 rows, sha256 `141dc446a483ecc7da04d78a0f241b371eb3e26c20f8162fca3bf66283623771`. **Not usable as a design**: every row, including the Proteome runs, says `enrichment of phosphorylated protein`; `biological replicate` is 1 everywhere; it has no time, cell line, receptor or ligand column | PRIDE FTP |
| design | 9 cell lines (SH-SY5Y, NBLS, NLF, each × NTRK1/2/3), ligands NGF/BDNF/NT-3 at 100 ng/ml, times 0, 10 min, 45 min and 24 h, 3 biological × 2 technical replicates; 216 proteome + 216 phospho runs; DDA (PASEF) on timsTOF Pro; TiO2 enrichment of 90 % of each digest, 10 % kept for the total proteome | Maher et al. 2024, *Sci Data*, doi:10.1038/s41597-024-03965-y (PMC11467210), Methods and Technical Validation |
| file → condition map | Supplementary Tables S1 (proteome) and S2 (phospho); all 432 names match a PRIDE file after removing spaces and asterisks | Europe PMC `PMC11467210/supplementaryFiles` |
| PRIDE files not in S1/S2 | 7 NLF phospho runs: `NLfTRK_Phos1_S3-A1_1_10706`, `NLfTRK_Phos1_S3-A2_1_10729`, `NLfTRK_Phos1_S4-A1_1_10705`, `NLfTRK_Phos13_S3-A1_1_10730`, `NLfTRK_Phos13_S3-A1_1_10731`, `NLfTRK_Phos13_S3-A2_1_10733`, `NLfTRK_Phos13w_S3-A1_1_10732` | PRIDE file list vs S2 |
| removed by the authors | `221012kw_SMaherProteomeNLF2_S1-A3_1_11597` (asterisk in S1; 650 proteins) | paper, Usage Notes |
| search | FragPipe "18/19.1, latest version available at time of search", MSFragger, Homo sapiens UniProt Swiss-Prot (reviewed); database release not stated | paper, Methods |
| localisation | "localisation probability > 0.75" for the 16,744 quantified sites | paper, Technical Validation |

## Pipeline releases

| pipeline | release | tag commit | conda / mamba profile |
|---|---|---|---|
| nf-core/fetchngs | 2.0.0 | a41a9e370a3731188c713ac1a374ea10084f2491 | yes / yes |
| bigbio/quantms | 1.10.0 | 6a721f07e35d5a7892aea23d93914e125de1392a | **no** (docker, singularity, podman, apptainer only) |
| bigbio/quantmsdiann | v2.3.0 (the tag has a `v`; `2.3.0` does not exist) | b920876b7f6c68273f4fc9db0f1db4ceda5d3e51 | **no** (docker, singularity, podman, apptainer only) |
| nf-core/rnaseq | 3.28.0 | f24c6c0e9469d04975d87c3a8bf9020800978782 | yes / yes |

Source: GitHub `git/ref/tags/<tag>`, and each release's `nextflow.config`.

### Parameters used (from each release's `nextflow_schema.json`)

- **fetchngs 2.0.0**: `--input` "File containing SRA/ENA/GEO/DDBJ or PRIDE
  (PXD) identifiers one per line"; `--proteomics_file_categories` (default
  `RAW`); `--download_method` (`aspera`, `aws`, `fastq-dl`, `ftp`, `sratools`;
  default `ftp`); `--nf_core_pipeline rnaseq`. It takes whole projects only:
  there is no parameter for a subset of a PRIDE project's files.
- **quantms 1.10.0**: `--input` (SDRF), `--database`, `--variable_mods`
  (default `Oxidation (M)`), `--enable_mod_localization` (off by default),
  `--onsite_algorithm` (default `lucxor`), `--search_engines` (default
  `comet`). DDA outputs: `qpx/` (published by default) and
  `quant_tables/*_msstats_in.csv` (`docs/output.md`). DIA has moved to
  quantmsdiann.
- **quantmsdiann v2.3.0**: `--input` (must be `.sdrf.tsv`), `--database`,
  `--variable_mods`, `--enable_mod_localization`, `--mod_localization`,
  `--enable_qpx_export` (off by default; "Requires --project_accession"),
  `--project_accession`.
- **nf-core/rnaseq 3.28.0**: `--input`, `--fasta`, `--gtf`, `--aligner`
  (default `star_salmon`), `--gtf_extra_attributes` (default `gene_name`).
  `salmon.merged.gene_tpm.tsv` is written by `tximeta/tximport` as
  `gene_id`, `gene_name`, then one column per sample, tab-separated, unquoted
  (`templates/tximport.r`, `build_table` uses `rowData[,1:2]`).

### The search FASTA does not reach QPX in quantmsdiann v2.3.0

`modules/bigbio/qpx/diann/main.nf` (QPX_DIANN) takes the DIA-NN report,
pg_matrix, SDRF, log and project accession, and no FASTA. `qpxc convert diann`
(qpx v1.1.2, `qpx/cli/convert.py`) has a `--protein-file`, described as
"Protein file for filtering", and no FASTA option for site positions. So with
these releases there is no parameter that sends the search FASTA into the QPX
export. ChronosForge reports this; it does not work around it.

### FragPipe (headless)

Read 2026-12-24 at fragpipe.nesvilab.org/docs/tutorial_headless.html,
tutorial_fragpipe_workflows.html, tutorial_fragpipe_outputs.html,
tutorial_setup_fragpipe.html and github.com/Nesvilab/FragPipe/releases/latest.

- Latest release: 25.0 (Linux asset `FragPipe-25.0-linux.zip`). Linux needs
  Java 17 or newer and glibc 2.28 or newer; Python and Mono are no longer
  required.
- Command: `<install>/bin/fragpipe --headless --workflow <file> --manifest
  <file> --workdir <dir>` (all four required; the workdir path must not
  contain spaces). Optional: `--threads`, `--ram` (GB), `--dry-run` ("prints
  commands, writes nothing"), `--resume`. `--config-diann` and
  `--config-python` were removed in 25.0. No `--version` flag is documented.
- Manifest (`.fp-manifest`): tab-separated; columns path, experiment (may be
  empty), bioreplicate (whole number or empty), data type (`DDA`, `DDA+`,
  `DIA`, `DIA-Quant`, `DIA-Lib`, `GPF-DIA`; anything else is read as DDA).
  Experiment characters other than letters, digits and underscores become
  underscores. Spaces in paths are not allowed. Whether a header line is
  allowed is not stated, so ChronosForge writes none.
- Workflows: text files of `name=value` lines in the installation's
  `workflows` folder. `LFQ-phospho`: "Default phosphoproteomics workflow with
  label-free quantification by IonQuant." `LFQ-MBR`: "Closed search followed
  by label-free quantification with IonQuant, including match-between-runs
  (MBR)." The database is set with `database.db-path=` (built-in workflows do
  not set it).
- Outputs: `fragpipe.workflow` (all settings of the run), `log_<date>_<time>.txt`,
  `fragpipe-files.fp-manifest`, `combined_protein.tsv`; since 25.0 one
  `combined_site.tsv` with a `Modification` column instead of one
  `combined_site_<mod>.tsv` per modification.
- **ptmcurve does not read FragPipe 25's `combined_site.tsv`**: its FragPipe
  reader lists `Modification` as a forbidden column ("no real example of it
  has been tested", `src/ingest/fragpipe.rs` at 95bf877ef6f2). It reads
  PXD054441's `STY_79.9663.tsv`, on which it was tested.
- Licence: academic users register at fragpipe.info and accept the University
  of Michigan Academic License Agreement and the Thermo RawFileReader and
  Bruker TDF-SDK agreements; commercial use needs a licence from Fragmatics.
  ChronosForge never downloads FragPipe or accepts a licence; the path comes
  from the study file.
- Memory: "very simple analyses may only need 8 GB of RAM, but large or
  complex analyses, and timsTOF data, will likely need 24 GB or more". Disk:
  for timsTOF quantification about 60 % of the uncompressed `.d` size, up to
  250 % if Bruker compression was used.

### fetchngs 2.0.0 outputs and rnaseq 3.28.0 sample sheet

- fetchngs (`docs/output.md`): sequencing data under `ngs/`
  (`ngs/fastq/*.fastq.gz`, `ngs/fastq/md5/*.md5` "md5 sum for FastQ files
  downloaded from the ENA", `ngs/samplesheet/samplesheet.csv`); PRIDE data
  under `proteomics/` (`proteomics/metadata/*.files.json`,
  `proteomics/files/<id>/`).
- rnaseq `assets/schema_input.json`: required `sample`, `fastq_1`,
  `strandedness`; known columns `sample, fastq_1, fastq_2, strandedness,
  seq_platform, seq_center, genome_bam, transcriptome_bam, percent_mapped`.
  ChronosForge writes a sample sheet with only these columns.

### pridepy 0.0.16 (the version in pixi.lock)

`pridepy download-files-by-list -a <PXD> -F <list> -o <dir> -p ftp
--skip-if-downloaded-already --checksum-check` ("Download a subset of files
from a PRIDE project, given a filename list"), from `pridepy ... --help`.

### More parameters and outputs (read 2026-12-24)

- Every pinned release declares `nextflowVersion = '!>=25.10.4'`
  (`nextflow.config` of fetchngs 2.0.0, quantms 1.10.0, quantmsdiann v2.3.0,
  rnaseq 3.28.0).
- quantms 1.10.0 and quantmsdiann v2.3.0 read `acquisition_method`,
  `labelling_type`, `enzyme` and `fixed_mods` **only** from the SDRF;
  `variable_mods` and the mass tolerances come from the SDRF unless given on
  the command line (`--input` help text).
- quantms 1.10.0: `root_folder` (default null) and `local_input_type`
  (default `mzML`; one of `mzML`, `raw`, `d`, `dia`; "Compressed variants
  (.gz, .tar, .tar.gz, .zip) are supported for 'mzML', 'raw', and 'd'").
  `onsite_target_modifications` default null; the release's own
  `conf/tests/test_localize.config` sets `enable_mod_localization = true` and
  `onsite_target_modifications = "Phospho(S),Phospho(T),Phospho(Y),PhosphoDecoy(A)"`.
  ChronosForge uses the first three (no decoy).
- quantmsdiann v2.3.0: `mod_localization` default `'Phospho (S),Phospho (T),Phospho (Y)'`;
  `local_input_type` default `raw`; `--input` must end in `.sdrf.tsv`.
- fetchngs 2.0.0 `subworkflows/local/channel_sra_create_csv/main.nf`: the
  sample sheet is a quoted CSV with `sample, fastq_1, fastq_2`, then
  `strandedness` for `--nf_core_pipeline rnaseq`, then the ENA metadata
  (including `run_accession`); FTP downloads are checked against ENA md5 sums
  (`sra_fetch_fastq/main.nf`).
- pridepy 0.0.16 `download/pride.py` `save_checksum_file`: with
  `--checksum-check` pridepy fetches PRIDE's checksum list
  (`/v3/files/checksum/<accession>`, TSV `File-Name, File-MD5Checksum,
  File-Size`), saves it as `<accession>-checksum.tsv` in the output folder,
  and checks each file against it; `download/util.py` `validate_download`
  lets a file with no MD5 in the list pass if it is not empty. ChronosForge
  checks the MD5s again itself after the download, fails the step on a
  mismatch, and names the files the list has no MD5 for.
- From this server, `https://ftp.pride.ebi.ac.uk` refuses connections (port
  443); `ftp://ftp.pride.ebi.ac.uk` works.

### PXD054441 table headers (first 64-128 KB of each file over FTP)

- `STY_79.9663.tsv`: 665 columns: `Index, Gene, Protein, Peptide, Best
  Localization Probability`, then per run `<run> Localization Probability`,
  `<run> Intensity`, `<run> MaxLFQ Intensity`; 216 phospho runs, named exactly
  as the PRIDE files without `.d.zip` (for example
  `220724kw_SMaherSYSyTRK_Phos1_S4-A1_1_10561`).
- `Proteome_combined_protein.tsv`: 1095 columns; per run `Spectral Count`,
  `Unique Spectral Count`, `Total Spectral Count`, `Intensity`, `MaxLFQ
  Intensity` (216 runs each). Run names have `-` replaced by `_` (PRIDE
  `221012kw_SMaherProteomeSYS1_S3-A1_1_11667` is column
  `221012kw_SMaherProteomeSYS1_S3_A1_1_11667`), as FragPipe does for
  experiment names. ptmcurve's own proteome design uses the same `_` names.
- ptmcurve reads site tables and its long table only; it has no reader for a
  FragPipe protein table (`src/ingest/fragpipe.rs` at 95bf877ef6f2), so the
  adopted protein layer is recorded but not read by ptmcurve today.
- `ptmcurve inspect <file>` takes the input file only (ptmcurve README).

## Search engines for route 2 (checked 2026-12-24)

| tool | finding | source |
|---|---|---|
| FragPipe | the FragPipe GUI is GPL-3.0; MSFragger, IonQuant and diaTracer are closed source under the Academic License (version of 2026-12-08), "free for academic research and education at non-profit universities and research institutes"; the form asks for an "institutional email address. Personal email addresses are not accepted"; "Commercial and other users who are not eligible must obtain a license from Fragmatics LLC" | fragpipe.info/fragpipe/, fragpipe.info/fragpipe/licenses.php, fragpipe.nesvilab.org setup tutorial |
| Sage 0.14.7 (bioconda, MIT) | v0.14.4: "Preliminary support for reading Bruker .d folders (ddaPASEF; no MS1/LFQ support yet)"; LFQ on ion-mobility data first appears in v0.15.0 ("Initial support"), and bioconda's newest is 0.14.7; no PTM site localisation is mentioned anywhere in the docs or changelog | github.com/lazear/sage CHANGELOG, sage-docs.vercel.app |
| MaxQuant | "Downloading and using the software is free of charge"; Linux is command-line only (`dotnet MaxQuantCmd.dll mqpar.xml`, .NET 8); site tables are `<mod>Sites.txt` with localisation probabilities. **Unverified**: the licence terms and registration (maxquant.org failed with a TLS name mismatch) and timsTOF .d support (not on the Cox docs pages read). bioconda has 2.0.3.0, whose licence is a separate agreement | cox-labs.github.io/coxdocs (Download_Installation, output_tables) |
| TPP 7.3.0 (2025-04-10) | GPL-2.0/LGPL-2.0; Linux only as a 1.8 GB source build (`TPP_7.3.0-src.tgz`); bioconda has only 5.0.0; wraps Comet; PTMProphet listed as "Post-Translational Modification Validation"; label-free quant named only as spectral counting (Abacus). **Unverified**: timsTOF `.d` input, MS1-intensity LFQ, headless use without Petunia, PTMProphet's output (tools.proteomecenter.org failed with a TLS name mismatch; SourceForge flags the project "Malware detected") | sourceforge.net/projects/sashimi |
| MetaMorpheus 1.1.18 (bioconda 1.1.18, MIT) | Linux command line `dotnet CMD.dll` with the .NET 10 runtime; inputs on Linux ".mzML, .mgf and Thermo .raw"; mzLib's timsTOF reader loads Bruker `timsdata.dll`, "Windows x86-64 only" (mzLib THIRD-PARTY-NOTICES), so no `.d` on Linux; localisation is reported as an "Ambiguity Level" column, with no per-site probability found; FlashLFQ LFQ with match-between-runs, per modified peptide (`AllQuantifiedPeptides.tsv`), with no site-level table | github.com/smith-chem-wisc/MetaMorpheus wiki and releases; smith-chem-wisc/mzLib THIRD-PARTY-NOTICES.md |
| .NET runtime | conda-forge has `dotnet-runtime` 8.0.34 and 10.0.16 (MIT), so MaxQuant (.NET 8) or MetaMorpheus (.NET 10) could run from pixi without root | `pixi search`, 2026-12-24 |
| MaxQuant 2.9.0 (owner's download, checked on this server) | zip SHA-256 `432dc88ac50a0c551ba0678750b8aad901cefc8c166d0a657f12f853bb7cd083`; README: "requires .NET 8.0.302 or higher" and "GCC 7.5.0 or higher on Linux" (system GCC 15.2.0); `MaxQuantCmd 2.9.0.0` starts with conda-forge `dotnet-runtime` 8.0.34 through `pixi exec`; ships Bruker's `libtimsdata.so`, which loads here with no missing libraries; `--create` offers `--LCMSType TD` (TIMS-DDA), `--instrumentType BT` (Bruker TIMS), `--useLFQ`, `--useMBR`, `--experimentalDesign`, plus `--dryrun` and `--partial-processing`; a TIMS-DDA mqpar.xml (made on invented inputs) defaults to Trypsin/P, fixed Carbamidomethyl (C), variable Oxidation (M) and Acetyl (Protein N-term), `lfqMode` 1, MBR on; `Phospho (STY)` is in `bin/conf/modifications.xml`. No licence file is in the zip. **Not tried**: a search on real `.d` data | `MaxQuantCmd --help`, `README.txt`, 2026-12-24 |
| ptmcurve and MaxQuant | the README's "Supported input" lists MaxQuant `Phospho (STY)Sites.txt`, `evidence.txt`: "yes" | bibymaths/ptmcurve README at fbd3979c074f |
| MaxQuant 2.9.0 command line (this server, 2026-12-24) | `MaxQuantCmd.dll --version` prints `MaxQuantCmd 2.9.0.0` but exits non-zero, so `check()` reads the printed text; `--create --newMqpar F --LCMSType TD --instrumentType BT --pathFasta --pathRawFileFolder --useLFQ --useMBR --numThreads N` writes a default `mqpar.xml` (needs at least one `.d` in the folder) with `lcmsRunType` TIMS-DDA, `decoyMode` revert, `includeContaminants` True, peptide/protein/site FDR 0.01, fixed Carbamidomethyl (C), variable Oxidation (M) and Acetyl (Protein N-term), and no output-folder setting (results go to `combined/` beside the raw files); a copy edited by `chronosforge.engines.mqpar` (two runs, experiments renamed, `numThreads` 8, `Phospho (STY)` added) passed `--dryrun`, which printed MaxQuant's 56-job table; the edit changes nothing else except writing `>` in two parse rules as `&gt;` (same XML) | `MaxQuantCmd --help`, `--create` and `--dryrun` on invented empty `.d` folders |
| dotnet-runtime in pixi | `dotnet-runtime = "8.*"` locks to 8.0.34 on linux-64 and osx-arm64 | `pixi lock`, 2026-12-24 |
| MaxQuant 2.9.0 needs two runs for LFQ (this server, 2026-12-24) | on a one-run phospho layer `MaxQuantCmd mqpar.xml` printed "ERROR: LFQ requires at least two experiments." and stopped after 22 s; ChronosForge now refuses a MaxQuant layer with fewer than two runs | `runs/mq_mini_phospho.log` (not in git) |
| PRIDE downloads (this server, 2026-12-24) | PRIDE's FTP host serves rsync (`rsync://ftp.pride.ebi.ac.uk/pride/data/archive/...`); one rsync ran at 2-2.5 MB/s and four at about 9 MB/s; aria2 1.37.0 (conda-forge, GPL-2.0) with 16 FTP connections on one file at about 45 MB/s, with 4 of 16 connections refused when other transfers were open; with 2 files x 6 connections, 20-35 MiB/s; `aria2c -c` skipped a complete file and finished a file that rsync had left partial; pridepy 0.0.16 bundles IBM's `ascp` with an IBM licence file, so Aspera is not used | measured with `du` on tmpfs/NFS and aria2's own report |
| PRIDE API listing speed (2026-12-24) | `projects/PXD054441/files/all` (444 entries, 526 KB) took 28 s once and over 10 min later the same evening | `curl` timing |
| UniProt FASTA for the pilot (2026-12-24) | `rest.uniprot.org/uniprotkb/stream?format=fasta&query=(organism_id:9606) AND (reviewed:true)`: release 2026_04 (header `x-uniprot-release`, released 04-November-2026), 20,429 entries, canonical sequences only, no decoys; SHA-256 `13852e174364bf1c705206c38eacae57210f5bca9955f05be6b4ff48f727d37b` | UniProt REST response headers |
| ptmcurve 0.6.0 reads route 1 (2026-12-24) | `ptmcurve inspect --design studies/trk_neuroblastoma/adopted_phospho_design.csv STY_79.9663.tsv`: FragPipe 18/19 site table, 25,098 sites, 220 samples (196 excluded by the design's `exclude` column, with reasons), no rows dropped, `Intensity` used (not `MaxLFQ Intensity`), 0 read as missing; its SHA-256 equals ChronosForge's record. The README's `cargo install --git ... --tag v0.6.0 --features cli` fails ("multiple packages with binaries found"); it needs the package name `ptmcurve` at the end | ptmcurve 0.6.0, built from the v0.6.0 tag |
| Pilot route 2 download (2026-12-24) | aria2, 2 files x 6 connections: 48 files, 83,276,469,959 B, 61 min; 2 files failed PRIDE's MD5 (and their zip CRC), were fetched again and matched; then 48 of 48 MD5s matched. On a rerun aria2 refused complete files without a control file (error 13), so complete files are now left out of its input | `runs/fetch_full*.log` (not in git) |
| Reading raw files on this server (2026-12-24) | `/home` is NFS; uncached reads (`dd iflag=direct bs=16M`) ran at 115-117 MB/s with 1, 4, 8 or 16 files at once, so checking 84 GB takes about 12 min however it is split; the MD5 check took 13 min | `dd` timings |
| MaxQuant 2.9.0 on 2 timsTOF phospho runs (2026-12-24) | 8 threads, 1.1-1.2 GB per task; feature detection 12.6 min, deisotoping 18.4, MS/MS preparation 32.4, preparing searches 15.1; stopped in the first search after 82 min. Disk: each run's zip unpacks to about its own size (`.d`), MaxQuant's per-run folder is about 5 times the zip, and `combined/` was 1.5 GB | `#runningTimes.txt`, `du` |
| quantms 1.10.0 | `.d` Bruker timsTOF input ("optionally converted to mzML when `--convert_dotd` is set"); PTM localisation by the onsite module (AScore, PhosphoRS, LucXor; default `lucxor`); needs a container engine (no conda profile) | bigbio/quantms 1.10.0 `docs/usage.md` |

## Hand-off targets

| fact | source |
|---|---|
| ptmcurve reads FragPipe `combined_site_<mod>.tsv` (21–24) and `<mod>.tsv` without `Protein ID` (18/19) | ptmcurve README "Supported input", commit 95bf877ef6f2 |
| ptmcurve does not list QPX as an input | same |
| long-table columns: `site_id`, `condition`, `replicate`, `time`, `value`, `value_type`, `time_unit` required; optional `imputed`, `sigma`, `tech_replicate`, `ptm_id`, `protein`, `gene`, `residue`, `position`, `ptm`, `protein_group`, `localization_prob`; "**Any other column is an error.**" | ptmcurve `docs/chronosptm_input.md` |
| design columns: `sample`, `condition`, `replicate`, `time`, `time_unit`, optional `tech_replicate`, `exclude` | ptmcurve README and `src/design.rs` |
| ptmcurve's own PXD054441 design encodes 24 h as `1440 min` | ptmcurve `benchmarks/designs/PXD054441_phospho.csv` |
| `study.data.add(...)` exists | **not found** in phoskintime 11fa3ed5af49, chronosptm e60d13a40a70, ptmweave or phoskintime-core (searched for `data.add(`). The line in `exports()` is the form the owner asked for and is **unverified** |

### PXD054441 checked on 2026-12-24 (route 1 run)

- The paper's first author is Stephanie Maher; Melinda Halasz is the
  corresponding author (the paper PDF, first page).
- Supplementary Tables S1 and S2: the owner's local copies have SHA-256
  `7d7b46d7e63891946da048c462c162b57341e0f45c69f23fd1c89b0618fc46f1` (S1) and
  `6e88aa910cb3f1195fa367e5b77c8c92f5c0945eef389eb5b7ec16a6918c9931` (S2),
  the same as `41597_2024_3965_MOESM1_ESM.xlsx` and `MOESM2_ESM.xlsx` from
  Europe PMC.
- PRIDE API v3 `files/checksum/PXD054441`: 445 entries, every one with an
  MD5. `files/all` for the same project answered 60–120 KB in 180 s, twice,
  so pridepy (30 s read timeout) could not list the project.
- The owner's archive of the authors' R scripts and R objects (`data.zip`:
  `phospho.rds`, `Intensities.rds`, `experimental_design*.rds`, preprocessing
  scripts) is not used. ChronosForge runs no R, and the R objects are the
  authors' processed data, not the FragPipe tables.

## This development server

| check | result |
|---|---|
| `unshare -Ur true` | fails: `write failed /proc/self/uid_map: Operation not permitted`; `kernel.apparmor_restrict_unprivileged_userns = 1` |
| Docker | client 29.1.3 present; permission denied on `/var/run/docker.sock` |
| Apptainer | a user-installed 1.3.3 is present under the home folder; without unprivileged user namespaces it cannot start containers here (not tried) |
| conda / mamba | conda 26.3.2 (via pixi) and micromamba present; no `mamba` outside pixi |
| Nextflow / Java | Nextflow 26.04.0, OpenJDK 25 on the PATH; the pixi environment has Nextflow 26.10.9 and OpenJDK 17.0.21 |
| fetchngs with `-profile mamba` | `nextflow run nf-core/fetchngs -r 2.0.0 -profile test,mamba -stub-run`: 20 tasks completed, 0 failed, 1 min 51 s (a stub run: wiring only, no data) |
| resources | 48 cores, 125 GB memory, 64 TB free on `/home` |
