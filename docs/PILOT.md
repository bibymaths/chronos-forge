# Pilot: TrkA signalling in SH-SY5Y cells (PXD054441 subset)

**Status: prepared, not run.** Nothing has been downloaded and no pipeline has
been started for this pilot. The study file is `studies/trk_neuroblastoma.toml`
and its status is `pending`, so steps run as dry runs until a person approves
it.

## What it is

PRIDE PXD054441 (Maher et al. 2024, *Sci Data*, doi:10.1038/s41597-024-03965-y)
is a time course of 9 neuroblastoma lines, each overexpressing one Trk
receptor, treated with its ligand for 0, 10 min, 45 min and 24 h, with 3
biological and 2 technical replicates, measured by DDA-PASEF on a timsTOF Pro.
Phosphopeptides were enriched with TiO2 from 90 % of each digest; the other
10 % is the total proteome.

The pilot takes **one receptor in one cell line**: SH-SY5Y/NTRK1 (TrkA)
treated with NGF.

| layer | runs | design | raw size |
|---|---|---|---|
| phospho | 24: `220724kw_SMaherSYSyTRK_Phos1..12_S4-*` | `studies/trk_neuroblastoma/phospho.sdrf.tsv` | 30,388,099,704 B (30.4 GB) |
| protein | 24: `221012kw_SMaherProteomeSYS1..12_S3-*` | `studies/trk_neuroblastoma/protein.sdrf.tsv` | 52,888,370,255 B (52.9 GB) |

Sizes are from the PRIDE file list (API v3, 2026-12-24). The largest single
file is 3.59 GB. PRIDE's checksum list (`files/checksum/PXD054441`) has an
MD5 for every file of this project, including all 48 pilot runs and both
tables. `fetch()` checks each download against it, fails on a mismatch, and
records the SHA-256 too.

## Two routes, in this order

1. **Adopt the authors' FragPipe tables** (`raw.adopt()`). The tables are
   `STY_79.9663.tsv` (84,157,089 B, phospho sites) and
   `Proteome_combined_protein.tsv` (29,048,950 B, proteins), 113.2 MB in all.
   ptmcurve reads `STY_79.9663.tsv` today. It was tested on exactly this file,
   so the phospho layer is marked ready. ptmcurve does not read FragPipe
   protein tables, so the protein layer is recorded but not handed to
   ptmcurve.
2. **Run MaxQuant on the 48 raw files.** Not run yet. FragPipe was the
   first choice, but MSFragger and IonQuant come under an academic licence
   that requires an email address from a current academic institution, and
   the owner has none. quantms cannot run here (no conda support; see
   `check()`). The other engines compared are in `checked.md` ("Search
   engines for route 2"). MaxQuant 2.9.0 reads Bruker `.d` folders on Linux
   (it ships `libtimsdata.so`) and runs on the .NET 8 runtime from pixi; you
   install MaxQuant yourself and accept its licence.

## Commands

Run them from the repository root. Each prints its commands before running
them. Add `--dry-run` (or `dry_run=True`) to see everything without writing
anything.

```bash
# 0. Review this page and the study file, then set status = "approved" in
#    studies/trk_neuroblastoma.toml (a person's sign-off; see the curation guide).
pixi install --locked
pixi run check studies/trk_neuroblastoma.toml

# Route 1: the authors' tables (113 MB)
pixi run fetch studies/trk_neuroblastoma.toml "--only adopt"
pixi run adopt studies/trk_neuroblastoma.toml phospho
pixi run adopt studies/trk_neuroblastoma.toml protein
pixi run exports studies/trk_neuroblastoma.toml
pixi run release studies/trk_neuroblastoma.toml       # optional: finalise route 1

# Route 2: MaxQuant on the subset (83.3 GB of raw files)
export MAXQUANT_HOME=/path/to/MaxQuant_v.2.9.0       # unpacked and licensed by you
#   and put the protein FASTA at runs/refs/uniprot_human_swissprot.fasta
#   (or change references.protein_fasta), recording its UniProt release
pixi run check studies/trk_neuroblastoma.toml
pixi run fetch studies/trk_neuroblastoma.toml "--only phospho --only protein"
pixi run phospho studies/trk_neuroblastoma.toml
pixi run protein studies/trk_neuroblastoma.toml
pixi run exports studies/trk_neuroblastoma.toml
```

The same steps work from Python:

```python
from chronosforge import Raw
raw = Raw("studies/trk_neuroblastoma.toml")
raw.check()
raw.fetch("adopt").adopt("phospho").adopt("protein")
print(raw.exports())
raw.fetch("phospho", "protein").phospho().protein()
print(raw.exports())
```

Route 1 does not need `release()` to finish before route 2 starts.
`release.version` must be raised for a second release, because a released
version is never overwritten.

## Resources

| | route 1 (adopt) | route 2 (MaxQuant) |
|---|---|---|
| download | 113.2 MB | 83.3 GB |
| disk | about 120 MB | 83.3 GB of zips; in the two-run test, zips + unpacked `.d` + MaxQuant's files came to about 6.3 times the zips before the first search (18 GB for 2.85 GB of zips), so expect **at least ~520 GB** for all 48; the final size is **unknown** |
| memory | small (ChronosForge reads table headers and SHA-256 sums) | about 1.1-1.2 GB per MaxQuant task in the test (8 tasks at once); the final steps were not reached |
| time | minutes | download 61 min (aria2, 2026-12-24); MaxQuant on the 2 test runs: 82 min to the start of the first search, then stopped; the full time is **unknown** |

The two-run test study is `studies/trk_neuroblastoma_mini.toml` (the first
two time-0 phospho and proteome runs; MaxQuant's LFQ needs at least two).

This server has 48 cores, 125 GB of memory and 64 TB free on `/home`
(2026-12-24).

## How the designs were made

PRIDE's community SDRF (`PXD054441_community_annotated.sdrf.tsv`) cannot be
used as a design. It marks every run, proteome included, as phospho-enriched.
Its biological replicate is 1 everywhere, and it has no time, cell line,
receptor or ligand. The designs were therefore built from the authors'
Supplementary Tables S1 (proteome) and S2 (phospho) by
`studies/trk_neuroblastoma/make_designs.py`. Its inputs are listed in its
docstring.

- `phospho.sdrf.tsv` and `protein.sdrf.tsv`: the 24 + 24 pilot runs. The
  technical columns (instrument, label, enzyme, modifications, dissociation,
  reduction, alkylation, file URI) are copied from the community SDRF.
  Condition, replicates, time and enrichment come from S1/S2 and the paper.
- `adopted_phospho_design.csv` (220 runs, the run columns of
  `STY_79.9663.tsv`) and `adopted_protein_design.csv` (216 runs, the columns
  of `Proteome_combined_protein.tsv`) are ptmcurve `--design` files. Every run
  is listed. The 24 pilot runs are kept. Each other run carries an `exclude`
  reason, which ptmcurve keeps in its provenance:

  | layer | kept | excluded: other cell lines | excluded: other reason |
  |---|---|---|---|
  | phospho | 24 | 192 | 4 runs in the table that S2 does not list (design unknown) |
  | protein | 24 | 191 | 1 run removed by the authors (`221012kw_SMaherProteomeNLF2_S1-A3_1_11597`) |

- The 48 kept rows were compared with ptmcurve's own design for this dataset
  (`benchmarks/designs/PXD054441_*.csv`, made separately). Condition,
  replicate, technical replicate, time and unit agree on all 48 rows.
- Column names: the phospho table names runs exactly like the PRIDE files.
  The proteome table replaces `-` with `_` (FragPipe's rule for experiment
  names), so the protein design uses the `_` names. Both were checked against
  the tables' header lines.

### Values that are confirmed, and values that are not

| value | status |
|---|---|
| file → cell line, receptor, ligand, time | confirmed: Tables S1/S2 |
| biological replicate 1/2/3 | confirmed: the S1/S2 columns "Biological replicate 1/2/3" |
| the two files per replicate are technical replicates | confirmed: paper ("2 technical replicates") |
| **which file is technical replicate 1 and which is 2** | **not confirmed**: taken from the row order in S1/S2 |
| **time 0 is the untreated control at the start of ligand treatment** | **not confirmed** (S1 says `0.0`, S2 says `0`, with no unit or wording) |
| times 10 min, 45 min, 24 h (stored as 10, 45, 1440 min) | confirmed: S1/S2 and paper |
| condition name `SH-SY5Y/NTRK1+NGF` | a label chosen here (cell line + ligand), the same as ptmcurve's |
| phospho runs enriched, proteome runs not | confirmed: paper, Methods |
| DDA, label free, timsTOF Pro | confirmed: PRIDE record and paper |
| enzyme, fixed/variable modifications, dissociation, `sds page` fractionation, DTT/IAA | **not confirmed**: copied from the community SDRF, not compared with the paper |
| ligand concentration (100 ng/ml) | confirmed by the paper; not written into the SDRF |
| the authors' FragPipe version | 18 or 19.1 (paper); not recorded in the files |
| the authors' FASTA release | **not stated** |
| the layout inside each `.d.zip` (that it unpacks to `<run>.d/`) | **not checked**: no raw file was downloaded |

## How to compare route 2 with the authors

The authors' site table (route 1) and a new MaxQuant search (route 2) cover
the same 24 phospho runs. ChronosForge computes no statistics and does not
make this comparison itself. To compare:

1. Keep the search the same where the paper says how: Swiss-Prot human,
   localisation probability > 0.75 for quantified sites. Everything else
   differs and must be noted: a different search engine (MaxQuant's
   Andromeda, not MSFragger), different quantification (MaxQuant LFQ, not
   IonQuant), the FASTA release, and MaxQuant 2.9.0's TIMS-DDA defaults.
2. Compare site identity: the set of (protein, residue, position) in the
   authors' table against the new one, for the 24 runs.
3. Compare per-run intensities for the shared sites (for example, rank
   correlation of log2 intensities, run by run), and count the sites found
   by only one route.
4. ptmcurve reads MaxQuant's `Phospho (STY)Sites.txt` (its README lists it);
   ptmcurve's tests use files from MaxQuant 1.3.0.5 and an unrecorded
   version, not 2.9.0, so whether it reads a 2.9.0 site table is
   **unverified** until one exists.

## What has been run for this pilot

- `pixi run check` and dry runs of `fetch`, `adopt`, `phospho`, `protein` and
  `release`: commands and files shown, nothing written.
- **Route 1 was run on 2026-12-24** after the owner set the status to
  `approved`:
  - `pixi run fetch studies/trk_neuroblastoma.toml "--only adopt"` downloaded
    both tables over FTP. The first attempt used pridepy, which got the
    phospho table but then failed: PRIDE's `files/all` listing answered too
    slowly (60–120 KB in 180 s) and pridepy timed out. The adopt fetch now
    uses `curl` on the URL in the study file, and the second attempt
    completed.
  - Both MD5s match PRIDE's checksum list: `STY_79.9663.tsv`
    `4c8e8a23dc1fb9febac48f781bf65407` (84,157,089 B, SHA-256
    `8f5d8beb7fe6047fbfae5d4449fba3d57db9716e02eef376f45ea553f2d73b68`);
    `Proteome_combined_protein.tsv` `30d99fa4c3659a6a663582ee4c3eaa2b`
    (29,048,950 B, SHA-256 `5f843dbe308c…`, full value in the ledger).
  - `adopt phospho`: 220 design samples, all of them columns of the table;
    24 kept, 196 excluded with a reason (192 not in the pilot subset, 4 not
    in Tables S1/S2). The table is marked ready for ptmcurve.
  - `adopt protein`: 216 design samples, all in the table; 24 kept, 192
    excluded (191 not in the pilot subset, 1 removed by the authors).
    ptmcurve does not read protein tables, so it is not marked ready.
  - `exports`: two rows, phospho "yes" and protein "no".
  - The values in the tables were not looked at or compared with anything.
    `ptmcurve inspect` was run later (below).
- The design files were rebuilt from the owner's local copies of Tables S1
  and S2 (`make_designs.py`, in a scratch folder). Those copies are
  byte-identical to the Europe PMC files (SHA-256 `7d7b46d7…` for S1 and
  `6e88aa91…` for S2), and all four design files came out identical to the
  committed ones.
- Once, time-limited to 20 minutes: nf-core/fetchngs 2.0.0's own test profile
  as a stub run, `nextflow run nf-core/fetchngs -r 2.0.0 -profile test,mamba
  -stub-run` (2026-12-24). 20 tasks completed and none failed, in 1 min 51 s,
  with at most 1.4 GB of memory. Nextflow built the conda environments with
  the mamba from pixi, in the shared `NXF_CONDA_CACHEDIR` (321 MB). This
  checks that fetchngs starts and wires its steps with `-profile mamba` on
  this server. It downloads no sequencing data and checks nothing about the
  data. It is not part of the pilot.
- MaxQuant 2.9.0 was first only started: `MaxQuantCmd --version`,
  `--create` and `--dryrun` on an invented empty `.d` folder (2026-12-24).
- `ptmcurve inspect` (ptmcurve 0.6.0) on route 1's `STY_79.9663.tsv` with
  `adopted_phospho_design.csv`: read as a FragPipe 18/19 site table, 25,098
  sites, 220 samples, 196 of them excluded by the design with their reasons,
  no rows dropped (2026-12-24).
- **Route 2 download, 2026-12-24**: `pixi run fetch
  studies/trk_neuroblastoma.toml "--only phospho --only protein"`, aria2,
  48 files, 83,276,469,959 B in 61 min. PRIDE's MD5 list caught 2 corrupt
  files (both zips' `analysis.tdf_bin` failed its CRC). They were deleted and
  fetched again, and then all 48 matched PRIDE's MD5.
- **Route 2 test, 2026-12-24**: `pixi run phospho
  studies/trk_neuroblastoma_mini.toml` (2 phospho runs, 8 threads). It ran
  for 82 min and was stopped by the owner's decision during the first
  Andromeda search: the run works, and the full search is left for later.
  MaxQuant job times: feature detection 12.6 min, deisotoping 18.4, MS/MS
  preparation 32.4, preparing searches 15.1, the rest about 3. No MaxQuant
  output table exists yet, so route 2 has not been compared with route 1,
  and ptmcurve has not read a MaxQuant 2.9.0 site table.
