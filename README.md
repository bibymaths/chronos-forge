<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/brand/wordmark-dark.svg">
    <img alt="ChronosForge: raw MS and RNA-seq runs in, recorded files out" src="docs/assets/brand/wordmark-light.svg" width="620">
  </picture>
</p>

[![ci](https://github.com/bibymaths/chronos-forge/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/bibymaths/chronos-forge/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25613451.svg)](https://doi.org/10.5281/zenodo.25613451)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-1f2a44)](LICENSE)

ChronosForge is the raw-data front end of the PhosKinTime ecosystem. It reads
one study file, runs public pipelines on the study's raw mass-spectrometry and
RNA-seq files, records exactly what ran, and hands over files that
[ptmcurve](https://github.com/bibymaths/ptmcurve) can read.

It computes **no** statistics, fold changes, identifier mappings or
imputation. Those belong to the pipelines it runs and to the tools that read
its output.

```python
from chronosforge import Raw

raw = Raw("studies/trk_neuroblastoma.toml")
raw.check(); raw.fetch(); raw.phospho(); raw.protein(); raw.mrna(); raw.exports(); raw.release()
```

The same seven steps are pixi tasks: `pixi run check studies/<id>.toml`, and
so on. [`examples/my_raw.py`](examples/my_raw.py) is the script.

## Install

ChronosForge uses [pixi](https://pixi.sh). The environment (`pixi.toml`,
locked in `pixi.lock`) has Python 3.12, Nextflow (25.10.4 or later), Java 17,
mamba, aria2 (PRIDE downloads) and the .NET 8 runtime (MaxQuant). No container
engine and no root are needed for the default routes.

```bash
pixi install --locked
pixi run check studies/trk_neuroblastoma.toml
```

FragPipe, MSFragger, MaxQuant and DIA-NN are licensed tools. ChronosForge
never downloads them and never accepts their licences for you. If you use
FragPipe or MaxQuant, install it yourself and give its path in the study file.

## The steps

| step | what it does | page |
|---|---|---|
| `check()` | lists everything missing at once: tools, container engines, FragPipe, disk, inputs, designs, screening gates | [docs/step-check.md](docs/step-check.md) |
| `fetch()` | downloads the raw files the designs name: PRIDE with aria2 (many FTP connections), SRA/ENA with nf-core/fetchngs 2.0.0; verifies or reports checksums | [docs/step-fetch.md](docs/step-fetch.md) |
| `phospho()` | searches the phospho-enriched runs: FragPipe headless, MaxQuant, bigbio/quantms 1.10.0 (DDA) or bigbio/quantmsdiann v2.3.0 (DIA) | [docs/step-phospho.md](docs/step-phospho.md) |
| `protein()` | the same for the unenriched runs; a protein layer never comes from enriched runs | [docs/step-protein.md](docs/step-protein.md) |
| `mrna()` | nf-core/rnaseq 3.28.0, then a gene-level long table for ptmcurve | [docs/step-mrna.md](docs/step-mrna.md) |
| `adopt(layer, file)` | uses a table somebody else produced, with its source, SHA-256 and tool version | [docs/step-adopt.md](docs/step-adopt.md) |
| `exports()` | returns a table: layer, file, whether ptmcurve reads it today, the `study.data.add(...)` line | [docs/step-exports.md](docs/step-exports.md) |
| `release()` | finalises a finished, validated run through `hpc_storage` (manifest, SHA-256, external ledger, atomic rename) | [docs/step-release.md](docs/step-release.md) |
| `status()` | prints each step's last state | [docs/step-check.md](docs/step-check.md) |

Every method returns the `Raw` object, except `exports()`, which returns a
table. Every command is printed before it runs, and the pipeline's own
progress output stays on the terminal.

- `dry_run=True` (or `--dry-run`) prints every command and every file a step
  would write, and writes nothing.
- A finished step is skipped when its inputs (SHA-256), parameters and
  versions are unchanged. `again=True` runs it anyway.
- A failed or interrupted step resumes with Nextflow's `-resume`, or
  FragPipe's `--resume`, the next time you run it.
- Machines differ by Nextflow profile only: `mamba` on a laptop or a server
  without containers, `apptainer` or `docker` where those work. No scheduler
  is assumed.

## The study file

A study is `studies/<id>.toml` plus its design files. The study file holds
organism and taxon, accessions, reference files, run settings, pipeline
releases, the FragPipe installation, extra parameters, and one table per
layer: acquisition, label, enrichment, design file, time unit and engine. MS
designs are SDRF files; the mRNA design is a sample sheet. Each gives
condition, replicate and time for every run.

- Reference: [docs/study-file.md](docs/study-file.md).
- Template: [`studies/_template.toml`](studies/_template.toml).
- Complete example: the pilot,
  [`studies/trk_neuroblastoma.toml`](studies/trk_neuroblastoma.toml).

Nothing is assumed silently. A missing time unit, enrichment, organism or
replicate is an error that names the file and the field. Nothing is dropped
silently either: every run, gene or row left out is counted with its reason.

## On this server

The development server has no Docker, Singularity or Apptainer that can start
containers (`unshare -Ur true` fails) and no root. So:

- fetchngs and rnaseq run with `-profile mamba`. Nextflow uses the mamba
  inside the pixi environment and one shared `NXF_CONDA_CACHEDIR`.
- quantms 1.10.0 and quantmsdiann v2.3.0 have no conda support. Here they are
  dry runs only, and `check()` says so.
- The MS routes for raw DDA files are FragPipe headless and MaxQuant (on the
  .NET 8 runtime from pixi), or `adopt()` for existing tables.

## The pilot

PXD054441 (Maher et al. 2024): TrkA in SH-SY5Y cells after NGF, 24 phospho
and 24 proteome runs. It is prepared and **not run**. See
[docs/PILOT.md](docs/PILOT.md) for the commands, the download size (113 MB to
adopt the authors' tables, 83.3 GB of raw files for MaxQuant), and every
design value that is not confirmed.

## What is not validated

Read [docs/not-validated.md](docs/not-validated.md) before using any output.
In short: no pipeline has been run on real data through ChronosForge, the
tests use invented files, and a green test run says nothing about the
science.

## More

- [docs/DESIGN.md](docs/DESIGN.md): scope and design on one page.
- [docs/checked.md](docs/checked.md): every fact checked against a primary
  source, and when.
- [ChronosForge_Curation_Reference.md](ChronosForge_Curation_Reference.md):
  finding and screening datasets.
- [hpc_storage/README.md](hpc_storage/README.md): the release and provenance
  framework.
- The old pipeline (`run_pipeline.sh`, `ms_pipeline/`, `etl/`, `apps/`) was
  removed; its last state is tagged `v0.1.0-legacy`.

## Development

```bash
pixi run lint        # ruff
pixi run typecheck   # mypy (strict) on src/chronosforge
pixi run test        # offline tests; never downloads or runs a pipeline
pixi run docs        # zensical build --strict
pixi lock --check
```

Live tests are marked `live` and skipped by default. Licence: see
[LICENSE](LICENSE).

## Citing and contributing

Cite ChronosForge as [doi:10.5281/zenodo.25613451](https://doi.org/10.5281/zenodo.25613451) (all versions; each
release has its own DOI on Zenodo) or with [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository"), together with the
pipelines, tools and datasets it ran, whose versions and accessions it records. See
[CONTRIBUTING.md](CONTRIBUTING.md), [SUPPORT.md](SUPPORT.md) and [SECURITY.md](SECURITY.md).
