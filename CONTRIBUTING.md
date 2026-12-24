# Contributing to ChronosForge

Thanks for helping. Please read the [Code of Conduct](CODE_OF_CONDUCT.md) first, and
[docs/DESIGN.md](docs/DESIGN.md) for what ChronosForge does and does not do.

## The rules without exceptions
- **No real data in git.** No raw MS or RNA-seq files, no pipeline outputs, no rows copied from a dataset's tables, in a
  commit, an issue, a pull request or a comment. Test files in `tests/` are **invented** and say so; they copy a format
  (columns, separators), never content. Everything in a public repository stays in its history.
- **No home paths, secrets or third-party files.** Paths in study files are relative or use an environment variable
  (`$MAXQUANT_HOME`).
- **Nothing invented.** An accession, design value, time, unit, version, parameter or checksum comes from its primary
  source (the dataset's record, the pipeline release's `nextflow_schema.json` and docs). Write what you checked, where
  and when in [docs/checked.md](docs/checked.md); what cannot be checked is marked unverified.
- **No statistics.** ChronosForge computes no fold changes, tests, identifier mappings or imputation. Phospho-enriched and
  unenriched runs stay separate, and nothing is dropped or assumed silently.
- **No Nextflow or R code of our own.** Python builds the command, shows it, runs it and reads the outputs.
- **Licensed tools are never downloaded** (FragPipe, MSFragger, MaxQuant, DIA-NN), and their licences are never accepted
  for the user; their paths come from the study file.

## What is welcome
- Documentation, tests and bug fixes: open a pull request.
- A new engine or pipeline release: open an issue first. It needs the release's parameters checked against its own
  `nextflow_schema.json` (or the tool's documentation) and recorded in `docs/checked.md`.
- Changes to the study-file schema, the `Raw` methods' return values, the `exports()` columns or the files handed to
  ptmcurve are reviewed by the owner: other tools depend on them.

## Workflow
1. Fork, then branch from `main`: `git switch -c short-description`.
2. Set up: `pixi install --locked`.
3. Make focused commits in [Conventional Commits](https://www.conventionalcommits.org/) style. Add a test for any
   behaviour change; write the test first.
4. Run `pixi run lint`, `pixi run typecheck`, `pixi run test`, `pixi run docs`, `pixi lock --check` and
   `git diff --check`.
5. Open a pull request with the template. The checks must pass.

The test suite runs offline and never downloads or runs a pipeline. Tests that need the network or a real pipeline are
marked `live` and run only with `pixi run pytest -m live`. A pipeline's own test profile or `-stub-run` checks wiring,
not the science.

One person maintains this project, so a review can take a while.

## Security
Not here: see [SECURITY.md](SECURITY.md).
