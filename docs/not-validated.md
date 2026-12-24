# What is not validated

Read this before using any output of ChronosForge.

## Nothing has run on real data through ChronosForge

- No raw file has been downloaded for the pilot, and no pipeline has run on
  real data through ChronosForge.
- The tests use invented files, marked as invented. They check behaviour
  (commands, files, rules, refusals, the record), not the science.
- One pipeline test profile was run, once, as a stub run: nf-core/fetchngs
  2.0.0 `-profile test,mamba -stub-run`. That checks wiring only.

## Pipelines

- ChronosForge builds commands from each release's `nextflow_schema.json` and
  documentation (`docs/checked.md`). Its commands for quantms 1.10.0 and
  quantmsdiann v2.3.0 have not been run, because there is no container engine
  on the development server.
- quantms with zipped Bruker folders (`--local_input_type d` on `.d.zip`) was
  not tried.
- quantmsdiann v2.3.0's QPX export takes no FASTA. Site positions in its QPX
  files are not checked against the search FASTA.
- The FragPipe route was not run (FragPipe is not installed here). Two
  points are unverified:
  - that the last value of a key in the workflow file wins;
  - that each `.d.zip` unpacks to `<run>.d/`.
- The MaxQuant route was not run on any data. MaxQuant 2.9.0 was started on
  this server (`--version`, `--create` and `--dryrun` on an invented empty
  `.d` folder; the `mqpar.xml` edited by ChronosForge passed `--dryrun`).
  Unverified:
  - that MaxQuant 2.9.0 reads these timsTOF Pro runs on Linux and the memory,
    disk and time it needs;
  - that ptmcurve reads a MaxQuant 2.9.0 `Phospho (STY)Sites.txt`;
  - the defaults MaxQuant chose for TIMS-DDA (ChronosForge keeps them).
- Container digests are not collected for container profiles.

## Hand-off

- ptmcurve is not installed on the development server, so `ptmcurve inspect`
  has not been run on any ChronosForge output.
- ptmcurve does not read QPX (planned), FragPipe 25's `combined_site.tsv`, or
  FragPipe protein tables.
- The mRNA long table's rules (TPM 0 missing, duplicated names left out,
  Ensembl id in a side file) follow the owner's brief. They were tested on an
  invented TPM table only.
- `study.data.add(...)` in `exports()` names a function that does not exist
  yet.

## The pilot's design

See [PILOT.md](PILOT.md) for the values that are not confirmed: the order of
the technical replicates, the meaning of time 0, and the technical SDRF
columns copied from the community SDRF.

## The legacy code

The old pipeline (`run_pipeline.sh`, `ms_pipeline/`, `etl/`, `apps/`,
`data/`) was removed. Its last state is tagged `v0.1.0-legacy`, and
[checked.md](checked.md) lists its known defects. Nothing here depends on it.
