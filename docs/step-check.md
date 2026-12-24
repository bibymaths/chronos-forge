# check() and status()

```python
raw = Raw("studies/<id>.toml").check()
```
```bash
pixi run check studies/<id>.toml     # exit 0 if nothing is missing, 1 otherwise
pixi run status studies/<id>.toml
```

`check()` installs, downloads and starts nothing, apart from short version
queries. It prints one line per finding (`ok`, `WARN` or `MISSING`) and reports
everything at once:

- **Status**: `pending` studies run as dry runs only; `rejected` studies never
  run.
- **Tools**: Nextflow 25.10.4 or later and Java 17 or later, when a Nextflow
  pipeline is used; `mamba`/`conda` for those profiles.
- **Containers**: whether `unshare -Ur true` works (rootless Apptainer needs
  it), whether Docker or Podman answer, whether Apptainer or Singularity can
  start containers. It always reports that quantms 1.10.0 and quantmsdiann
  v2.3.0 have no conda or mamba support and need a container engine.
- **FragPipe**: the executable and workflow files from the study file. An
  unset variable such as `$FRAGPIPE_HOME` is named.
- **Disk**: free space where outputs and work go.
- **Inputs**: reference files, raw files (or that `fetch()` will download
  them), adopted tables and their designs.
- **Designs**: every run's condition, replicate and time; the runs excluded,
  with their reasons; time conversions (for example `24 h -> 1440 min`).
- **Screening gates** 1-7 of the curation guide: gate 4 (fewer than two
  biological replicates) and gate 7 (layers with different time points) are
  warnings.

`raw.ok` is true when nothing is missing.

`status()` prints each step's last attempt: state (`finished`, `failed`,
`running`), engine, start and end times and exit status, from
`<outdir>/.chronosforge/ledger.json`.
