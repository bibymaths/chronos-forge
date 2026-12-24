# release()

```python
raw.release()            # or dry_run=True
```

`release()` finalises a run only when every layer has a finished step (a
pipeline run or `adopt()`) and no step has failed. It never overwrites
anything: if `<root>/<project>/<dataset>/<analysis>/<version>` exists, it
stops. Set a new `release.version` instead.

1. It builds a staging folder with the subfolders hpc_storage requires
   (`qc summaries tables figures exports search quant reports`). Tables go
   to `tables/`, designs and long tables to `exports/`, and the step ledger
   and reports to `reports/`.
2. It writes `provenance.yaml`. The record holds, for every step: commands,
   parameters, versions and tag commits, Nextflow version, profile, input
   SHA-256 sums, times and exit status. It also holds the ChronosForge git
   commit, the operator, and `scheduler_job_id: "none: no scheduler"`.
   Container digests are "none" for conda/mamba profiles. For container
   profiles they are not recorded by ChronosForge (see the pipeline's
   `pipeline_info`).
3. It refuses to go on if the record contains `FILL_IN`.
4. It runs `hpc_storage/scripts/finalize_release.py publish`. That script
   validates the folder, writes `run_manifest.json` and `checksums.sha256`,
   records their digests in the external ledger (`release.ledger_dir`), and
   renames the folder into place atomically. No SLURM is needed.

Verify a release later with:

```bash
pixi run python hpc_storage/scripts/finalize_release.py verify \
    --destination <release folder> --ledger-dir <ledger_dir>
```
