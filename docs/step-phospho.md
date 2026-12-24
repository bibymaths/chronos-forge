# phospho()

```python
raw.phospho()                 # or dry_run=True, again=True
```
```bash
pixi run phospho studies/<id>.toml "--dry-run"
```

The phospho layer holds the **phospho-enriched** runs only: every SDRF row
must say `enrichment of phosphorylated protein`. The engine is set by
`layers.phospho.engine`.

## FragPipe headless (default for raw DDA files here)

ChronosForge writes into `<outdir>/phospho/fragpipe/`:

- `phospho.fp-manifest`: one line per run, tab-separated with no header:
  path, experiment, empty bioreplicate, `DDA`. The experiment is the run name
  with characters other than letters, digits and `_` replaced by `_`, as
  FragPipe does. One experiment per run gives one column per run.
- `phospho.workflow`: your workflow file (for example `LFQ-phospho`)
  unchanged, followed by `database.db-path=<protein_fasta>` and any
  `[params.fragpipe]` lines. A phospho workflow without the 79.966 Da
  modification is refused.

Zipped Bruker folders (`*.d.zip`) are unpacked next to the zips first, with
`python -m zipfile -e`, which is shown like every command. Then:

```
<FRAGPIPE_HOME>/bin/fragpipe --headless --workflow phospho.workflow \
    --manifest phospho.fp-manifest --workdir results [--threads N] [--ram GB] [--resume]
```

FragPipe 25 writes one `combined_site.tsv`, which ptmcurve does not read yet;
FragPipe 21–24 wrote `combined_site_<mod>.tsv`, which it reads.

## MaxQuant (DDA, Bruker `.d` or Thermo `.raw`)

`[maxquant] dir` is your unpacked MaxQuant folder (the one holding
`bin/MaxQuantCmd.dll`); it runs on the .NET 8 runtime that pixi installs.
Zipped Bruker folders are unpacked as for FragPipe. ChronosForge then, in
`<outdir>/phospho/maxquant/`:

1. asks MaxQuant for its own default `mqpar.xml`
   (`MaxQuantCmd.dll --create --LCMSType TD --instrumentType BT` for `.d`,
   `ST`/`TO` for `.raw`; `--useLFQ --useMBR`);
2. writes `mqpar_spec.json` and applies it with
   `python -m chronosforge.engines.mqpar`: one experiment per run, named by
   the run's sample (it becomes the `Intensity <sample>` column), the
   threads, `Phospho (STY)` as a variable modification, and any
   `[params.maxquant]` overrides (each must name exactly one single-value
   element of `mqpar.xml`);
3. runs `MaxQuantCmd.dll mqpar.xml --dryrun` (MaxQuant's job table), then
   `MaxQuantCmd.dll mqpar.xml`.

```
dotnet <MAXQUANT_HOME>/bin/MaxQuantCmd.dll --create --newMqpar mqpar_base.xml \
    --LCMSType TD --instrumentType BT --pathFasta <protein_fasta> \
    --pathRawFileFolder <raw_dir> --useLFQ --useMBR [--numThreads N]
python -m chronosforge.engines.mqpar mqpar_base.xml mqpar_spec.json mqpar.xml
dotnet <MAXQUANT_HOME>/bin/MaxQuantCmd.dll mqpar.xml --dryrun
dotnet <MAXQUANT_HOME>/bin/MaxQuantCmd.dll mqpar.xml
```

MaxQuant writes `combined/` next to the raw files (`mqpar.xml` has no
output-folder setting); the step fails if `combined/txt/Phospho (STY)Sites.txt`
is missing. ptmcurve reads that table (tested by ptmcurve on MaxQuant 1.3.0.5
and an unrecorded version, not 2.9.0). A sample name containing `___` is
refused: ptmcurve reads `Intensity <name>___<n>` as a multiplicity column. A
layer needs at least two runs: MaxQuant 2.9.0 stops with "LFQ requires at
least two experiments" on one, so ChronosForge refuses it before starting. A
failed run starts again from MaxQuant's first job.

## quantms 1.10.0 (DDA) and quantmsdiann v2.3.0 (DIA)

These need a container engine; without one, the plan is shown and marked
blocked. For the phospho layer ChronosForge sets
`--variable_mods "Oxidation (M),Phospho (S),Phospho (T),Phospho (Y)"`,
`--enable_mod_localization` and, for quantms,
`--onsite_target_modifications "Phospho(S),Phospho(T),Phospho(Y)"`; for
quantmsdiann, `--mod_localization "Phospho (S),Phospho (T),Phospho (Y)"`,
`--enable_qpx_export` and `--project_accession <PXD>`. An override in
`[params.<pipeline>]` that removes the phospho modification or the
localisation is refused. Also passed: `--input <sdrf>`,
`--database <fasta>`, `--root_folder <raw_dir>` and `--local_input_type`
(from the file names).

**QPX and the FASTA.** quantmsdiann v2.3.0's QPX export takes no FASTA, so
the search FASTA cannot reach it. ChronosForge says so and hands the QPX
files over as they are. ptmcurve does not read QPX yet (planned).
