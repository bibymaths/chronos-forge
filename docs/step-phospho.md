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
