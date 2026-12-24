# fetch()

```python
raw.fetch()                       # everything the study names
raw.fetch("adopt")                # only the adopted tables
raw.fetch("phospho", "protein")   # only these layers' raw files
```
```bash
pixi run fetch studies/<id>.toml "--only adopt --dry-run"
```

- **PRIDE (MS layers)**: the files named in each layer's SDRF
  (`comment[data file]`), with pridepy 0.0.16:
  `pridepy download-files-by-list -a <PXD> -F <list> -o <raw_dir> -p ftp
  --skip-if-downloaded-already --checksum-check`. nf-core/fetchngs takes whole
  PRIDE projects only, so it is not used for a subset. The study must name
  exactly one PRIDE accession.
- **SRA/ENA/GEO (mRNA)**: the `run_accession` values of the sample sheet,
  with nf-core/fetchngs 2.0.0 (`--nf_core_pipeline rnaseq`). `mrna()` reads
  fetchngs' own sample sheet to find the FASTQ files.
- **Adopted tables**: `adopt.<layer>.url`, with pridepy for PRIDE files, or
  `curl` for others.

**Checksums.** fetchngs checks FTP downloads against the ENA's md5 sums.
pridepy checks a PRIDE file only when PRIDE gives an MD5. With no MD5 it
accepts any file that is not empty, so ChronosForge reads PRIDE's file list
itself. It records how many files have an archive checksum, lists those
without one, and records its own SHA-256 of every file. PXD054441, for
example, has no checksum for any file.

Downloads land in each layer's `raw_dir`. They are never in git.
