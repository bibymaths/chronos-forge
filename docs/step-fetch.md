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
- **Adopted tables**: `adopt.<layer>.url`, with `curl -fL` on that exact URL.
  No PRIDE file listing is needed, and that listing can be slow enough for
  pridepy to time out (it did on 2026-12-24). A PRIDE file is then checked
  against PRIDE's MD5 list, as below.

**Checksums.** fetchngs checks FTP downloads against the ENA's md5 sums.
PRIDE keeps the MD5s in a separate list (API v3
`files/checksum/<accession>`). pridepy's `--checksum-check` saves it as
`<accession>-checksum.tsv` and checks against it, but lets a file with no MD5
pass if it is not empty. So ChronosForge checks every downloaded file's MD5
against the list again itself: a mismatch fails the step, and files with no
MD5 in the list are named. It also records its own SHA-256 of every file.
The `checksum` field of PRIDE's `files/all` listing can be empty even when
the list has every MD5, as for PXD054441.

Downloads land in each layer's `raw_dir`. They are never in git.
