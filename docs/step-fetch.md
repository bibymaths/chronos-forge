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
  (`comment[data file]`), from the FTP URL in the same row
  (`comment[file uri]`; a row without an `ftp://` URL is an error that names
  it), with aria2:
  `aria2c -i <outdir>/fetch/pride_aria2.txt -j 2 -x 6 -s 6 -k 1M -c
  --file-allocation=none --max-tries=10 --retry-wait=30 ...`.
  The input file lists each URL with its layer's `raw_dir` and file name.
  `-c` continues a partial file and skips a complete one. nf-core/fetchngs
  takes whole PRIDE projects only, so it is not used for a subset. The study
  must name exactly one PRIDE accession.

  Why aria2: PRIDE limits each FTP or rsync connection to a few MB/s, and its
  FTP server refused connections beyond about 12 from one address. Measured
  here on 2026-12-24: one rsync 2-2.5 MB/s, four rsyncs about 9 MB/s, aria2
  with 12 connections 20-35 MB/s (it varies with PRIDE's load). Aspera and
  Globus can be faster, but Aspera's `ascp` is under IBM's licence and
  Globus needs your own login, so ChronosForge uses neither.
- **SRA/ENA/GEO (mRNA)**: the `run_accession` values of the sample sheet,
  with nf-core/fetchngs 2.0.0 (`--nf_core_pipeline rnaseq`). `mrna()` reads
  fetchngs' own sample sheet to find the FASTQ files.
- **Adopted tables**: `adopt.<layer>.url`, with `curl -fL` on that exact URL.
  A PRIDE file is then checked against PRIDE's MD5 list, as below.

No step reads PRIDE's file listing (API v3 `projects/<acc>/files/all`): it
took from 28 s to over 10 minutes on 2026-12-24.

**Checksums.** fetchngs checks FTP downloads against the ENA's md5 sums.
PRIDE keeps the MD5s in a separate list (API v3
`files/checksum/<accession>`), which curl saves as
`<outdir>/fetch/<accession>-checksum.tsv`. ChronosForge checks every
downloaded file's MD5 against it: a mismatch fails the step, and files with
no MD5 in the list are named. It also records its own SHA-256 of every file.
On 2026-12-24 this check caught a file that two downloaders had written at
once.
The `checksum` field of PRIDE's `files/all` listing can be empty even when
the list has every MD5, as for PXD054441.

Downloads land in each layer's `raw_dir`. They are never in git.
