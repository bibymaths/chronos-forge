# Handoff (2026-12-24)

Where the pilot's route 2 (MaxQuant) and the related repo work stand, for the
next session. Everything named under `runs/` is on the development server
only, never in git.

## Done

- `fetch()` downloads PRIDE files with aria2 from each SDRF row's
  `comment[file uri]` (pridepy removed). Complete files are left out of
  aria2's input, and every file is checked against PRIDE's MD5 list.
- MaxQuant refuses a layer with fewer than two runs (MaxQuant 2.9.0's LFQ
  needs two).
- CI pins `actions/checkout` v7.0.1. Secret scanning and push protection are
  enabled on the repository.
- The pilot's 48 raw files are in `runs/trk_neuroblastoma/raw/{phospho,protein}/`
  and all 48 match PRIDE's MD5 (the `fetch:pride` step is finished in the ledger).
- `ptmcurve inspect` (0.6.0) reads route 1's `STY_79.9663.tsv`
  (see `docs/PILOT.md`).
- Two-run test study: `studies/trk_neuroblastoma_mini.toml`. Its MaxQuant run
  was stopped after 82 min, in the first search; job times and disk use are in
  `docs/PILOT.md` and `docs/checked.md`.

## Next, in order

1. **One-pass, cached digests.** The tests are written and skipped:
   `tests/front_end/test_cf_digests.py` (remove the module-level
   `pytest.skip`). The plan:
   - `ledger.file_digests(path)`: MD5 and SHA-256 in one read (8 MiB blocks).
   - `Ledger.digests(files)`: both kept in `hash_cache` by size and mtime,
     the files not in the cache hashed a few at a time (threads);
     `Ledger.checksums()` uses the same cache.
   - `fetch.verify_md5(files, sums, digests=None)`: takes `Ledger.digests`,
     and records each file's SHA-256 under `sha256`. `pride_plan()` and the
     adopt fetch in `raw.py` pass `self.ledger.digests`.

   Why: `/home` is NFS, and uncached reads cap at about 117 MB/s however
   many files run at once, so 84 GB takes about 12 min. Today the MD5 check
   reads every file, then `phospho()`/`protein()` read them all again for
   SHA-256, and a rerun of `fetch` reads them a third time.
2. MaxQuant on the full pilot, one layer at a time (`threads = 24` in the
   study):
   ```bash
   export MAXQUANT_HOME=<the MaxQuant 2.9.0 folder>   # never committed
   pixi run phospho studies/trk_neuroblastoma.toml
   pixi run protein studies/trk_neuroblastoma.toml
   pixi run exports studies/trk_neuroblastoma.toml
   ```
   Expect at least ~520 GB of disk (6.3 times the zips in the test) and many
   hours. The test spent 82 min on 2 runs before the first search; the full
   time is unknown. Watch `<raw_dir>/combined/proc/#runningTimes.txt`.
   The test study's interrupted outputs are in
   `runs/trk_neuroblastoma_mini/raw/phospho/`. Delete them, or run the test
   again with `"--again"`.
3. `ptmcurve inspect` on MaxQuant's `Phospho (STY)Sites.txt`. That ptmcurve
   reads a 2.9.0 site table is still unverified.
4. Compare route 2 with route 1: a one-off script outside the package
   (ChronosForge computes no statistics). Compare site identity (protein,
   residue, position), per-run rank correlation of log2 intensity on shared
   sites, and the sites only one route finds. Report it in `docs/PILOT.md`,
   with the differences in how the two were made: Andromeda vs MSFragger,
   MaxQuant LFQ vs IonQuant, and FASTA UniProt 2026_04.
5. `pixi run release studies/trk_neuroblastoma.toml` for route 1. Now that
   `fetch:pride` is finished it is no longer blocked. Dry-run it first; it
   must create a new version, never overwrite one.

## For the owner to decide

- Aspera (`ascp`, under IBM's licence) or Globus (your own login) could
  download faster than FTP. Neither is used.
- ptmcurve's README install command needs the package name:
  `cargo install --git https://github.com/bibymaths/ptmcurve --tag v0.6.0 --features cli --locked ptmcurve`
  (without it: "multiple packages with binaries found").

## Still not validated

quantms and quantmsdiann (no container engine here), fetchngs and rnaseq on
real data, any RNA-seq study, and every MaxQuant number for this pilot.
