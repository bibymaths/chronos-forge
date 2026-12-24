# exports()

```python
table = raw.exports()
print(table)              # aligned text
table.to_csv("x.csv")     # also written to <outdir>/exports/exports.csv
for row in table: ...     # dicts
```

`exports()` returns one row per produced file:

| column | meaning |
|---|---|
| `layer` | `phospho`, `protein` or `mrna` |
| `file` | the file handed over, unchanged |
| `read by ptmcurve today` | `yes`, `planned` (QPX) or `no` |
| `study.data.add` | the line that adds it, with its `design=` file |

It also writes a ptmcurve `--design` file for each MS layer
(`<outdir>/exports/<layer>_design.csv`: `sample, condition, replicate,
tech_replicate, time, time_unit`), using the sample names the table uses.

Its notes say plainly:

- that ptmcurve does not read QPX yet (planned), and does not read FragPipe
  25's `combined_site.tsv` or protein tables;
- that the search FASTA cannot reach quantmsdiann's QPX export;
- which layers have produced nothing yet;
- the result of `ptmcurve inspect <file>` for each file ptmcurve reads, or
  that ptmcurve is not installed, so `inspect` was not run.

**`study.data.add(...)` is unverified.** It is the form the owner asked for.
No such function exists in phoskintime, chronosptm, ptmweave or
phoskintime-core (searched 2026-12-24).
