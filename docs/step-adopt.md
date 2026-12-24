# adopt(layer, file)

```python
raw.adopt("phospho")                         # the file named in [adopt.phospho]
raw.adopt("protein", "path/to/table.tsv")    # or another copy of it
```

Use a table somebody else produced (for example, the authors' FragPipe
output) instead of running a pipeline. The table is not changed or copied.
ChronosForge:

- records its source, URL, tool and tool version (from `[adopt.<layer>]`)
  and its SHA-256, and compares the SHA-256 with `adopt.<layer>.sha256` if
  that is given;
- reads the ptmcurve design given in `adopt.<layer>.design` and checks that
  every sample in it is a column of the table (`<sample> Intensity`);
- counts the table's runs that the design does not name;
- refuses a protein table as the phospho layer, and a site table as the
  protein layer;
- marks a site table that ptmcurve reads today (`STY_79.9663.tsv`,
  `combined_site_<mod>.tsv`) as **ready**.

To leave runs out of a table, list them in the design with an `exclude`
reason, as ptmcurve's design format allows. The pilot does this for every run
outside its subset.
