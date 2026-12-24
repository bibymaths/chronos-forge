# protein()

```python
raw.protein()
```

The protein layer holds the **unenriched** runs only: every SDRF row must say
`no enrichment`, and the study file must say `enrichment = "none"`. A protein
layer never comes from enriched runs. Engines are as for
[phospho()](step-phospho.md), without the phospho modifications or
localisation. FragPipe uses `fragpipe.workflow_protein` (for example
`LFQ-MBR`) and writes `combined_protein.tsv`. MaxQuant searches the protein
layer with its defaults and refuses a `mqpar.xml` that would search
`Phospho (STY)` there; it writes `combined/txt/proteinGroups.txt`. ptmcurve
does not read protein tables; `exports()` says so.
