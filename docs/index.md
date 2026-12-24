---
title: Home
---

<div class="hero" markdown>
![ChronosForge: raw MS and RNA-seq runs in, recorded files out](assets/brand/wordmark-light.svg#only-light)
![ChronosForge: raw MS and RNA-seq runs in, recorded files out](assets/brand/wordmark-dark.svg#only-dark)
</div>

The raw-data front end of the PhosKinTime ecosystem: it runs public pipelines
on raw MS and RNA-seq files, records exactly what ran, and hands over files
that ptmcurve can read. It computes no statistics, fold changes, identifier
mappings or imputation.

```python
from chronosforge import Raw
raw = Raw("studies/trk_neuroblastoma.toml")
raw.check(); raw.fetch(); raw.phospho(); raw.protein(); raw.mrna(); raw.exports(); raw.release()
```

- Steps: [check](step-check.md), [fetch](step-fetch.md),
  [phospho](step-phospho.md), [protein](step-protein.md),
  [mrna](step-mrna.md), [adopt](step-adopt.md), [exports](step-exports.md),
  [release](step-release.md).
- [The study file](study-file.md)
- [The pilot](PILOT.md)
- [What is not validated](not-validated.md)
- [Design](DESIGN.md) and [what was checked](checked.md)
