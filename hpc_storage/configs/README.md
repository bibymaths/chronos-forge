# configs/

## Purpose

Versioned snapshots of all parameter files used for pipeline runs.  Every
analysis can be reproduced exactly by re-running with its stored config.

## Layout

```
configs/
└── <project_id>/
    └── <dataset_id>/
        └── <analysis_id>_<pipeline_version>_config.yaml
```

## Rules

- Config files are **copied** into this directory before each run starts.
- The same file is also copied into the analysis output directory as
  `config_used.yaml` for co-location with results.
- Never modify a stored config retroactively.
- Use descriptive parameter comments inside YAML files.

## Example

```yaml
# configs/PROJECT001/DATASET001/ANALYSIS001_v1.0.0_config.yaml
pipeline_version: "v1.0.0"
fdr_threshold: 0.01
min_peptides: 2
normalization: "median"
imputation: "minprob"
reference_fasta: "references/human/UP000005640_9606_reviewed_20240101.fasta"
```
