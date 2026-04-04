# manifests/

## Purpose

Machine-readable inventories of all finalized output files, organized by
project.  Each manifest records file paths, sizes, and SHA-256 checksums
so that completeness and integrity can be verified at any time.

## Layout

```
manifests/
└── <project_id>/
    └── <dataset_id>_<analysis_id>_<pipeline_version>_manifest.json
```

## Generation

```bash
python scripts/generate_manifest.py \
    --analysis-dir results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0 \
    --output manifests/PROJECT001/DATASET001_ANALYSIS001_v1.0.0_manifest.json
```

## Verification

```bash
sha256sum --check results/PROJECT001/DATASET001/ANALYSIS001/v1.0.0/checksums.sha256
```
