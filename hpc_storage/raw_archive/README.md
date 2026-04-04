# raw_archive/

## Purpose

Immutable storage of all raw input files.  Once a file is written here it
**must not be modified or deleted**.  Treat this directory like a read-only
data vault.

## Rules

- Set directory permissions to `555` (read + execute) and file permissions to
  `444` (read-only) after ingest:
  ```bash
  chmod -R a-w raw_archive/PROJECT001/DATASET001/
  ```
- Register every file in `metadata/dataset_registry.csv` before processing.
- Generate and store per-file SHA-256 checksum sidecars on ingest for every
  raw file (for example, `<raw_filename>.raw.sha256`). Use `sha256sum` directly
  or `scripts/generate_manifest.py` on the raw_archive directory after ingest.
- Never symlink from `processing/` into `raw_archive/`; always copy or pass
  absolute paths.

## Layout

```
raw_archive/
└── <project_id>/
    └── <dataset_id>/
        ├── <raw_filename>.raw
        ├── <raw_filename>.raw.sha256
        └── ingest_manifest.json
```

## Naming

Raw files keep their original instrument filenames. The parent directories use
the canonical project and dataset IDs defined in `docs/naming_conventions.md`.
