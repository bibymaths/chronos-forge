# metadata/

## Purpose

First-class tracking of every dataset, analysis, and job in the pipeline.
All registries use plain, portable formats (CSV/TSV/YAML) so they can be read
by any tool without a database dependency.

## Files

| File | Description |
|------|-------------|
| `dataset_registry.csv` | One row per dataset; links raw files to processing status |
| `analysis_registry.csv` | One row per completed analysis; links results paths |
| `job_registry.csv` | One row per scheduler job; enables failure tracing |

## Note on the committed rows

The rows committed in `dataset_registry.csv` (`PROJECT001`, `HeLa_T0_rep1` …)
do not correspond to any file in this repository, and their origin is not
recorded. Treat them as format examples, not as a record of real data. They are
left unchanged because registries are append-only.

## Update Rules

- Append-only: never delete rows; use the `processing_status` field to mark
  deprecation or failure.
- Always update `last_updated` when editing a row.
- Use ISO 8601 timestamps (`YYYY-MM-DDTHH:MM:SSZ`).
- Scripts `scripts/register_dataset.py` and `scripts/collect_provenance.py`
  handle updates automatically.

## Optional: SQLite

If the CSV files grow unwieldy (> 10 000 rows), an optional SQLite database
`metadata.db` can be maintained alongside the CSV exports.  The CSV files
remain the authoritative source; the SQLite database is a derived index.
