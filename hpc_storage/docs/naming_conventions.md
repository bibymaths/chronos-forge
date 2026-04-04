# Naming Conventions

All identifiers used in this pipeline follow strict rules designed for
sortability, parseability, and HPC-safety (no spaces or shell-fragile
characters).

---

## General Rules

| Rule | Rationale |
|------|-----------|
| Uppercase alphanumeric + underscore only | Safe in filenames, URLs, env vars, YAML |
| No spaces, hyphens (in IDs), or special characters | Prevents shell quoting bugs |
| First character must be a letter | Avoids ambiguity with numbers |
| 3–32 characters | Long enough to be meaningful, short enough to read |
| Regex: `^[A-Z][A-Z0-9_]{2,31}$` | Machine-enforceable |

Pipeline versions follow **semantic versioning** prefixed with `v`:
`^v\d+\.\d+\.\d+$` (e.g. `v1.0.0`, `v2.3.14`)

---

## project_id

Identifies the top-level research project.

**Format**: `PROJECT<NNN>` or a meaningful abbreviation

| Example | Meaning |
|---------|---------|
| `PROJECT001` | Generic sequential ID |
| `HELA_TIMECOURSE` | Descriptive name |
| `MOUSE_KO_2024` | Species + experiment + year |

**Script validation**:
```python
import re
assert re.match(r'^[A-Z][A-Z0-9_]{2,31}$', project_id)
```

---

## dataset_id

Identifies a logical grouping of raw files (e.g. one LC-MS/MS run, one
biological condition × replicate set).

**Format**: `DATASET<NNN>` or descriptive

| Example | Meaning |
|---------|---------|
| `DATASET001` | Sequential |
| `HELA_T0_REP1` | Condition + replicate |
| `BATCH001_HELA_T6H` | Batch + condition |

---

## sample_id

Unique identifier for a single biological sample.

**Format**: `<condition>_<replicate>` or instrument-assigned name

| Example |
|---------|
| `HeLa_T0_rep1` |
| `Mouse_KO_liver_rep2` |
| `CTRL_B01_R03` |

> Note: sample_id may use mixed case and underscores but **no spaces**.

---

## analysis_id

Identifies a specific analysis run (one execution of the full pipeline).
A dataset may have multiple analyses (e.g. different parameters, re-runs).

**Format**: `ANALYSIS<NNN>` or `<label>_<NNN>`

| Example |
|---------|
| `ANALYSIS001` |
| `ANALYSIS002` |
| `RERUN_FDR001_001` |

> Increment the number for each new analysis; do not reuse IDs.

---

## run_id / job_id

The scheduler-assigned job identifier.  Used in log filenames and
provenance records.

**Format**: numeric (SLURM default) or alphanumeric (other schedulers)

| Example |
|---------|
| `12345` (SLURM) |
| `job-abc123` (PBS/Torque) |

In filenames, prefix with the analysis ID:
```
ANALYSIS001_20240315T143000_12345.log
```

---

## pipeline_version

Follows **semantic versioning** prefixed with `v`.

| Format | Example |
|--------|---------|
| `vMAJOR.MINOR.PATCH` | `v1.0.0` |
| | `v1.2.3` |
| | `v2.0.0` |

> Bump MAJOR for breaking changes, MINOR for new features, PATCH for
> bug fixes.

---

## Timestamps

Use **ISO 8601 UTC** in filenames and metadata fields:

| Use | Format | Example |
|-----|--------|---------|
| In filenames | `YYYYMMDDTHHMMSS` | `20240315T143000` |
| In YAML/JSON | `YYYY-MM-DDTHH:MM:SSZ` | `2024-03-15T14:30:00Z` |

---

## File Naming Examples

```
# Log files
logs/pipeline/PROJECT001/ANALYSIS001_20240315T143000_12345.log
logs/scheduler/PROJECT001/ANALYSIS001_20240315T143000_12345.out

# Config snapshots
configs/PROJECT001/DATASET001/ANALYSIS001_v1.0.0_config.yaml

# Manifests
manifests/PROJECT001/DATASET001_ANALYSIS001_v1.0.0_manifest.json

# Raw files (keep original instrument names)
raw_archive/PROJECT001/DATASET001/20240315_HeLa_T0_rep1.raw
```

---

## Summary Table

| ID type | Format | Example |
|---------|--------|---------|
| `project_id` | `^[A-Z][A-Z0-9_]{2,31}$` | `PROJECT001` |
| `dataset_id` | `^[A-Z][A-Z0-9_]{2,31}$` | `DATASET001` |
| `analysis_id` | `^[A-Z][A-Z0-9_]{2,31}$` | `ANALYSIS001` |
| `pipeline_version` | `^v\d+\.\d+\.\d+$` | `v1.0.0` |
| `sample_id` | no spaces, no special chars | `HeLa_T0_rep1` |
| `job_id` | scheduler-assigned numeric | `12345` |
| timestamp (filename) | `YYYYMMDDTHHMMSS` | `20240315T143000` |
| timestamp (metadata) | ISO 8601 UTC | `2024-03-15T14:30:00Z` |
