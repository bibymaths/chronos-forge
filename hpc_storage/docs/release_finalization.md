# ChronosForge — Phase: atomic release publication

New files (no changes to existing scripts):

- `hpc_storage/scripts/finalize_release.py`
- `tests/test_finalize_release.py`

The project already has structural validation, manifest generation, file-level SHA-256 checks, and synthetic HPC lifecycle tests. This phase adds:

1. A preflight check on a **copy** of an existing versioned analysis directory.
2. An external, write-once digest record (JSON; use a protected and independently backed-up ledger).
3. An atomic Linux `renameat2(RENAME_NOREPLACE)` of a prepared staging directory to a published versioned directory.
4. A verification command that checks both local file integrity and the external digest.
5. No-overwrite semantics; there is intentionally **no `--force` option**.

## Install

Copy these two files into the same paths in your ChronosForge clone. No changes to
`uv.lock` or the existing GitHub Actions workflow are required; its Python
regression job already runs `pytest tests/`.

## Tests

```bash
cd ~/git/chronos-forge
uv run --locked python -m pytest tests/test_finalize_release.py -v --tb=short
uv run --locked python -m pytest tests/ -q
uv run --locked python -m pytest integration_tests/test_hpc_release.py -v
```

## Example

The source is an already assembled versioned analysis tree, created using
`create_project_structure.py` and populated with validated outputs and real
provenance data. It is left unchanged. Destination is an **absent** path on a
Linux filesystem supporting `renameat2(RENAME_NOREPLACE)`.

```bash
uv run --locked python hpc_storage/scripts/finalize_release.py publish \
  --source /path/to/staging/results/PROJECT001/DATASET001/ANALYSIS001/v0.1.0 \
  --destination /path/to/published/results/PROJECT001/DATASET001/ANALYSIS001/v0.1.0 \
  --ledger-dir /path/to/protected/release_digest_ledger

uv run --locked python hpc_storage/scripts/finalize_release.py verify \
  --destination /path/to/published/results/PROJECT001/DATASET001/ANALYSIS001/v0.1.0 \
  --ledger-dir /path/to/protected/release_digest_ledger
```

The source version name and the destination version name must match. The
source must include all mandatory directory structure, `config_used.yaml`,
`provenance.yaml` with actual metadata, and output files. This script
regenerates the manifest and checksum file in a *staging copy*.

## What this does not guarantee

- **Atomic directory visibility**, not an atomic transaction spanning the
  release directory and its separate ledger; in a process/system crash, manual
  reconciliation may be needed. Post-publish failures leave evidence intact.
- **No-replace publication via this interface**, not cryptographic proof that
  an administrator cannot mutate the published files or ledger.
- The external ledger is only a trust anchor when it is backed up or access-
  controlled separately from release writers. Same-user writable records can
  be tampered with. Consider an off-host copy, controlled object storage, or
  WORM/retention policies before treating this as durable attestation.
- Does not make file contents immutable using filesystem-specific attributes.
- Does not run real MaxQuant, MSstats, STAR/Salmon, or DESeq2.
- Does not automatically update the analysis registry. Run the existing
  `collect_provenance.py` only after publication and verify returns success.
- Do not run `generate_manifest.py` on a published release: it rewrites the
  manifest and will invalidate the external digest anchor.
- Only publish **curated results** in this workflow. Copying terabytes of raw
  data into release staging is intentionally outside its scope.

## Recovery

If publish exits nonzero, inspect the destination and external ledger. Do not
rerun with an overwrite option. If both are present, run `verify` to establish
whether the publication is complete. The script uses exclusive locks and
no-replace rename to protect concurrent users of this interface.
