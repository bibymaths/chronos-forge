"""The seven lines, as a script: pixi run python examples/my_raw.py studies/<id>.toml [--dry-run]

Each step prints its commands before running them and is skipped when it
finished with unchanged inputs, parameters and versions. A pending study
runs only with --dry-run.
"""

import sys

from chronosforge import Raw

study = sys.argv[1] if len(sys.argv) > 1 else "studies/trk_neuroblastoma.toml"
dry = "--dry-run" in sys.argv

raw = Raw(study, dry_run=dry)
raw.check()
if not raw.ok and not dry:
    sys.exit("check() found something missing; see above")
raw.fetch()
for layer in ("phospho", "protein", "mrna"):
    if layer in raw.study.adopt:
        raw.adopt(layer)  # an adopted table takes the place of a pipeline run
    elif layer in raw.study.layers:
        getattr(raw, layer)()
print(raw.exports())
if not dry:
    raw.release()
