"""ChronosForge: the raw-data front end of the PhosKinTime ecosystem.

    from chronosforge import Raw
    raw = Raw("studies/trk_neuroblastoma.toml")
    raw.check(); raw.fetch(); raw.phospho(); raw.protein(); raw.mrna(); raw.exports(); raw.release()

It runs public pipelines on raw MS and RNA-seq files, records exactly what
ran, and hands over files that ptmcurve can read. It computes no statistics,
fold changes, identifier mappings or imputation.
"""

from .errors import ChronosForgeError, NotReadyError, StepError, StudyError
from .raw import Raw
from .study import Study, load_study
from .table import Table

__version__ = "0.2.0.dev0"
__all__ = [
    "ChronosForgeError",
    "NotReadyError",
    "Raw",
    "StepError",
    "Study",
    "StudyError",
    "Table",
    "load_study",
]
