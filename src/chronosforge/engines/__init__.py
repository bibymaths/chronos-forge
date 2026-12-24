"""One module per pipeline. Each builds a :class:`Plan`; none runs anything.

A plan names the files to write (sample sheets, manifests, workflows), the
commands to run, the inputs to fingerprint, the parameters and versions to
record, and anything that blocks it. :class:`chronosforge.raw.Raw` shows and
runs plans.
"""

from .base import Plan, WriteFile

__all__ = ["Plan", "WriteFile"]
