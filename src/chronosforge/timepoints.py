"""Time labels: ``T60``, ``T6h``, ``10 minute``, ``24 h``, ``0``.

Extends the label rule of the legacy parser (``apps/api/contracts/timepoints.py``, tag
v0.1.0-legacy:
``T<number>[h|m|min|d]``) with SDRF-style values (``<number> <unit>``). A bare
number or a bare ``T<number>`` takes the layer's declared unit; no unit is ever
guessed. Days are converted to hours, and every conversion is reported through
:attr:`Time.converted_from`, so the caller can say so.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

#: The units a layer may declare. Days are accepted and converted to hours.
LAYER_UNITS = ("s", "min", "h")
_ACCEPTED = (*LAYER_UNITS, "d")

_SPELLINGS = {
    "s": "s",
    "sec": "s",
    "secs": "s",
    "second": "s",
    "seconds": "s",
    "m": "min",  # only after T (legacy labels such as T30m)
    "min": "min",
    "mins": "min",
    "minute": "min",
    "minutes": "min",
    "h": "h",
    "hr": "h",
    "hrs": "h",
    "hour": "h",
    "hours": "h",
    "d": "d",
    "day": "d",
    "days": "d",
}

_IN_SECONDS = {"s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0}

_T_LABEL = re.compile(r"^T(\d+(?:\.\d+)?)(h|min|m|d|s)?$")
_VALUE_UNIT = re.compile(r"^(\d+(?:\.\d+)?)\s*([A-Za-z]+)?$")


@dataclass(frozen=True)
class Time:
    """A parsed time point.

    ``value`` is in ``unit``; ``label`` is the text it came from.
    ``converted_from`` is the unit of the label when it differed from ``unit``.
    """

    value: float
    unit: str
    label: str
    converted_from: str | None = None


def normalise_unit(text: str) -> str:
    """Map a unit spelling to ``s``, ``min``, ``h`` or ``d``; raise on anything else."""
    unit = _SPELLINGS.get(text.strip().lower())
    if unit is None or (unit == "min" and text.strip().lower() == "m"):
        raise ValueError(
            f"unknown time unit {text!r}; use s, min or h (days are converted to hours)"
        )
    return unit


def _convert(value: float, unit: str, to: str) -> float:
    return value * _IN_SECONDS[unit] / _IN_SECONDS[to]


def parse_time(label: str, layer_unit: str) -> Time:
    """Parse one time label into the layer's unit.

    ``layer_unit`` is the unit declared for the layer (``s``, ``min``, ``h``,
    or ``d``, which becomes ``h``). A label with its own unit is converted to
    the layer's unit and the conversion is recorded.
    """
    declared = normalise_unit(layer_unit)
    target = "h" if declared == "d" else declared
    text = str(label).strip()
    m = _T_LABEL.match(text)
    if m:
        value = float(m.group(1))
        unit = _SPELLINGS[m.group(2)] if m.group(2) else declared
    else:
        m = _VALUE_UNIT.match(text)
        if not m:
            raise ValueError(
                f"cannot read time {text!r}; write T60, T6h, '10 min', '24 h' or a "
                "bare number in the layer's unit"
            )
        value = float(m.group(1))
        unit = normalise_unit(m.group(2)) if m.group(2) else declared
    if unit not in _ACCEPTED:
        raise ValueError(f"unknown time unit in {text!r}")
    converted_from = unit if unit != target else None
    return Time(_convert(value, unit, target), target, text, converted_from)


def layer_unit(declared: str) -> str:
    """The unit a layer is stored in: the declared one, with days as hours."""
    unit = normalise_unit(declared)
    return "h" if unit == "d" else unit


def format_value(value: float) -> str:
    """Write a time value without a trailing ``.0``."""
    return str(int(value)) if float(value).is_integer() else repr(float(value))
