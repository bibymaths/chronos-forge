"""Timepoint label parsing and ordering (no unit guessing for bare labels)."""

from __future__ import annotations

import re
from typing import Iterable

_TP_RE = re.compile(r"^T(\d+(?:\.\d+)?)(h|min|m|d)?$")
_UNITS = {"h": "hours", "m": "minutes", "min": "minutes", "d": "days"}


def _parse(tp: str) -> tuple[float, str | None]:
    m = _TP_RE.match(str(tp).strip())
    if not m:
        raise ValueError(
            f"Cannot parse timepoint label {tp!r}; expected T<number>[h|m|min|d] (e.g. T60, T6h)"
        )
    return float(m.group(1)), (_UNITS[m.group(2)] if m.group(2) else None)


def parse_time_value(tp: str, default_unit: str) -> tuple[float, str]:
    """T60 -> (60.0, default_unit); T6h -> (6.0, 'hours'); T30m/T30min -> minutes; T2d -> days."""
    value, unit = _parse(tp)
    return value, unit or default_unit


def order_timepoints(
    tps: Iterable[str], baseline: str, default_unit: str
) -> tuple[list[str], list[float], str]:
    """Baseline first (value 0, unit-neutral), then ascending by numeric value.

    Returns (ordered labels, values, resolved unit). Mixed explicit units, or explicit
    units mixed with bare labels under a different default unit, raise ValueError.
    """
    others = list(dict.fromkeys(t for t in tps if t != baseline))
    parsed = {t: _parse(t) for t in others}
    explicit = {u for _, u in parsed.values() if u}
    has_bare = any(u is None for _, u in parsed.values())
    if len(explicit) > 1 or (explicit and has_bare and default_unit not in explicit):
        raise ValueError(
            f"mixed time units among timepoints {others}: explicit={sorted(explicit)}, "
            f"bare labels={'yes' if has_bare else 'no'}, default_unit={default_unit!r}"
        )
    unit = next(iter(explicit)) if explicit else default_unit
    ordered = sorted(others, key=lambda t: (parsed[t][0], t))
    return [baseline, *ordered], [0.0, *[parsed[t][0] for t in ordered]], unit


def parse_contrast_label(label: str) -> tuple[str, str | None]:
    """Split 'TNF_T60 vs TNF_T0' / 'T60_vs_T0' / 'T60-T0' into (numerator_tp, denominator_tp).

    Uses the same separators and last-underscore-token rule as the legacy parse_timepoint.
    The denominator is None when no separator is present.
    """
    for sep in [" vs ", "_vs_", "-"]:
        if sep in label:
            num, _, den = label.partition(sep)
            return num.strip().split("_")[-1], den.strip().split("_")[-1]
    return label.strip(), None
