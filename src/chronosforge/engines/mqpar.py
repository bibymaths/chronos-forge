"""Edit an mqpar.xml that MaxQuantCmd --create wrote; change only what the spec names.

MaxQuant writes its own defaults for the version you installed (``--create``);
ChronosForge then sets, and only sets:

* the run lists: ``filePaths``, ``experiments`` (one experiment per run, so
  every run is its own ``Intensity <experiment>`` column), ``fractions``
  (32767, MaxQuant's "no fraction"), ``ptms`` (False), ``paramGroupIndices``
  (0) and ``referenceChannel`` (empty), the values ``--create`` writes for
  one run (docs/checked.md);
* ``numThreads``;
* variable modifications to add (``Phospho (STY)`` for the phospho layer)
  and ones that must be absent (the protein layer);
* ``[params.maxquant]`` overrides: each key must name exactly one element
  holding a single value, or the edit stops.

Run as ``python -m chronosforge.engines.mqpar <base.xml> <spec.json> <out.xml>``.
Only the standard library is used.
"""

from __future__ import annotations

import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

RUN_LISTS = {
    "fractions": ("short", "32767"),
    "ptms": ("boolean", "False"),
    "paramGroupIndices": ("int", "0"),
    "referenceChannel": ("string", ""),
}


class MqparError(ValueError):
    pass


def _one(root: ET.Element, tag: str) -> ET.Element:
    found = root.findall(f".//{tag}")
    if not found:
        raise MqparError(f"mqpar.xml has no element <{tag}>")
    if len(found) > 1:
        raise MqparError(f"mqpar.xml has {len(found)} elements <{tag}>; expected one")
    return found[0]


def _fill(parent: ET.Element, child: str, values: list[str]) -> None:
    for c in list(parent):
        parent.remove(c)
    for v in values:
        ET.SubElement(parent, child).text = v


def _text(v: Any) -> str:
    if isinstance(v, bool):
        return "True" if v else "False"
    return str(v)


def edit_mqpar(base: Path, spec: dict[str, Any], out: Path) -> None:
    tree = ET.parse(base)
    root = tree.getroot()
    files = [str(f) for f in spec["files"]]
    experiments = [str(e) for e in spec["experiments"]]
    if len(files) != len(experiments):
        raise MqparError(f"{len(files)} files but {len(experiments)} experiments")
    if not files:
        raise MqparError("no runs")
    _fill(_one(root, "filePaths"), "string", files)
    _fill(_one(root, "experiments"), "string", experiments)
    for tag, (child, value) in RUN_LISTS.items():
        _fill(_one(root, tag), child, [value] * len(files))
    if spec.get("num_threads"):
        _one(root, "numThreads").text = str(int(spec["num_threads"]))

    groups = root.findall("./parameterGroups/parameterGroup")
    if not groups:
        raise MqparError("mqpar.xml has no parameterGroups/parameterGroup")
    for g in groups:
        mods = g.find("variableModifications")
        if mods is None:
            raise MqparError("a parameterGroup has no <variableModifications>")
        have = [m.text or "" for m in mods]
        bad = [m for m in spec.get("forbid_variable_modifications", []) if m in have]
        if bad:
            raise MqparError(f"variable modification(s) {bad} must not be searched in this layer")
        for m in spec.get("add_variable_modifications", []):
            if m not in have:
                ET.SubElement(mods, "string").text = m
                have.append(m)

    for key, value in spec.get("overrides", {}).items():
        el = root.findall(f".//{key}")
        if not el:
            raise MqparError(f"override {key!r}: no element of that name in mqpar.xml")
        if len(el) > 1:
            raise MqparError(f"override {key!r}: {len(el)} elements of that name; ambiguous")
        if len(el[0]):
            raise MqparError(f"override {key!r}: <{key}> is a list, not a single value")
        el[0].text = _text(value)

    ET.indent(tree, space="   ")
    out.parent.mkdir(parents=True, exist_ok=True)
    # Empty elements as <x></x>, as MaxQuant writes them, not <x />.
    body = ET.tostring(root, encoding="unicode", short_empty_elements=False)
    # Keep MaxQuant's own root tag (its xmlns declarations), which ElementTree drops.
    original = re.search(r"<MaxQuantParams\b[^>]*>", base.read_text(encoding="utf-8-sig"))
    if original:
        body = re.sub(r"<MaxQuantParams\b[^>]*>", lambda _: original.group(0), body, count=1)
    out.write_text('<?xml version="1.0" encoding="utf-8"?>\n' + body + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 3:
        print("usage: python -m chronosforge.engines.mqpar <base.xml> <spec.json> <out.xml>")
        return 2
    base, spec, out = (Path(a) for a in args)
    try:
        edit_mqpar(base, json.loads(spec.read_text(encoding="utf-8")), out)
    except (MqparError, ET.ParseError, KeyError) as exc:
        print(f"mqpar: {exc}", file=sys.stderr)
        return 1
    print(f"mqpar: wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
