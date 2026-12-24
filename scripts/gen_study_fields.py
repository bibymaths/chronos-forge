"""Rewrite the field table in docs/study-file.md from chronosforge.schema.FIELDS.

Run: pixi run python scripts/gen_study_fields.py
"""

from pathlib import Path

from chronosforge.schema import FIELDS

DOC = Path(__file__).resolve().parents[1] / "docs" / "study-file.md"
START = "| key | type | required | allowed | meaning |"
END = "\n\n## Rules checked when the file is loaded"
NAMES = {"str": "string", "int": "integer", "list": "list", "dict": "table"}


def table() -> str:
    rows = [START, "|---|---|---|---|---|"]
    for f in FIELDS:
        t = f.type.__name__ if isinstance(f.type, type) else "/".join(x.__name__ for x in f.type)
        allowed = ", ".join(f"`{a}`" for a in f.allowed)
        req = "yes" if f.required else "no"
        rows.append(f"| `{f.key}` | {NAMES.get(t, t)} | {req} | {allowed} | {f.help} |")
    return "\n".join(rows)


def main() -> None:
    text = DOC.read_text()
    a = text.index(START)
    b = text.index(END)
    DOC.write_text(text[:a] + table() + text[b:])


if __name__ == "__main__":
    main()
