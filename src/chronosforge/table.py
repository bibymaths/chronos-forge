"""A small table (no pandas needed): what ``Raw.exports()`` returns."""

from __future__ import annotations

import csv
from collections.abc import Iterator
from pathlib import Path


class Table:
    def __init__(self, columns: tuple[str, ...], rows: list[tuple[str, ...]], notes: list[str]):
        self.columns = columns
        self.rows = rows
        self.notes = notes

    def __len__(self) -> int:
        return len(self.rows)

    def __iter__(self) -> Iterator[dict[str, str]]:
        for r in self.rows:
            yield dict(zip(self.columns, r, strict=True))

    def column(self, name: str) -> list[str]:
        i = self.columns.index(name)
        return [r[i] for r in self.rows]

    def __str__(self) -> str:
        widths = [
            max([len(c), *(len(r[i]) for r in self.rows)]) for i, c in enumerate(self.columns)
        ]

        def line(cells: tuple[str, ...]) -> str:
            return " | ".join(c.ljust(w) for c, w in zip(cells, widths, strict=True)).rstrip()

        out = [line(self.columns), "-+-".join("-" * w for w in widths)]
        out += [line(r) for r in self.rows]
        out += [f"note: {n}" for n in self.notes]
        return "\n".join(out)

    __repr__ = __str__

    def to_csv(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(self.columns)
            w.writerows(self.rows)
        return path
