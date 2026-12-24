"""Errors that name the file, the field, the problem and the fix."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Problem:
    """One thing that is wrong, and how to fix it."""

    file: str
    field: str
    message: str
    fix: str = ""

    def __str__(self) -> str:
        where = f"{self.file}: {self.field}" if self.field else self.file
        text = f"{where}: {self.message}"
        return f"{text}. Fix: {self.fix}" if self.fix else text


class ChronosForgeError(Exception):
    """Base class for every error raised by chronosforge."""


class StudyError(ChronosForgeError):
    """A study file or one of its design files is invalid.

    All problems found are reported together, not only the first one.
    """

    def __init__(self, problems: list[Problem]) -> None:
        self.problems = list(problems)
        lines = "\n".join(f"  - {p}" for p in self.problems)
        n = len(self.problems)
        super().__init__(f"{n} problem{'s' if n != 1 else ''} found:\n{lines}")


class StepError(ChronosForgeError):
    """A step cannot run, or ran and failed."""


class NotReadyError(ChronosForgeError):
    """A step needs something that an earlier step has not produced yet."""
