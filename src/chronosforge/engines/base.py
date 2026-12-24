"""What every engine returns."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..runner import Command


@dataclass(frozen=True)
class WriteFile:
    """A file a step writes before its command runs."""

    path: Path
    text: str
    why: str


@dataclass
class Plan:
    """Everything one step will do."""

    step: str
    engine: str
    outdir: Path
    commands: list[Command]
    writes: list[WriteFile] = field(default_factory=list)
    inputs: list[Path] = field(default_factory=list)
    params: dict[str, Any] = field(default_factory=dict)
    versions: dict[str, str] = field(default_factory=dict)
    #: Reasons the plan can be shown but not run on this machine.
    blockers: list[str] = field(default_factory=list)
    #: Things the user must know (printed with the plan).
    notes: list[str] = field(default_factory=list)
    #: Called after the commands succeed; returns extra facts for the record.
    after: Callable[[], dict[str, Any]] | None = None
    #: Builds the commands again with Nextflow's -resume.
    resume: Callable[[], list[Command]] | None = None
