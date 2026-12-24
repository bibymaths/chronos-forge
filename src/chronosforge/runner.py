"""Show a command, then run it with the tool's own output left on the terminal.

ChronosForge adds no progress bar: Nextflow, FragPipe, MaxQuant, aria2 and curl print their
own progress, and it stays visible because their stdout and stderr are the
terminal's.
"""

from __future__ import annotations

import os
import shlex
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path


@dataclass(frozen=True)
class Command:
    """One program to run."""

    argv: tuple[str, ...]
    cwd: Path | None = None
    env: dict[str, str] = field(default_factory=dict)  # added to the environment
    why: str = ""

    def shown(self) -> str:
        """The command as one shell line (with its extra environment and folder)."""
        env = " ".join(f"{k}={shlex.quote(v)}" for k, v in sorted(self.env.items()))
        line = shlex.join(self.argv)
        prefix = f"cd {shlex.quote(str(self.cwd))} && " if self.cwd else ""
        return f"{prefix}{env + ' ' if env else ''}{line}"


@dataclass(frozen=True)
class Result:
    command: Command
    exit_status: int
    started: str
    ended: str


def now() -> str:
    """UTC time, ISO 8601, seconds."""
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def say(text: str) -> None:
    print(f"[chronosforge] {text}", file=sys.stderr, flush=True)


def show(cmd: Command) -> None:
    """Print a command before it runs (or instead of running it, in a dry run)."""
    if cmd.why:
        say(cmd.why)
    print(f"$ {cmd.shown()}", file=sys.stderr, flush=True)


def run(cmd: Command) -> Result:
    """Show and run a command. Its output goes straight to the terminal."""
    show(cmd)
    started = now()
    env = {**os.environ, **cmd.env}
    try:
        proc = subprocess.run(list(cmd.argv), cwd=cmd.cwd, env=env, check=False)
        status = proc.returncode
    except FileNotFoundError:
        say(f"not found: {cmd.argv[0]}")
        status = 127
    except KeyboardInterrupt:
        say("interrupted; run the step again to resume")
        status = 130
    return Result(cmd, status, started, now())


def capture(argv: list[str], timeout: float = 30) -> tuple[int, str]:
    """Run a short query (a version, a test) and return its exit status and output."""
    try:
        proc = subprocess.run(argv, capture_output=True, text=True, timeout=timeout, check=False)
    except (FileNotFoundError, PermissionError) as exc:
        return 127, str(exc)
    except subprocess.TimeoutExpired:
        return 124, f"timed out after {timeout:g} s"
    return proc.returncode, (proc.stdout + proc.stderr).strip()
