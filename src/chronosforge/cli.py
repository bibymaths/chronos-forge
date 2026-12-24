"""``python -m chronosforge <step> <study.toml> [options]`` (the pixi tasks call this)."""

from __future__ import annotations

import argparse
import sys

from .errors import ChronosForgeError
from .raw import Raw

STEPS = ("check", "status", "fetch", "phospho", "protein", "mrna", "adopt", "exports", "release")


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="chronosforge",
        description="Run public pipelines on a study's raw files and hand the results to "
        "ptmcurve. Every command is shown before it runs.",
    )
    sub = p.add_subparsers(dest="step", required=True)
    for step in STEPS:
        s = sub.add_parser(step, help=(getattr(Raw, step).__doc__ or "").split("\n")[0])
        s.add_argument("study", help="studies/<id>.toml")
        if step == "adopt":
            s.add_argument("layer", choices=["phospho", "protein", "mrna"])
            s.add_argument("file", nargs="?", help="the table (default: adopt.<layer>.file)")
        if step == "fetch":
            s.add_argument(
                "--only",
                action="append",
                choices=["phospho", "protein", "mrna", "adopt"],
                default=[],
                help="download only these (repeatable)",
            )
        if step not in ("check", "status", "exports"):
            s.add_argument("--dry-run", action="store_true", help="show, write nothing")
        if step in ("fetch", "phospho", "protein", "mrna", "adopt"):
            s.add_argument("--again", action="store_true", help="run even if unchanged")
    return p


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        raw = Raw(args.study)
        dry = getattr(args, "dry_run", False)
        again = getattr(args, "again", False)
        if args.step == "check":
            raw.check()
            return 0 if raw.ok else 1
        if args.step == "status":
            raw.status()
        elif args.step == "fetch":
            raw.fetch(*args.only, dry_run=dry, again=again)
        elif args.step in ("phospho", "protein", "mrna"):
            getattr(raw, args.step)(dry_run=dry, again=again)
        elif args.step == "adopt":
            raw.adopt(args.layer, args.file, dry_run=dry, again=again)
        elif args.step == "exports":
            print(raw.exports())
        elif args.step == "release":
            raw.release(dry_run=dry)
    except ChronosForgeError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0
