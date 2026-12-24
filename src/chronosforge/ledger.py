"""The step ledger: what ran, with which inputs, parameters and versions.

``<outdir>/.chronosforge/ledger.json`` holds one entry per step (``fetch``,
``phospho``, ...). A step's *fingerprint* is the SHA-256 of its inputs'
SHA-256 sums, its parameters and its versions. A step is skipped when its
last attempt finished and the fingerprint is unchanged. A step whose last
attempt failed or was interrupted is resumed (Nextflow ``-resume``).

File sums are cached by path, size and modification time, so unchanged raw
files are not read again.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .runner import now

FINISHED = "finished"
FAILED = "failed"
RUNNING = "running"


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _files(paths: list[Path]) -> list[Path]:
    out: list[Path] = []
    for p in paths:
        if p.is_dir():
            out.extend(sorted(x for x in p.rglob("*") if x.is_file()))
        elif p.is_file():
            out.append(p)
    return out


@dataclass
class Ledger:
    path: Path

    def _load(self) -> dict[str, Any]:
        if not self.path.is_file():
            return {"schema": "chronosforge-ledger-1", "steps": {}, "hash_cache": {}}
        data: dict[str, Any] = json.loads(self.path.read_text(encoding="utf-8"))
        return data

    def _save(self, data: dict[str, Any]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp, self.path)

    def checksums(self, paths: list[Path], save: bool = True) -> dict[str, str]:
        """SHA-256 of every file under ``paths`` (cached by size and mtime)."""
        data = self._load()
        cache: dict[str, Any] = data.setdefault("hash_cache", {})
        out: dict[str, str] = {}
        for f in _files(paths):
            st = f.stat()
            key = str(f.resolve())
            hit = cache.get(key)
            if hit and hit["size"] == st.st_size and hit["mtime_ns"] == st.st_mtime_ns:
                out[key] = hit["sha256"]
                continue
            digest = sha256_file(f)
            cache[key] = {"size": st.st_size, "mtime_ns": st.st_mtime_ns, "sha256": digest}
            out[key] = digest
        if save:
            self._save(data)
        return out

    def fingerprint(
        self,
        inputs: dict[str, str],
        params: dict[str, Any],
        versions: dict[str, str],
    ) -> str:
        body = json.dumps(
            {"inputs": inputs, "params": params, "versions": versions},
            sort_keys=True,
            default=str,
        )
        return sha256_text(body)

    def entry(self, step: str) -> dict[str, Any] | None:
        entry: dict[str, Any] | None = self._load()["steps"].get(step)
        return entry

    def steps(self) -> dict[str, dict[str, Any]]:
        steps: dict[str, dict[str, Any]] = self._load()["steps"]
        return steps

    def start(self, step: str, fingerprint: str, record: dict[str, Any]) -> None:
        data = self._load()
        previous = data["steps"].get(step, {})
        attempts = list(previous.get("attempts", []))
        data["steps"][step] = {
            **record,
            "status": RUNNING,
            "fingerprint": fingerprint,
            "started": now(),
            "ended": None,
            "exit_status": None,
            "attempts": attempts,
        }
        self._save(data)

    def finish(self, step: str, exit_status: int, extra: dict[str, Any] | None = None) -> None:
        data = self._load()
        entry = data["steps"][step]
        entry["status"] = FINISHED if exit_status == 0 else FAILED
        entry["exit_status"] = exit_status
        entry["ended"] = now()
        if extra:
            entry.update(extra)
        entry["attempts"].append(
            {
                "started": entry["started"],
                "ended": entry["ended"],
                "exit_status": exit_status,
                "fingerprint": entry["fingerprint"],
            }
        )
        self._save(data)

    def decide(self, step: str, fingerprint: str, again: bool) -> str:
        """``run``, ``resume`` or ``skip`` for a step about to start."""
        entry = self.entry(step)
        if entry is None:
            return "run"
        if entry["status"] == FINISHED and entry["fingerprint"] == fingerprint and not again:
            return "skip"
        if entry["status"] in (FAILED, RUNNING) and not again:
            return "resume"
        return "run"
