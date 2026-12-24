"""Raw-file digests: MD5 and SHA-256 in one read, cached by size and mtime (invented files)."""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

import pytest

pytest.skip(
    "not built yet: one-pass, cached MD5 + SHA-256 (see HANDOFF.md)", allow_module_level=True
)

from chronosforge import ledger as ledger_mod  # noqa: E402
from chronosforge.engines.fetch import verify_md5  # noqa: E402
from chronosforge.ledger import Ledger, file_digests  # noqa: E402  # type: ignore[attr-defined]


def invented(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(f"INVENTED {text}\n" * 1000)
    return p


def test_file_digests_gives_md5_and_sha256_in_one_read(tmp_path: Path):
    p = invented(tmp_path, "a.d.zip", "raw file")
    d = file_digests(p)
    assert d["md5"] == hashlib.md5(p.read_bytes()).hexdigest()
    assert d["sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()


@pytest.fixture
def counted(monkeypatch: pytest.MonkeyPatch) -> list[Path]:
    """Every file actually read by the ledger's digest function."""
    reads: list[Path] = []
    real = ledger_mod.file_digests

    def counting(path: Path) -> dict[str, str]:
        reads.append(path)
        return real(path)

    monkeypatch.setattr(ledger_mod, "file_digests", counting)
    return reads


def test_ledger_digests_are_cached(tmp_path: Path, counted: list[Path]):
    led = Ledger(tmp_path / "ledger.json")
    files = [invented(tmp_path, f"{i}.d.zip", str(i)) for i in range(5)]
    first = led.digests(files)
    assert len(counted) == 5
    assert led.digests(files) == first
    assert len(counted) == 5  # nothing read again
    # the SHA-256 cache of a later step is the same cache: no read
    assert led.checksums(files) == {k: v["sha256"] for k, v in first.items()}
    assert len(counted) == 5


def test_ledger_digests_read_a_changed_file_again(tmp_path: Path, counted: list[Path]):
    led = Ledger(tmp_path / "ledger.json")
    p = invented(tmp_path, "a.d.zip", "first")
    before = led.digests([p])[str(p.resolve())]
    p.write_text("INVENTED second, same mtime would be a coincidence\n")
    st = p.stat()
    os.utime(p, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000))
    after = led.digests([p])[str(p.resolve())]
    assert len(counted) == 2
    assert after["md5"] != before["md5"]


def test_old_cache_entries_without_md5_are_read_again(tmp_path: Path, counted: list[Path]):
    led = Ledger(tmp_path / "ledger.json")
    p = invented(tmp_path, "a.d.zip", "raw")
    led.checksums([p])  # an entry from before MD5 was cached
    assert len(counted) == 1
    data = led._load()
    data["hash_cache"][str(p.resolve())].pop("md5")
    led._save(data)
    d = led.digests([p])[str(p.resolve())]
    assert len(counted) == 2
    assert d["md5"] == hashlib.md5(p.read_bytes()).hexdigest()


def test_verify_md5_records_sha256_and_uses_the_given_digests(tmp_path: Path):
    led = Ledger(tmp_path / "ledger.json")
    good = invented(tmp_path, "good.d.zip", "good")
    files = {"good.d.zip": good}
    sums = {"good.d.zip": hashlib.md5(good.read_bytes()).hexdigest()}
    r = verify_md5(files, sums, digests=led.digests)
    assert r["md5_verified"] == ["good.d.zip"]
    assert r["sha256"] == {"good.d.zip": hashlib.sha256(good.read_bytes()).hexdigest()}
    assert str(good.resolve()) in led._load()["hash_cache"]
    # without a ledger it still works, reading the files itself
    assert verify_md5(files, sums)["sha256"] == r["sha256"]
