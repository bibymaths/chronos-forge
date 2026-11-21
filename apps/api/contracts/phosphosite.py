"""Phosphosite key parsing for the phospho layer (spec section 4.4).

MSstatsPTM encodes sites in ``Protein`` as
``<accession>_<residue><position>[_<residue><position>...]`` with possibly
zero-padded positions. ``parse_site_key`` turns such a string into a canonical
``SiteKey`` or an explicit ``SiteRejection``; ambiguous input is never keyed.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

# Official UniProt accession regex, with optional isoform suffix.
UNIPROT_ACCESSION_RE = re.compile(
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})"
    r"(?:-([0-9]+))?"
)
_SITE_RE = re.compile(r"([A-Z])([0-9]+)")
_ALLOWED_RESIDUES = frozenset("STY")


@dataclass(frozen=True)
class SiteKey:
    accession: str
    isoform: str | None
    residues: tuple[str, ...]
    positions: tuple[int, ...]
    source_site_id: str

    @property
    def multiplicity(self) -> int:
        return len(self.positions)

    @property
    def feature_id(self) -> str:
        acc = self.accession if self.isoform is None else f"{self.accession}-{self.isoform}"
        sites = "_".join(f"{r}{p}" for r, p in zip(self.residues, self.positions))
        return f"{acc}_{sites}"


@dataclass(frozen=True)
class SiteRejection:
    source_site_id: str
    reason: str


def parse_site_key(source: str) -> SiteKey | SiteRejection:
    def reject(reason: str) -> SiteRejection:
        return SiteRejection(source_site_id=source, reason=reason)

    if ";" in source:
        return reject("multiple proteins in site identifier")
    tokens = source.split("_")
    acc_token, site_tokens = tokens[0], tokens[1:]
    if not site_tokens:
        return reject("no site in identifier")
    m = UNIPROT_ACCESSION_RE.fullmatch(acc_token)
    if m is None:
        return reject(f"malformed accession {acc_token!r}")
    isoform = m.group(2)
    accession = acc_token.split("-", 1)[0]

    sites: list[tuple[int, str]] = []
    for tok in site_tokens:
        sm = _SITE_RE.fullmatch(tok)
        if sm is None:
            return reject(f"invalid site position token {tok!r}")
        residue, pos = sm.group(1), int(sm.group(2))
        if residue not in _ALLOWED_RESIDUES:
            return reject(f"non-STY residue {residue!r}")
        if pos < 1:
            return reject(f"invalid position {pos} (must be >= 1)")
        sites.append((pos, residue))
    if len(set(sites)) != len(sites):
        return reject("duplicate site in identifier")
    if len({p for p, _ in sites}) != len(sites):
        return reject("duplicate position with different residues in identifier")
    sites.sort()
    return SiteKey(
        accession=accession,
        isoform=isoform,
        residues=tuple(r for _, r in sites),
        positions=tuple(p for p, _ in sites),
        source_site_id=source,
    )
