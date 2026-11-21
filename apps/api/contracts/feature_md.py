"""Shared feature-metadata construction for the protein layer."""

from __future__ import annotations

from typing import Sequence

import pandas as pd

from .layers import FEATURE_MD_COLUMNS


def protein_feature_md(ids: Sequence[str], provenance: str) -> pd.DataFrame:
    """Protein feature metadata keyed by the source protein / protein-group ID.

    A ';' in the ID marks a protein group (kept intact, never split or collapsed).
    gene_names is left empty: no gene mapping is evidenced by the source.
    """
    ids = list(ids)
    md = pd.DataFrame({
        "source_id": ids,
        "id_namespace": "uniprot_or_protein_group",
        "mapping_status": ["protein_group" if ";" in i else "unique" for i in ids],
        "provenance": provenance,
        "protein_ids": ids,
        "is_protein_group": ["true" if ";" in i else "false" for i in ids],
        "gene_names": "",
    }, index=pd.Index(ids, name="feature_id"))
    return md[list(FEATURE_MD_COLUMNS["protein"][1:])]
