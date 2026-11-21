"""Shared builders for valid contract layers (used by contract and downstream tests)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from apps.api.contracts.layers import FEATURE_MD_COLUMNS, LayerMeta, new_layer_meta

_IDS = {
    "protein": ["P1", "P2;P3"],
    "phospho": ["P12345_S15", "Q9UHD8_T28"],
    "rna": ["ENSG00000000001", "ENSG00000000002"],
}


def _feature_md(layer_id: str, ids: list[str]) -> pd.DataFrame:
    rows = []
    for fid in ids:
        r = {c: "" for c in FEATURE_MD_COLUMNS[layer_id] if c != "feature_id"}
        r.update(source_id=fid, id_namespace="synthetic", provenance="synthetic")
        if layer_id == "protein":
            group = ";" in fid
            r.update(mapping_status="protein_group" if group else "unique", protein_ids=fid,
                     is_protein_group="true" if group else "false")
        elif layer_id == "phospho":
            acc, site = fid.split("_")
            r.update(mapping_status="site_assigned_unfiltered_localization", protein_accession=acc, residues=site[0],
                     positions=site[1:], multiplicity="1",
                     localization_class="not_reported_by_source", source_site_id=fid,
                     global_protein=acc, organism="Homo sapiens")
        else:
            r.update(mapping_status="primary_id", ensembl_gene_id=fid, crosswalk_status="none",
                     shared_uniprot="false")
        rows.append(r)
    return pd.DataFrame(rows, index=pd.Index(ids, name="feature_id"))


def good_layer(layer_id: str = "protein", **overrides) -> tuple[LayerMeta, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return a valid (meta, lfc, padj, feature_md); overrides replace new_layer_meta kwargs."""
    ids = _IDS[layer_id]
    kw = dict(
        organism="Homo sapiens", time_unit="minutes", timepoints=("T0", "T60"),
        time_values=(0.0, 60.0), source_contrast_labels={"T0": None, "T60": "T60_vs_T0"},
        baseline_label="T0", statistical_method="synthetic-test", source_dataset="synthetic_fixture",
        execution_mode="synthetic",
        provenance={"generator": "tests", "git_commit": "0" * 7, "inputs": {},
                    **({"sample_enrichment": "none"} if layer_id in ("protein", "phospho") else {})},
        estimand="site_abundance_unadjusted" if layer_id == "phospho" else None,
        lfc_shrinkage="none" if layer_id == "rna" else None,
    )
    kw.update(overrides)
    meta = new_layer_meta(layer_id, **kw)
    lfc = pd.DataFrame({"logFC_T0": [0.0, 0.0], "logFC_T60": [1.0, np.nan]}, index=pd.Index(ids))
    padj = pd.DataFrame({"padj_T0": [1.0, 1.0], "padj_T60": [0.01, np.nan]}, index=pd.Index(ids))
    return meta, lfc, padj, _feature_md(layer_id, ids)
