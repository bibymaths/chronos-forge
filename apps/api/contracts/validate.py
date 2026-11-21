"""Contract validators. They collect problem strings; only require_valid raises."""

from __future__ import annotations

import math
from typing import Mapping

import numpy as np
import pandas as pd

from .layers import (
    BASELINE_POLICY, CONTRAST_POLICY, ENSEMBL_GENE_ID_RE, EXECUTION_MODES, FEATURE_MD_COLUMNS, FEATURE_METADATA_FILE,
    INTEGRATION_STATUSES, LAYER_FIXED, LAYER_IDS, LAYER_SCHEMA_VERSION, LFC_SHRINKAGE,
    MAPPING_STATUS, MISSING_DATA_POLICY, PHOSPHO_ESTIMANDS, STUDY_SCHEMA_VERSION, TIME_UNITS,
    VALIDATION_STATES, ContractError, LayerMeta, StudyMeta,
)
from .phosphosite import SiteRejection, parse_site_key


def require_valid(problems: list[str], context: str) -> None:
    if problems:
        raise ContractError(f"{context}: " + "; ".join(problems), problems)


def _is_placeholder(value: object) -> bool:
    return isinstance(value, str) and (
        value == "NOT_ESTABLISHED"
        or value.startswith(("REQUIRED_", "LEGACY_V1"))
        or value.strip().upper() == "SYNTHETIC"
    )


def validate_layer_meta(meta: LayerMeta) -> list[str]:
    p: list[str] = []
    if meta.schema_version != LAYER_SCHEMA_VERSION:
        p.append(f"schema_version must be {LAYER_SCHEMA_VERSION!r}, got {meta.schema_version!r}")
    fixed = LAYER_FIXED.get(meta.layer_id)
    if fixed is None:
        p.append(f"layer_id must be one of {LAYER_IDS}, got {meta.layer_id!r}")
    else:
        for k, v in fixed.items():
            if getattr(meta, k) != v:
                p.append(f"{k} must be {v!r} for layer {meta.layer_id}, got {getattr(meta, k)!r}")
    if meta.time_unit not in TIME_UNITS:
        p.append(f"time_unit must be one of {TIME_UNITS}, got {meta.time_unit!r}")
    if meta.execution_mode not in EXECUTION_MODES:
        p.append(f"execution_mode must be one of {EXECUTION_MODES}, got {meta.execution_mode!r}")
    if meta.scientific_validation not in VALIDATION_STATES:
        p.append(f"scientific_validation must be one of {VALIDATION_STATES}, got {meta.scientific_validation!r}")

    tps = list(meta.timepoints)
    if not tps:
        p.append("timepoints must be non-empty")
    elif len(tps) < 2:
        p.append("layer has no non-baseline timepoint (baseline-only layers carry no measurement)")
    if len(set(tps)) != len(tps):
        p.append("timepoints must be unique")
    if len(meta.time_values) != len(tps):
        p.append("time_values length must equal timepoints length")
    for v in meta.time_values:
        if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v)):
            p.append(f"time_values must be finite numbers or null, got {v!r}")
            break
    base_label = meta.baseline.get("label")
    if tps and base_label != tps[0]:
        p.append(f"baseline label {base_label!r} must be the first timepoint {tps[0]!r}")
    if {k: v for k, v in meta.baseline.items() if k != "label"} != BASELINE_POLICY:
        p.append(f"baseline must declare {BASELINE_POLICY} (derived placeholder), got {meta.baseline}")
    if set(meta.source_contrast_labels) != set(tps):
        p.append("source_contrast_labels keys must equal timepoints")
    elif tps and meta.source_contrast_labels.get(tps[0]) is not None:
        p.append("source_contrast_labels for the baseline must be null")
    if meta.contrast != CONTRAST_POLICY:
        p.append(f"contrast must be {CONTRAST_POLICY}, got {meta.contrast}")
    if meta.missing_data != MISSING_DATA_POLICY:
        p.append(f"missing_data must be {MISSING_DATA_POLICY}, got {meta.missing_data}")
    if meta.feature_metadata_file != FEATURE_METADATA_FILE:
        p.append(f"feature_metadata_file must be {FEATURE_METADATA_FILE!r}")
    for k in ("generator", "git_commit", "inputs"):
        if k not in meta.provenance:
            p.append(f"provenance missing {k!r}")

    if meta.layer_id == "phospho":
        if meta.estimand not in PHOSPHO_ESTIMANDS:
            p.append(f"phospho layer requires estimand in {PHOSPHO_ESTIMANDS}, got {meta.estimand!r}")
        if meta.scientific_validation == "validated":
            p.append("phospho layers cannot be scientific_validation='validated' in this migration")
    elif meta.estimand is not None:
        p.append("estimand is only valid for the phospho layer")
    if meta.layer_id == "rna":
        if meta.lfc_shrinkage not in LFC_SHRINKAGE:
            p.append(f"rna layer requires lfc_shrinkage in {LFC_SHRINKAGE}, got {meta.lfc_shrinkage!r}")
    elif meta.lfc_shrinkage is not None:
        p.append("lfc_shrinkage is only valid for the rna layer")

    if meta.scientific_validation == "validated" and not (
        isinstance(meta.validation_record, str) and meta.validation_record.strip()
    ):
        p.append("scientific_validation='validated' requires a non-empty validation_record")
    if meta.scientific_validation == "validated" and meta.execution_mode != "real":
        p.append("scientific_validation='validated' requires execution_mode='real'")
    if meta.validation_record is not None and not (
        isinstance(meta.validation_record, str) and meta.validation_record.strip()
    ):
        p.append("validation_record must be null or a non-empty string")

    if meta.execution_mode == "real":
        for k in ("statistical_method", "source_dataset", "organism"):
            v = getattr(meta, k)
            if _is_placeholder(v) or not (isinstance(v, str) and v.strip()):
                p.append(f"real-mode layer has placeholder or empty {k}: {v!r}")
        if meta.time_unit == "unknown":
            p.append("real-mode layer has placeholder time_unit='unknown'")
        if meta.layer_id == "protein" and meta.provenance.get("sample_enrichment") != "none":
            p.append(
                "real-mode protein layer requires provenance sample_enrichment='none' (got "
                f"{meta.provenance.get('sample_enrichment')!r}): a protein roll-up of phospho-enriched "
                "or unknown-enrichment samples is not global protein abundance"
            )
    return p


def _check_numeric(df: pd.DataFrame, name: str, p: list[str]) -> bool:
    ok = True
    for c in df.columns:
        if not pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_bool_dtype(df[c]):
            p.append(f"{name} column {c} is not numeric")
            ok = False
    return ok


_SITE_KEY_FIELDS = ("protein_accession", "isoform", "residues", "positions", "multiplicity")


def _check_site_keys(feature_md: pd.DataFrame) -> list[str]:
    """Phospho: every feature_id is a canonical site key and feature metadata matches it."""
    bad_ids: list[str] = []
    mismatch: dict[str, list[str]] = {}
    has_fields = all(c in feature_md.columns for c in _SITE_KEY_FIELDS)
    for fid, row in zip(feature_md.index, feature_md.to_dict("records")):
        k = parse_site_key(str(fid))
        if isinstance(k, SiteRejection) or k.feature_id != fid:
            bad_ids.append(str(fid))
            continue
        if not has_fields:
            continue
        expect = {
            "protein_accession": k.accession, "isoform": k.isoform or "",
            "residues": ";".join(k.residues), "positions": ";".join(str(x) for x in k.positions),
            "multiplicity": str(k.multiplicity),
        }
        for c, v in expect.items():
            if row[c] != v:
                mismatch.setdefault(c, []).append(str(fid))
    p = []
    if bad_ids:
        p.append(f"phospho feature_id is not a canonical site key (parse_site_key round-trip): {bad_ids[:5]}")
    for c, ids in mismatch.items():
        p.append(f"phospho feature_metadata {c} does not match the parsed site key for {ids[:5]}")
    return p


def validate_layer(
    meta: LayerMeta, lfc: pd.DataFrame, padj: pd.DataFrame, feature_md: pd.DataFrame
) -> list[str]:
    p = validate_layer_meta(meta)
    tps = list(meta.timepoints)
    if len(lfc) == 0:
        p.append("layer has no features")

    if feature_md.index.name != "feature_id":
        p.append("feature_metadata index must be named 'feature_id'")
    for name, df in (("logFC", lfc), ("padj", padj), ("feature_metadata", feature_md)):
        dup = df.index[df.index.duplicated()].unique()
        if len(dup):
            p.append(f"duplicate feature_id in {name}: {list(dup)[:5]}")
        if df.index.isna().any() or any(str(i).strip() == "" for i in df.index):
            p.append(f"empty feature_id in {name}")
    if not lfc.index.equals(padj.index):
        p.append("logFC and padj index differ (values or order)")
    if not lfc.index.equals(feature_md.index):
        p.append("logFC and feature_metadata index differ (values or order)")

    if list(lfc.columns) != [f"logFC_{t}" for t in tps]:
        p.append(f"logFC columns {list(lfc.columns)} do not match meta timepoints {tps}")
    if list(padj.columns) != [f"padj_{t}" for t in tps]:
        p.append(f"padj columns {list(padj.columns)} do not match meta timepoints {tps}")

    lfc_ok = _check_numeric(lfc, "logFC", p)
    padj_ok = _check_numeric(padj, "padj", p)
    if lfc_ok:
        v = lfc.to_numpy(dtype=float)
        if np.isinf(v).any():
            p.append("logFC contains +/-inf (must be finite or NaN)")
    if padj_ok:
        v = padj.to_numpy(dtype=float)
        bad = np.isinf(v) | (v < 0) | (v > 1)
        if bad.any():
            p.append("padj must be finite in [0,1] or NaN; found out-of-range or inf values")

    label = meta.baseline.get("label")
    if lfc_ok and f"logFC_{label}" in lfc.columns:
        if not (lfc[f"logFC_{label}"].to_numpy(dtype=float) == 0.0).all():
            p.append(f"baseline logFC_{label} must be exactly 0 for every feature")
    elif f"logFC_{label}" not in lfc.columns:
        p.append(f"baseline column logFC_{label} missing")
    if padj_ok and f"padj_{label}" in padj.columns:
        if not (padj[f"padj_{label}"].to_numpy(dtype=float) == 1.0).all():
            p.append(f"baseline padj_{label} must be exactly 1 for every feature")
    elif f"padj_{label}" not in padj.columns:
        p.append(f"baseline column padj_{label} missing")

    cols = FEATURE_MD_COLUMNS.get(meta.layer_id)
    if cols is not None:
        want = [c for c in cols if c != "feature_id"]
        if list(feature_md.columns) != want:
            p.append(f"feature_metadata columns must be {want}, got {list(feature_md.columns)}")
        if not all(feature_md[c].map(lambda x: isinstance(x, str)).all() for c in feature_md.columns):
            p.append("feature_metadata values must all be strings")
        if "mapping_status" in feature_md.columns:
            allowed = MAPPING_STATUS[meta.layer_id]
            bad = sorted(set(feature_md["mapping_status"]) - set(allowed))
            if bad:
                p.append(f"mapping_status {bad} not allowed for {meta.layer_id}; allowed {allowed}")
    if meta.layer_id == "phospho":
        p.extend(_check_site_keys(feature_md))
    if meta.layer_id == "rna" and meta.execution_mode == "real":
        bad = [str(i) for i in lfc.index if not ENSEMBL_GENE_ID_RE.match(str(i))]
        if bad:
            p.append(f"real-mode rna feature_ids must be Ensembl gene IDs "
                     f"({ENSEMBL_GENE_ID_RE.pattern}), got e.g. {bad[:5]}")
    return p


def validate_study(study: StudyMeta, layer_metas: Mapping[str, LayerMeta]) -> list[str]:
    p: list[str] = []
    if study.schema_version != STUDY_SCHEMA_VERSION:
        p.append(f"schema_version must be {STUDY_SCHEMA_VERSION!r}, got {study.schema_version!r}")
    if not study.study_id:
        p.append("study_id must be non-empty")
    for k in study.layers:
        if k not in LAYER_IDS:
            p.append(f"unknown layer key {k!r} in study.layers")
    if set(study.layers) != set(layer_metas):
        p.append("study.layers keys must equal layer_metas keys")
    for k, m in layer_metas.items():
        if m.layer_id != k:
            p.append(f"layer_metas[{k!r}] has layer_id {m.layer_id!r}")

    status = study.integration.get("status")
    if status not in INTEGRATION_STATUSES:
        p.append(f"integration status must be one of {INTEGRATION_STATUSES}, got {status!r}")
    if status == "compatible":
        if not study.integration.get("evidence"):
            p.append("integration status 'compatible' requires non-empty evidence")
        for attr in ("organism", "time_unit", "execution_mode"):
            vals = {getattr(m, attr) for m in layer_metas.values()}
            if len(vals) > 1:
                p.append(f"integration status 'compatible' requires equal {attr} across layers, got {sorted(vals)}")
        unknown = sorted(k for k, m in layer_metas.items() if m.time_unit == "unknown")
        if unknown:
            p.append(f"integration status 'compatible' is forbidden with time_unit='unknown' (layers {unknown})")
        synthetic = sorted(k for k, m in layer_metas.items() if m.execution_mode == "synthetic")
        if synthetic:
            p.append(f"integration status 'compatible' is forbidden for synthetic layers {synthetic}")
    if study.combined is not None and study.combined.get("integrated") is not False:
        p.append("combined view must declare integrated=false")
    return p
