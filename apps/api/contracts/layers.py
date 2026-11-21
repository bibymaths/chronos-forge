"""Layer and study metadata (schema 2.0): constants, dataclasses, constructors."""

from __future__ import annotations

import re
from dataclasses import dataclass, fields
from typing import Any, Mapping, Sequence

LAYER_IDS = ("protein", "phospho", "rna")
LAYER_SCHEMA_VERSION = STUDY_SCHEMA_VERSION = "2.0"

LAYER_FIXED: dict[str, dict[str, str]] = {
    "protein": {
        "measurement_type": "protein_abundance",
        "assay": "proteomics",
        "feature_id_namespace": "uniprot_or_protein_group",
    },
    "phospho": {
        "measurement_type": "phosphosite_abundance",
        "assay": "phosphoproteomics",
        "feature_id_namespace": "site_key_v1",
    },
    "rna": {
        "measurement_type": "gene_expression",
        "assay": "rnaseq",
        "feature_id_namespace": "ensembl_gene",
    },
}

TIME_UNITS = ("minutes", "hours", "days", "unknown")
EXECUTION_MODES = ("synthetic", "real")
VALIDATION_STATES = ("not_validated", "validated")
INTEGRATION_STATUSES = ("not_assessed", "compatible", "partially_compatible", "incompatible")
PHOSPHO_ESTIMANDS = ("site_abundance_unadjusted", "site_abundance_protein_adjusted")
LFC_SHRINKAGE = ("none", "apeglm", "ashr", "normal", "unknown")

BASELINE_POLICY = {"logFC": "derived_zero", "padj": "not_tested_placeholder_one", "inserted_by": "etl"}
MISSING_DATA_POLICY = {"logFC": "NaN = not estimated", "padj": "NaN = not tested or filtered"}
CONTRAST_POLICY = {"log_base": 2, "direction": "numerator_vs_denominator"}
FEATURE_METADATA_FILE = "feature_metadata.tsv"

_COMMON_MD = ("feature_id", "source_id", "id_namespace", "mapping_status", "provenance")
FEATURE_MD_COLUMNS: dict[str, tuple[str, ...]] = {
    "protein": _COMMON_MD + ("protein_ids", "is_protein_group", "gene_names"),
    "phospho": _COMMON_MD
    + (
        "protein_accession", "isoform", "residues", "positions", "multiplicity",
        "localization_prob", "localization_class", "source_site_id", "global_protein", "organism",
    ),
    "rna": _COMMON_MD
    + ("ensembl_gene_id", "gene_symbol", "uniprot_crosswalk", "crosswalk_status", "shared_uniprot"),
}

# phospho: sites are MaxQuant best-localization assignments as reported by MSstatsPTM;
# no localization-probability filter is applied anywhere in this pipeline.
MAPPING_STATUS = {
    "protein": ("unique", "protein_group"),
    "phospho": ("site_assigned_unfiltered_localization",),
    "rna": ("primary_id",),
}

# Sample enrichment of the MS acquisition a protein/phospho layer was quantified from
# (recorded as provenance["sample_enrichment"]). A protein roll-up of phospho-enriched
# evidence is not global protein abundance, so real protein layers require "none".
SAMPLE_ENRICHMENTS = ("none", "phospho", "unknown")

# Ensembl gene ID, optionally versioned (ENSG00000100906 / ENSG00000100906.12).
ENSEMBL_GENE_ID_RE = re.compile(r"^ENS[A-Z]*G\d{11}(\.\d+)?$")


class ContractError(ValueError):
    """Raised when a layer/study violates the contract; carries every problem found."""

    def __init__(self, message: str, problems: Sequence[str] | None = None):
        super().__init__(message)
        self.problems: list[str] = list(problems) if problems is not None else [message]


def _check_keys(cls_name: str, d: Mapping[str, Any], expected: Sequence[str]) -> None:
    missing = sorted(set(expected) - set(d))
    unknown = sorted(set(d) - set(expected))
    problems = [f"missing key: {k}" for k in missing] + [f"unknown key: {k}" for k in unknown]
    if problems:
        raise ContractError(f"{cls_name}: " + "; ".join(problems), problems)


@dataclass(frozen=True)
class LayerMeta:
    schema_version: str
    layer_id: str
    measurement_type: str
    assay: str
    feature_id_namespace: str
    organism: str
    time_unit: str
    timepoints: tuple
    time_values: tuple
    source_contrast_labels: dict
    baseline: dict
    contrast: dict
    statistical_method: str
    estimand: str | None
    lfc_shrinkage: str | None
    missing_data: dict
    source_dataset: str
    execution_mode: str
    scientific_validation: str
    validation_record: str | None
    feature_metadata_file: str
    provenance: dict

    def to_dict(self) -> dict:
        d = {f.name: getattr(self, f.name) for f in fields(self)}
        d["timepoints"] = list(self.timepoints)
        d["time_values"] = list(self.time_values)
        for k in ("source_contrast_labels", "baseline", "contrast", "missing_data", "provenance"):
            d[k] = dict(d[k])
        return d

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "LayerMeta":
        _check_keys("LayerMeta", d, [f.name for f in fields(cls)])
        kw = dict(d)
        kw["timepoints"] = tuple(kw["timepoints"])
        kw["time_values"] = tuple(kw["time_values"])
        for k in ("source_contrast_labels", "baseline", "contrast", "missing_data", "provenance"):
            kw[k] = dict(kw[k])
        return cls(**kw)


def new_layer_meta(
    layer_id: str,
    *,
    organism: str,
    time_unit: str,
    timepoints: Sequence[str],
    time_values: Sequence[float | None],
    source_contrast_labels: Mapping[str, str | None],
    baseline_label: str,
    statistical_method: str,
    source_dataset: str,
    execution_mode: str,
    provenance: Mapping,
    estimand: str | None = None,
    lfc_shrinkage: str | None = None,
    scientific_validation: str = "not_validated",
    validation_record: str | None = None,
) -> LayerMeta:
    """Build a LayerMeta with the fixed per-layer fields and policies filled in (no validation)."""
    if layer_id not in LAYER_FIXED:
        raise ContractError(f"unknown layer_id: {layer_id!r}")
    return LayerMeta(
        schema_version=LAYER_SCHEMA_VERSION,
        layer_id=layer_id,
        **LAYER_FIXED[layer_id],
        organism=organism,
        time_unit=time_unit,
        timepoints=tuple(timepoints),
        time_values=tuple(time_values),
        source_contrast_labels=dict(source_contrast_labels),
        baseline={"label": baseline_label, **BASELINE_POLICY},
        contrast=dict(CONTRAST_POLICY),
        statistical_method=statistical_method,
        estimand=estimand,
        lfc_shrinkage=lfc_shrinkage,
        missing_data=dict(MISSING_DATA_POLICY),
        source_dataset=source_dataset,
        execution_mode=execution_mode,
        scientific_validation=scientific_validation,
        validation_record=validation_record,
        feature_metadata_file=FEATURE_METADATA_FILE,
        provenance=dict(provenance),
    )


@dataclass(frozen=True)
class StudyMeta:
    schema_version: str
    study_id: str
    created: str
    layers: dict
    integration: dict
    combined: dict | None

    def to_dict(self) -> dict:
        return {
            "schema_version": self.schema_version,
            "study_id": self.study_id,
            "created": self.created,
            "layers": {k: dict(v) for k, v in self.layers.items()},
            "integration": {**self.integration, "evidence": list(self.integration.get("evidence", []))},
            "combined": None if self.combined is None else dict(self.combined),
        }

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "StudyMeta":
        _check_keys("StudyMeta", d, [f.name for f in fields(cls)])
        return cls(
            schema_version=d["schema_version"],
            study_id=d["study_id"],
            created=d["created"],
            layers={k: dict(v) for k, v in d["layers"].items()},
            integration=dict(d["integration"]),
            combined=None if d["combined"] is None else dict(d["combined"]),
        )
