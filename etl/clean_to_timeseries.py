#!/usr/bin/env python3
"""
Converts MSstats or DESeq2 long-format CSV to wide time series matrix.
Outputs two CSVs per run: logFC_matrix.csv and padj_matrix.csv.

Legacy. What this produces is not raw data: each column is a group
comparison, so biological replicates have already been collapsed by MSstats or
DESeq2, and the baseline column (logFC 0, padj 1) is inserted by this script,
not measured. ptmcurve and PhosKinTime need per-replicate observations; the
chronosforge package hands those over instead (see docs/DESIGN.md).
"""
import argparse
import subprocess
import sys
import warnings
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from apps.api.contracts.bundle import LayerBundle, sha256_file, write_bundle  # noqa: E402
from apps.api.contracts.feature_md import protein_feature_md  # noqa: E402
from apps.api.contracts.layers import (  # noqa: E402
    ENSEMBL_GENE_ID_RE, FEATURE_MD_COLUMNS, SAMPLE_ENRICHMENTS, new_layer_meta,
)
from apps.api.contracts.phosphosite import SiteKey, SiteRejection, parse_site_key  # noqa: E402
from apps.api.contracts.timepoints import (  # noqa: E402,F401
    contrast_sides, order_timepoints, parse_time_value, split_condition,
)
from apps.api.contracts.validate import require_valid, validate_layer  # noqa: E402

REQUIRED_MS_COLS  = {"ProteinName", "Label", "logFC", "adj.pvalue"}
REQUIRED_RNA_COLS = {"gene_id", "log2FoldChange", "padj"}
REQUIRED_PTM_COLS = {"Protein", "Label", "log2FC", "adj.pvalue"}
PTM_ESTIMANDS = {
    "unadjusted": ("site_abundance_unadjusted", "MSstatsPTM::groupComparisonPTM PTM.Model"),
    "protein_adjusted": ("site_abundance_protein_adjusted",
                         "MSstatsPTM::groupComparisonPTM ADJUSTED.Model"),
}

def load_crosswalk(path) -> pd.DataFrame:
    """Ensembl gene -> UniProt/symbol crosswalk, used as metadata only (never as primary id)."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = {"ensembl_gene_id", "uniprot_id", "gene_symbol"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in idmap: {missing}")
    genes_per_uniprot = df[df["uniprot_id"] != ""].groupby("uniprot_id")["ensembl_gene_id"].nunique()
    shared = set(genes_per_uniprot[genes_per_uniprot > 1].index)
    rows = {}
    for gene, g in df.groupby("ensembl_gene_id", sort=False):
        unis = sorted({u for u in g["uniprot_id"] if u})
        syms = list(dict.fromkeys(x for x in g["gene_symbol"] if x))
        rows[gene] = {
            "gene_symbol": ";".join(syms),
            "uniprot_crosswalk": ";".join(unis),
            "crosswalk_status": "unique" if len(unis) <= 1 else "multiple",
            "shared_uniprot": "true" if any(u in shared for u in unis) else "false",
        }
    out = pd.DataFrame.from_dict(rows, orient="index",
                                 columns=["gene_symbol", "uniprot_crosswalk",
                                          "crosswalk_status", "shared_uniprot"])
    out.index.name = "ensembl_gene_id"
    return out

DEFAULT_SYNTHETIC_ORGANISM = "Homo sapiens"


def resolve_organism(organism: str | None, execution_mode: str) -> str:
    """Synthetic runs default to Homo sapiens; real runs must state the organism."""
    if organism is not None and organism.strip():
        return organism
    if execution_mode == "real":
        raise ValueError("organism is required when execution_mode='real' (no default; pass --organism)")
    return DEFAULT_SYNTHETIC_ORGANISM


def check_sample_enrichment(value: str) -> str:
    if value not in SAMPLE_ENRICHMENTS:
        raise ValueError(f"sample_enrichment must be one of {SAMPLE_ENRICHMENTS}, got {value!r}")
    return value


def parse_timepoint(label, baseline="T0"):
    # "TNF_T60 vs TNF_T0" → "T60"
    # "T60_vs_T0" → "T60"
    for sep in [" vs ", "_vs_", "-"]:
        if sep in label:
            return label.split(sep)[0].strip().split("_")[-1]
    return label.strip()

def _git_commit() -> str:
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT,
                           capture_output=True, text=True)
        out = r.stdout.strip()
        return out if r.returncode == 0 and out else "unknown"
    except Exception:
        return "unknown"


def check_contrasts(rows: pd.DataFrame, baseline: str) -> None:
    """Reject rows whose contrast cannot be a <timepoint> vs <baseline> comparison.

    ``rows`` has ``timepoint`` and ``source_label`` columns. Raises ValueError for a
    measured contrast at the baseline timepoint, a label without a contrast separator
    (its reference cannot be checked), a reference other than ``baseline``, or numerator
    and denominator condition prefixes that differ.
    """
    at_base = rows["timepoint"].astype(str) == baseline
    if at_base.any():
        labels = list(dict.fromkeys(rows.loc[at_base, "source_label"].astype(str)))
        raise ValueError(f"measured contrast at baseline timepoint {baseline!r}: source labels {labels}; "
                         "the baseline column is a derived placeholder and cannot hold a measured contrast")
    for lab in dict.fromkeys(rows["source_label"].astype(str)):
        sides = contrast_sides(lab)
        if sides is None:
            raise ValueError(f"contrast label {lab!r} has no contrast separator (' vs ', '_vs_', '-'); "
                             f"its reference cannot be checked against baseline {baseline!r}")
        (num_cond, _), (den_cond, den_tp) = split_condition(sides[0]), split_condition(sides[1])
        if den_tp != baseline:
            raise ValueError(f"contrast reference {den_tp!r} in label {lab!r} does not match "
                             f"baseline {baseline!r}")
        if num_cond is not None and den_cond is not None and num_cond != den_cond:
            raise ValueError(f"contrast compares different conditions in label {lab!r}: "
                             f"{num_cond!r} vs {den_cond!r}")


def dropped_timepoints(before: pd.Series, after: pd.Series) -> list[str]:
    """Timepoints present in the input whose rows were all excluded/rejected (input order)."""
    kept = set(after.astype(str))
    return [t for t in dict.fromkeys(before.astype(str)) if t not in kept]


def long_to_bundle(long: pd.DataFrame, feature_md: pd.DataFrame, *, layer_id: str,
                   baseline: str, default_unit: str, meta_kwargs: dict) -> LayerBundle:
    """Pivot long (feature_id, timepoint, logFC, padj, source_label) rows into a validated bundle.

    Never aggregates: a duplicate (feature_id, timepoint) is an error. NaN stays NaN.
    An empty input, or any row at the baseline timepoint, is an error.
    """
    if long.empty:
        raise ValueError(f"{layer_id} layer: no rows survive exclusion/rejection; "
                         "refusing to build an empty layer")
    check_contrasts(long, baseline)
    dup = long.duplicated(["feature_id", "timepoint"], keep=False)
    if dup.any():
        ex = long.loc[dup, ["feature_id", "timepoint"]].drop_duplicates().head(5).values.tolist()
        raise ValueError(f"Duplicate (feature_id, timepoint) rows, e.g. {ex}; refusing to aggregate")
    tps, values, unit = order_timepoints(long["timepoint"].unique(), baseline, default_unit)
    labels: dict[str, str | None] = {baseline: None}
    for tp in tps[1:]:
        uniq = list(dict.fromkeys(long.loc[long["timepoint"] == tp, "source_label"].astype(str)))
        if len(uniq) > 1:
            raise ValueError(f"conflicting contrast labels for timepoint {tp}: {uniq}")
        labels[tp] = uniq[0]
    ids = list(feature_md.index)
    lfc = long.pivot(index="feature_id", columns="timepoint", values="logFC").reindex(ids)
    padj = long.pivot(index="feature_id", columns="timepoint", values="padj").reindex(ids)
    lfc[baseline] = 0.0
    padj[baseline] = 1.0
    lfc = lfc[tps].astype(float)
    padj = padj[tps].astype(float)
    lfc.columns = [f"logFC_{c}" for c in tps]
    padj.columns = [f"padj_{c}" for c in tps]
    lfc.index.name = padj.index.name = "feature_id"
    meta = new_layer_meta(layer_id, time_unit=unit, timepoints=tps, time_values=values,
                          source_contrast_labels=labels, baseline_label=baseline, **meta_kwargs)
    require_valid(validate_layer(meta, lfc, padj, feature_md), f"{layer_id} layer")
    return LayerBundle(meta, lfc, padj, feature_md)


def ms_to_matrix(csv_path, idmap_path=None, baseline="T0", out_prefix=None, study_type="protein",
                 *, organism=None, time_unit="unknown", source_dataset="SYNTHETIC",
                 execution_mode="synthetic", sample_enrichment="unknown") -> LayerBundle:
    """MSstats protein-level output -> protein layer bundle.

    ``sample_enrichment`` describes the MS acquisition (none|phospho|unknown); real
    protein layers require ``none`` (a roll-up of phospho-enriched evidence is not
    global protein abundance).
    """
    organism = resolve_organism(organism, execution_mode)
    check_sample_enrichment(sample_enrichment)
    if study_type != "protein":
        raise ValueError("protein-level MSstats output cannot be a phospho layer "
                         f"(study_type={study_type!r}); site-level quantification is a separate route")
    if idmap_path is not None:
        warnings.warn("idmap is ignored for the protein layer (MSstats ProteinName is the primary id)",
                      UserWarning, stacklevel=2)
    df = pd.read_csv(csv_path)
    missing = REQUIRED_MS_COLS - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in MS CSV: {missing}")
    df = df.copy()
    df["timepoint"] = df["Label"].astype(str).apply(lambda x: parse_timepoint(x, baseline))
    check_contrasts(df.assign(source_label=df["Label"].astype(str)), baseline)
    all_tps = df["timepoint"]
    excluded = 0
    if "issue" in df.columns:
        keep = df["issue"].isna() | (df["issue"] == "")
        excluded = int((~keep).sum())
        df = df[keep]  # drop failed models
    if df.empty:
        raise ValueError(f"no rows survive for the protein layer: all {excluded} rows have a "
                         "model issue; refusing to build an empty layer")
    long = pd.DataFrame({
        "feature_id": df["ProteinName"].astype(str),
        "timepoint": df["timepoint"],
        "logFC": df["logFC"].astype(float),
        "padj": df["adj.pvalue"].astype(float),
        "source_label": df["Label"].astype(str),
    }).reset_index(drop=True)
    ids = list(dict.fromkeys(long["feature_id"]))
    base = Path(csv_path).name
    md = protein_feature_md(ids, f"msstats:{base}")
    bundle = long_to_bundle(
        long, md, layer_id="protein", baseline=baseline, default_unit=time_unit,
        meta_kwargs=dict(
            organism=organism, statistical_method="MSstats::groupComparison",
            source_dataset=source_dataset, execution_mode=execution_mode,
            provenance={"generator": "etl/clean_to_timeseries.py", "git_commit": _git_commit(),
                        "inputs": {base: sha256_file(Path(csv_path))},
                        "excluded_model_issues": excluded,
                        "dropped_timepoints": dropped_timepoints(all_tps, df["timepoint"]),
                        "sample_enrichment": sample_enrichment}))
    if out_prefix is not None:
        write_bundle(bundle, Path(out_prefix))
    return bundle

def rna_to_matrix(contrast_dir, idmap_path, baseline, out_prefix=None, *,
                  organism=None, time_unit="unknown", source_dataset="SYNTHETIC",
                  execution_mode="synthetic", lfc_shrinkage="unknown") -> LayerBundle:
    """DESeq2 contrast results -> RNA layer bundle. Ensembl gene IDs stay the primary feature_id.

    A versioned Ensembl ID (ENSG….N) is kept verbatim as feature_id; only the crosswalk
    lookup strips the ``.N`` version suffix.
    """
    organism = resolve_organism(organism, execution_mode)
    tsv_files = sorted(Path(contrast_dir).glob("*.deseq2.results.tsv"))
    if not tsv_files:
        raise ValueError(f"No *.deseq2.results.tsv files found in {contrast_dir}")
    xw = load_crosswalk(idmap_path)
    frames, inputs, first_file = [], {}, {}
    for f in tsv_files:
        tmp = pd.read_csv(f, sep="\t")  # default NA parsing: padj "NA" stays NaN
        missing = REQUIRED_RNA_COLS - set(tmp.columns)
        if missing:
            raise ValueError(f"Missing columns in {f}: {missing}")
        label = f.name[: -len(".deseq2.results.tsv")]
        inputs[f.name] = sha256_file(f)
        genes = tmp["gene_id"].astype(str)
        for g in genes:
            first_file.setdefault(g, f.name)
        frames.append(pd.DataFrame({
            "feature_id": genes,
            "timepoint": parse_timepoint(label, baseline),
            "logFC": tmp["log2FoldChange"].astype(float),
            "padj": tmp["padj"].astype(float),
            "source_label": label,
        }))
    long = pd.concat(frames, ignore_index=True)
    ids = list(dict.fromkeys(long["feature_id"]))
    versioned = [i for i in ids if ENSEMBL_GENE_ID_RE.match(i) and "." in i]
    x = xw.reindex([i.rsplit(".", 1)[0] if i in versioned else i for i in ids])
    x.index = pd.Index(ids)
    known = x["crosswalk_status"].notna()
    md = pd.DataFrame({
        "source_id": ids,
        "id_namespace": "ensembl_gene",
        "mapping_status": "primary_id",
        "provenance": [f"deseq2:{first_file[i]}" for i in ids],
        "ensembl_gene_id": ids,
        "gene_symbol": x["gene_symbol"].where(known, "").fillna("").tolist(),
        "uniprot_crosswalk": x["uniprot_crosswalk"].where(known, "").fillna("").tolist(),
        "crosswalk_status": x["crosswalk_status"].where(known, "none").tolist(),
        "shared_uniprot": x["shared_uniprot"].where(known, "false").tolist(),
    }, index=pd.Index(ids, name="feature_id"))
    md = md[list(FEATURE_MD_COLUMNS["rna"][1:])]
    inputs["crosswalk:" + Path(idmap_path).name] = sha256_file(Path(idmap_path))
    bundle = long_to_bundle(
        long, md, layer_id="rna", baseline=baseline, default_unit=time_unit,
        meta_kwargs=dict(
            organism=organism, statistical_method="DESeq2 (nf-core/differentialabundance)",
            source_dataset=source_dataset, execution_mode=execution_mode,
            lfc_shrinkage=lfc_shrinkage,
            provenance={"generator": "etl/clean_to_timeseries.py", "git_commit": _git_commit(),
                        "inputs": inputs, "versioned_gene_ids": len(versioned)}))
    if out_prefix is not None:
        write_bundle(bundle, Path(out_prefix))
    return bundle

def phospho_site_to_matrix(csv_path, baseline="T0", out_prefix=None, *, estimand: str,
                           organism=None, time_unit="unknown", source_dataset="SYNTHETIC",
                           execution_mode="synthetic", sample_enrichment="unknown") -> LayerBundle:
    """MSstatsPTM groupComparisonPTM output -> phospho (site-level) layer bundle.

    Software contract only: the layer is always scientific_validation="not_validated".
    Unparseable/ambiguous site strings are rejected (never keyed) and reported.
    Sites are MaxQuant best-localization assignments; no localization-probability
    filter is applied (mapping_status "site_assigned_unfiltered_localization").
    """
    organism = resolve_organism(organism, execution_mode)
    check_sample_enrichment(sample_enrichment)
    if estimand not in PTM_ESTIMANDS:
        raise ValueError(f"unknown estimand {estimand!r}; expected one of {sorted(PTM_ESTIMANDS)}")
    layer_estimand, method = PTM_ESTIMANDS[estimand]
    df = pd.read_csv(csv_path, dtype={"Protein": str}, keep_default_na=True)
    missing = REQUIRED_PTM_COLS - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in MSstatsPTM CSV: {sorted(missing)} "
                         "(protein-level MSstats output is not site-level evidence)")
    if estimand == "unadjusted":
        if "Adjusted" in df.columns:
            raise ValueError("input has an 'Adjusted' column (ADJUSTED.Model output); "
                             "use estimand='protein_adjusted' for ADJUSTED.Model tables")
    else:
        need = {"GlobalProtein", "Adjusted"} - set(df.columns)
        if need:
            raise ValueError(f"estimand 'protein_adjusted' requires columns {sorted(need)} "
                             "from ADJUSTED.Model output")
    df = df.copy().reset_index(drop=True)
    df["timepoint"] = df["Label"].astype(str).apply(lambda x: parse_timepoint(x, baseline))
    check_contrasts(df.assign(source_label=df["Label"].astype(str)), baseline)
    all_tps = df["timepoint"]
    excluded = 0
    if "issue" in df.columns:
        keep = df["issue"].isna() | (df["issue"] == "")
        excluded = int((~keep).sum())
        df = df[keep].reset_index(drop=True)

    def _is_adjusted(v) -> bool:
        return (isinstance(v, (bool, np.bool_)) and bool(v)) or (isinstance(v, str) and v.strip().lower() == "true")

    rejected: dict[int, str] = {}  # input row -> reason (one rejected-file row per input row)
    keys: dict[int, SiteKey] = {}
    for i, src in enumerate(df["Protein"].astype(str)):
        r = parse_site_key(src)
        if isinstance(r, SiteRejection):
            rejected[i] = r.reason
        elif estimand == "protein_adjusted" and not _is_adjusted(df.at[i, "Adjusted"]):
            rejected[i] = "not protein-adjusted"
        else:
            keys[i] = r
    sources: dict[str, set[str]] = {}
    for k in keys.values():
        sources.setdefault(k.feature_id, set()).add(k.source_site_id)
    for i in [i for i, k in keys.items() if len(sources[k.feature_id]) > 1]:
        rejected[i] = "multiple source ids for canonical key"  # never merged
        del keys[i]
    rej = pd.DataFrame({"source_site_id": [df.at[i, "Protein"] for i in sorted(rejected)],
                        "Label": [df.at[i, "Label"] for i in sorted(rejected)],
                        "reason": [rejected[i] for i in sorted(rejected)]},
                       columns=["source_site_id", "Label", "reason"])
    keep_rows = sorted(keys)
    if not keep_rows:
        raise ValueError(f"no rows survive for the phospho layer: {len(rejected)} rejected "
                         f"({sorted(set(rejected.values()))}), {excluded} excluded (model issues); "
                         "refusing to build an empty layer")
    df = df.loc[keep_rows].reset_index(drop=True)
    sk = [keys[i] for i in keep_rows]
    base = Path(csv_path).name
    long = pd.DataFrame({
        "feature_id": [k.feature_id for k in sk],
        "timepoint": df["timepoint"],
        "logFC": df["log2FC"].astype(float),
        "padj": df["adj.pvalue"].astype(float),
        "source_label": df["Label"].astype(str),
    })
    first: dict[str, int] = {}
    for n, k in enumerate(sk):
        first.setdefault(k.feature_id, n)
    gp = (df["GlobalProtein"].fillna("").astype(str).tolist()
          if "GlobalProtein" in df.columns else [""] * len(df))
    rows = []
    for fid, n in first.items():
        k = sk[n]
        rows.append({
            "feature_id": fid, "source_id": k.source_site_id, "id_namespace": "site_key_v1",
            "mapping_status": "site_assigned_unfiltered_localization", "provenance": f"msstatsptm:{base}",
            "protein_accession": k.accession, "isoform": k.isoform or "",
            "residues": ";".join(k.residues), "positions": ";".join(str(p) for p in k.positions),
            "multiplicity": str(k.multiplicity), "localization_prob": "",
            "localization_class": "not_reported_by_source", "source_site_id": k.source_site_id,
            "global_protein": gp[n], "organism": organism,
        })
    md = pd.DataFrame(rows, columns=list(FEATURE_MD_COLUMNS["phospho"]))
    md = md.set_index("feature_id")
    md.index = md.index.astype(str)
    bundle = long_to_bundle(
        long, md, layer_id="phospho", baseline=baseline, default_unit=time_unit,
        meta_kwargs=dict(
            organism=organism, statistical_method=method, estimand=layer_estimand,
            source_dataset=source_dataset, execution_mode=execution_mode,
            scientific_validation="not_validated",
            provenance={"generator": "etl/clean_to_timeseries.py", "git_commit": _git_commit(),
                        "inputs": {base: sha256_file(Path(csv_path))},
                        "excluded_model_issues": excluded,
                        "rejected_rows": len(rej),
                        "rejected_features": int(rej["source_site_id"].nunique()),
                        "dropped_timepoints": dropped_timepoints(all_tps, df["timepoint"]),
                        "sample_enrichment": sample_enrichment}))
    if out_prefix is not None:
        write_bundle(bundle, Path(out_prefix))
        rej.to_csv(f"{out_prefix}_rejected_features.tsv", sep="\t", index=False)
    return bundle

def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["ms", "rna", "phospho_site"], required=True,
                   help="phospho_site: MSstatsPTM groupComparisonPTM output (requires --estimand)")
    p.add_argument("--input",    required=True)
    p.add_argument("--idmap",    default=None)
    p.add_argument("--baseline", default="T0")
    p.add_argument("--out_prefix", required=True)
    p.add_argument("--study_type", default="protein", choices=["protein", "phospho"],
                   help="MS only; 'phospho' is rejected for protein-level MSstats output")
    p.add_argument("--organism", default=None,
                   help=f"required with --execution-mode real; synthetic default {DEFAULT_SYNTHETIC_ORGANISM!r}")
    p.add_argument("--time-unit", dest="time_unit", default="unknown",
                   choices=["minutes", "hours", "days", "unknown"])
    p.add_argument("--source-dataset", dest="source_dataset", default="SYNTHETIC")
    p.add_argument("--execution-mode", dest="execution_mode", default="synthetic",
                   choices=["synthetic", "real"])
    p.add_argument("--estimand", choices=["unadjusted", "protein_adjusted"], default=None,
                   help="required for --mode phospho_site")
    p.add_argument("--lfc-shrinkage", dest="lfc_shrinkage", default="unknown",
                   help="RNA only: none|apeglm|ashr|normal|unknown")
    p.add_argument("--sample-enrichment", dest="sample_enrichment", default="unknown",
                   choices=list(SAMPLE_ENRICHMENTS),
                   help="ms/phospho_site only: enrichment of the MS acquisition (default unknown); "
                        "real protein layers require 'none'")
    args = p.parse_args(argv)
    if args.execution_mode == "real" and not (args.organism or "").strip():
        p.error("--organism is required with --execution-mode real (no default)")
    if args.mode == "rna" and args.idmap is None:
        p.error("--idmap is required for --mode rna")
    if args.mode == "phospho_site" and args.estimand is None:
        p.error("--estimand is required for --mode phospho_site")
    if args.mode == "phospho_site":
        phospho_site_to_matrix(args.input, args.baseline, args.out_prefix, estimand=args.estimand,
                               organism=args.organism, time_unit=args.time_unit,
                               source_dataset=args.source_dataset,
                               execution_mode=args.execution_mode,
                               sample_enrichment=args.sample_enrichment)
    elif args.mode == "ms":
        ms_to_matrix(args.input, args.idmap, args.baseline, args.out_prefix, args.study_type,
                     organism=args.organism, time_unit=args.time_unit,
                     source_dataset=args.source_dataset, execution_mode=args.execution_mode,
                     sample_enrichment=args.sample_enrichment)
    else:
        rna_to_matrix(args.input, args.idmap, args.baseline, args.out_prefix,
                      organism=args.organism, time_unit=args.time_unit,
                      source_dataset=args.source_dataset, execution_mode=args.execution_mode,
                      lfc_shrinkage=args.lfc_shrinkage)
    print(f"Done. Written: {args.out_prefix}_logFC_matrix.csv")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as exc:  # ContractError is a ValueError
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)
