#!/usr/bin/env python3
"""
Converts MSstats or DESeq2 long-format CSV to wide time series matrix.
Outputs two CSVs per run: logFC_matrix.csv and padj_matrix.csv.
"""
import argparse
import subprocess
import sys
import warnings
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pandas as pd  # noqa: E402

from apps.api.contracts.bundle import LayerBundle, sha256_file, write_bundle  # noqa: E402
from apps.api.contracts.layers import FEATURE_MD_COLUMNS, new_layer_meta  # noqa: E402
from apps.api.contracts.timepoints import order_timepoints, parse_contrast_label, parse_time_value  # noqa: E402,F401
from apps.api.contracts.validate import require_valid, validate_layer  # noqa: E402

REQUIRED_MS_COLS  = {"ProteinName", "Label", "logFC", "adj.pvalue"}
REQUIRED_RNA_COLS = {"gene_id", "log2FoldChange", "padj"}

def load_idmap(path):
    df = pd.read_csv(path, sep="\t")
    required = {"ensembl_gene_id", "uniprot_id", "gene_symbol"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in idmap: {missing}")
    return df.set_index("ensembl_gene_id")["uniprot_id"].to_dict(), \
           df.set_index("ensembl_gene_id")["gene_symbol"].to_dict()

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


def long_to_bundle(long: pd.DataFrame, feature_md: pd.DataFrame, *, layer_id: str,
                   baseline: str, default_unit: str, meta_kwargs: dict) -> LayerBundle:
    """Pivot long (feature_id, timepoint, logFC, padj, source_label) rows into a validated bundle.

    Never aggregates: a duplicate (feature_id, timepoint) is an error. NaN stays NaN.
    """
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
                 *, organism="Homo sapiens", time_unit="unknown", source_dataset="SYNTHETIC",
                 execution_mode="synthetic") -> LayerBundle:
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
    excluded = 0
    if "issue" in df.columns:
        keep = df["issue"].isna() | (df["issue"] == "")
        excluded = int((~keep).sum())
        df = df[keep]  # drop failed models
    df = df.copy()
    df["timepoint"] = df["Label"].apply(lambda x: parse_timepoint(x, baseline))
    for lab in dict.fromkeys(df["Label"].astype(str)):
        _, den = parse_contrast_label(lab)
        if den is not None and den != baseline:
            raise ValueError(f"contrast reference {den!r} in Label {lab!r} does not match "
                             f"baseline {baseline!r}")
    long = pd.DataFrame({
        "feature_id": df["ProteinName"].astype(str),
        "timepoint": df["timepoint"],
        "logFC": df["logFC"].astype(float),
        "padj": df["adj.pvalue"].astype(float),
        "source_label": df["Label"].astype(str),
    }).reset_index(drop=True)
    ids = list(dict.fromkeys(long["feature_id"]))
    base = Path(csv_path).name
    md = pd.DataFrame({
        "source_id": ids,
        "id_namespace": "uniprot_or_protein_group",
        "mapping_status": ["protein_group" if ";" in i else "unique" for i in ids],
        "provenance": f"msstats:{base}",
        "protein_ids": ids,
        "is_protein_group": ["true" if ";" in i else "false" for i in ids],
        "gene_names": "",
    }, index=pd.Index(ids, name="feature_id"))
    md = md[list(FEATURE_MD_COLUMNS["protein"][1:])]
    bundle = long_to_bundle(
        long, md, layer_id="protein", baseline=baseline, default_unit=time_unit,
        meta_kwargs=dict(
            organism=organism, statistical_method="MSstats::groupComparison",
            source_dataset=source_dataset, execution_mode=execution_mode,
            provenance={"generator": "etl/clean_to_timeseries.py", "git_commit": _git_commit(),
                        "inputs": {base: sha256_file(Path(csv_path))},
                        "excluded_model_issues": excluded}))
    if out_prefix is not None:
        write_bundle(bundle, Path(out_prefix))
    return bundle

def rna_to_matrix(contrast_dir, idmap_path, baseline, out_prefix):
    import glob
    ens2uni, ens2sym = load_idmap(idmap_path)
    frames_lfc, frames_paj = [], []
    tsv_files = sorted(glob.glob(f"{contrast_dir}/*.deseq2.results.tsv"))
    if not tsv_files:
        raise ValueError(f"No *.deseq2.results.tsv files found in {contrast_dir}")
    for f in tsv_files:
        tmp = pd.read_csv(f, sep="\t")
        missing = REQUIRED_RNA_COLS - set(tmp.columns)
        if missing:
            raise ValueError(f"Missing columns in {f}: {missing}")
        tp = parse_timepoint(Path(f).name.replace(".deseq2.results.tsv", ""),
                             baseline)
        tmp["timepoint"] = tp
        tmp["uniprot_id"] = tmp["gene_id"].map(ens2uni)
        tmp["gene_symbol"] = tmp["gene_id"].map(ens2sym)
        tmp["feature_id"] = tmp["uniprot_id"].fillna(tmp["gene_id"])
        frames_lfc.append(tmp[["feature_id","timepoint","log2FoldChange"]])
        frames_paj.append(tmp[["feature_id","timepoint","padj"]])
    df_lfc = pd.concat(frames_lfc)
    df_paj = pd.concat(frames_paj)
    # Add T0 baseline rows
    t0_lfc = df_lfc[["feature_id"]].drop_duplicates().copy()
    t0_lfc["timepoint"] = baseline
    t0_lfc["log2FoldChange"] = 0.0
    df_lfc = pd.concat([df_lfc, t0_lfc], ignore_index=True)

    t0_paj = df_paj[["feature_id"]].drop_duplicates().copy()
    t0_paj["timepoint"] = baseline
    t0_paj["padj"] = 1.0
    df_paj = pd.concat([df_paj, t0_paj], ignore_index=True)

    lfc = df_lfc.pivot_table(index="feature_id", columns="timepoint",
                              values="log2FoldChange", aggfunc="mean")
    paj = df_paj.pivot_table(index="feature_id", columns="timepoint",
                              values="padj", aggfunc="mean")
    lfc.columns = [f"logFC_{c}" for c in lfc.columns]
    paj.columns = [f"padj_{c}"  for c in paj.columns]
    lfc.to_csv(f"{out_prefix}_logFC_matrix.csv")
    paj.to_csv(f"{out_prefix}_padj_matrix.csv")
    return lfc, paj

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["ms", "rna"], required=True,
                   help="phospho_site is not yet implemented and therefore not offered")
    p.add_argument("--input",    required=True)
    p.add_argument("--idmap",    default=None)
    p.add_argument("--baseline", default="T0")
    p.add_argument("--out_prefix", required=True)
    p.add_argument("--study_type", default="protein", choices=["protein", "phospho"],
                   help="MS only; 'phospho' is rejected for protein-level MSstats output")
    p.add_argument("--organism", default="Homo sapiens")
    p.add_argument("--time-unit", dest="time_unit", default="unknown",
                   choices=["minutes", "hours", "days", "unknown"])
    p.add_argument("--source-dataset", dest="source_dataset", default="SYNTHETIC")
    p.add_argument("--execution-mode", dest="execution_mode", default="synthetic",
                   choices=["synthetic", "real"])
    p.add_argument("--estimand", choices=["unadjusted", "protein_adjusted"], default=None,
                   help="reserved for the phospho-site route (not used by --mode ms/rna)")
    p.add_argument("--lfc-shrinkage", dest="lfc_shrinkage", default="unknown",
                   help="reserved for the RNA bundle route")
    args = p.parse_args()
    if args.mode == "rna" and args.idmap is None:
        p.error("--idmap is required for --mode rna")
    if args.mode == "ms":
        ms_to_matrix(args.input, args.idmap, args.baseline, args.out_prefix, args.study_type,
                     organism=args.organism, time_unit=args.time_unit,
                     source_dataset=args.source_dataset, execution_mode=args.execution_mode)
    else:
        rna_to_matrix(args.input, args.idmap, args.baseline, args.out_prefix)
    print(f"Done. Written: {args.out_prefix}_logFC_matrix.csv")
