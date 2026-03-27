#!/usr/bin/env python3
"""
Converts MSstats or DESeq2 long-format CSV to wide time series matrix.
Outputs two CSVs per run: logFC_matrix.csv and padj_matrix.csv.
"""
import argparse
from pathlib import Path

import pandas as pd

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

def ms_to_matrix(csv_path, idmap_path=None, baseline="T0", out_prefix=None, study_type="protein"):
    df = pd.read_csv(csv_path)
    missing = REQUIRED_MS_COLS - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in MS CSV: {missing}")
    if "issue" in df.columns:
        df = df[df["issue"].isna() | (df["issue"] == "")]  # drop failed models
    df["timepoint"] = df["Label"].apply(lambda x: parse_timepoint(x, baseline))
    df = df.rename(columns={"ProteinName":"feature_id",
                             "logFC":"logFC_val","adj.pvalue":"padj_val"})
    df["feature_type"] = study_type  # "protein" or "phospho"
    # Add explicit T0 row
    t0_rows = df[["feature_id","feature_type"]].drop_duplicates().copy()
    t0_rows["timepoint"] = baseline
    t0_rows["logFC_val"] = 0.0
    t0_rows["padj_val"]  = 1.0
    df = pd.concat([df, t0_rows], ignore_index=True)
    lfc = df.pivot_table(index="feature_id", columns="timepoint",
                          values="logFC_val", aggfunc="mean")
    paj = df.pivot_table(index="feature_id", columns="timepoint",
                          values="padj_val", aggfunc="mean")
    lfc.columns = [f"logFC_{c}" for c in lfc.columns]
    paj.columns = [f"padj_{c}"  for c in paj.columns]
    lfc.index.name = "feature_id"
    paj.index.name = "feature_id"
    lfc.to_csv(f"{out_prefix}_logFC_matrix.csv")
    paj.to_csv(f"{out_prefix}_padj_matrix.csv")
    return lfc, paj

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
    p.add_argument("--mode", choices=["ms","rna"], required=True)
    p.add_argument("--input",    required=True)
    p.add_argument("--idmap",    default=None)
    p.add_argument("--baseline", default="T0")
    p.add_argument("--out_prefix", required=True)
    p.add_argument("--study_type", default="protein",
                   choices=["protein","phospho","rna"])
    args = p.parse_args()
    if args.mode == "rna" and args.idmap is None:
        p.error("--idmap is required for --mode rna")
    if args.mode == "ms":
        ms_to_matrix(args.input, args.idmap, args.baseline,
                     args.out_prefix, args.study_type)
    else:
        rna_to_matrix(args.input, args.idmap, args.baseline,
                      args.out_prefix)
    print(f"Done. Written: {args.out_prefix}_logFC_matrix.csv")
