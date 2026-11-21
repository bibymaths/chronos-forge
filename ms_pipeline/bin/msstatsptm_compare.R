#!/usr/bin/env Rscript
# msstatsptm_compare.R — site-level phosphorylation group comparison (MSstatsPTM)
#
# STATUS: UNVALIDATED SCAFFOLD. NOT numerically validated; never executed
# against real data in this repository (CI runs only the Nextflow stub).
#
# API source: Bioconductor MSstatsPTM 2.14.0 reference manual + LabelFree
# vignette. Pinned container: bioconductor-msstatsptm 2.12.0
# (quay.io/biocontainers/bioconductor-msstatsptm:2.12.0--r45ha27e39d_0).
# Argument compatibility between 2.12.0 and 2.14.0 is UNVERIFIED.
#
# Estimands: site-level differential abundance (groupComparisonPTM PTM.Model,
# unadjusted) and protein-adjusted site estimates (ADJUSTED.Model) are
# DISTINCT estimands and are written to SEPARATE files; they are never merged.
#
# Usage:
#   msstatsptm_compare.R evidence annotation fasta contrasts outdir \
#       [global_evidence global_proteinGroups global_annotation]
#
# Outputs (in outdir):
#   phospho_site_unadjusted.csv  PTM.Model
#   phospho_site_adjusted.csv    ADJUSTED.Model; only when global-profiling
#                                inputs are given and the model has rows.

args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(5L, 8L))) {
  stop("usage: msstatsptm_compare.R evidence annotation fasta contrasts outdir ",
       "[global_evidence global_proteinGroups global_annotation] ",
       "(expected 5 or 8 arguments, got ", length(args), ")")
}

evidence_path   <- args[1]
annot_path      <- args[2]
fasta_path      <- args[3]
contrasts_path  <- args[4]
outdir          <- args[5]
has_global      <- length(args) == 8L

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f) == 1L) dirname(normalizePath(f)) else "."
})
source(file.path(script_dir, "check_contrasts.R"))
# Validate contrasts before loading MSstatsPTM or the data (fail fast).
contrasts_df <- read_checked_contrasts(contrasts_path)

# The protein-adjusted estimate needs an independent global-profiling (unenriched)
# acquisition. Passing the PTM evidence again as "global" would make the protein
# roll-up of phospho-enriched evidence pose as global protein abundance.
if (has_global && identical(unname(tools::md5sum(args[6])), unname(tools::md5sum(evidence_path)))) {
  stop("global-profiling evidence '", args[6], "' has the same file content (md5) as the PTM ",
       "evidence '", evidence_path, "'; protein and phospho layers must come from separate ",
       "acquisitions")
}

if (!requireNamespace("MSstatsPTM", quietly = TRUE)) {
  stop("MSstatsPTM is not installed; the site-level route requires the ",
       "bioconductor-msstatsptm container (2.12.0) or an equivalent install")
}

# Conservative minimal check only: the manual does not document the exact
# label-free annotation column subset, so passing this check does not prove
# the annotation is sufficient for MaxQtoMSstatsPTMFormat.
check_annotation <- function(df, what) {
  missing <- setdiff(c("Condition", "BioReplicate"), colnames(df))
  if (!any(c("Run", "Raw.file") %in% colnames(df))) {
    missing <- c(missing, "Run|Raw.file")
  }
  if (length(missing) > 0) {
    stop(what, " annotation is missing required column(s): ",
         paste(missing, collapse = ", "))
  }
}

check_columns <- function(df, expected, what) {
  if (is.null(df)) stop(what, " is missing from groupComparisonPTM output")
  missing <- setdiff(expected, colnames(df))
  if (length(missing) > 0) {
    stop(what, " is missing expected column(s): ", paste(missing, collapse = ", "),
         " (MSstatsPTM version mismatch? manual 2.14.0 vs container 2.12.0)")
  }
}

evidence <- read.delim(evidence_path)
annot    <- read.csv(annot_path)
check_annotation(annot, "PTM")

evidence_prot <- NULL
pg_prot       <- NULL
annot_prot    <- NULL
if (has_global) {
  evidence_prot <- read.delim(args[6])
  pg_prot       <- read.delim(args[7])
  annot_prot    <- read.csv(args[8])
  check_annotation(annot_prot, "Global-profiling")
}

fmt <- MSstatsPTM::MaxQtoMSstatsPTMFormat(
  evidence = evidence,
  annotation = annot,
  fasta_path = fasta_path,
  fasta_protein_name = "uniprot_ac",
  mod_id = "\\(Phospho \\(STY\\)\\)",
  evidence_prot = evidence_prot,
  proteinGroups = pg_prot,
  annotation_protein = annot_prot,
  use_unmod_peptides = FALSE,
  labeling_type = "LF",
  which_proteinid_ptm = "Proteins"
)

summ <- MSstatsPTM::dataSummarizationPTM(fmt, use_log_file = FALSE)

grp  <- summ$PTM$ProteinLevelData$GROUP
lvls <- if (is.factor(grp)) levels(grp) else sort(unique(as.character(grp)))
unknown <- setdiff(c(contrasts_df$Numerator, contrasts_df$Denominator), lvls)
if (length(unknown) > 0) {
  stop("contrast condition(s) not found in PTM GROUP levels: ",
       paste(unknown, collapse = ", "), "; levels are: ", paste(lvls, collapse = ", "))
}
cmat <- do.call(rbind, lapply(seq_len(nrow(contrasts_df)), function(i) {
  v <- setNames(rep(0, length(lvls)), lvls)
  v[contrasts_df$Numerator[i]]   <-  1
  v[contrasts_df$Denominator[i]] <- -1
  v
}))
rownames(cmat) <- contrasts_df$Name

res <- MSstatsPTM::groupComparisonPTM(
  summ,
  ptm_label_type = "LF",
  protein_label_type = "LF",
  contrast.matrix = cmat,
  use_log_file = FALSE
)

ptm_cols <- c("Protein", "Label", "log2FC", "SE", "Tvalue", "DF", "pvalue",
              "adj.pvalue", "issue", "MissingPercentage", "ImputationPercentage")
adj_cols <- c("Protein", "Label", "log2FC", "SE", "Tvalue", "DF", "pvalue",
              "adj.pvalue", "GlobalProtein", "Adjusted")

check_columns(res$PTM.Model, ptm_cols, "PTM.Model")
ptm <- as.data.frame(res$PTM.Model)
unadj_path <- file.path(outdir, "phospho_site_unadjusted.csv")
write.csv(ptm[, ptm_cols], unadj_path, row.names = FALSE)
cat("Written:", nrow(ptm), "site-level (unadjusted) rows to", unadj_path, "\n")

if (has_global) {
  adj <- res$ADJUSTED.Model
  if (!is.null(adj) && nrow(adj) > 0) {
    check_columns(adj, adj_cols, "ADJUSTED.Model")
    adj <- as.data.frame(adj)
    adj_path <- file.path(outdir, "phospho_site_adjusted.csv")
    write.csv(adj[, adj_cols], adj_path, row.names = FALSE)
    cat("Written:", nrow(adj), "protein-adjusted site rows to", adj_path, "\n")
  } else {
    cat("ADJUSTED.Model is empty; no protein-adjusted output written\n")
  }
}
