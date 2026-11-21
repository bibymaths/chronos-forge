#!/usr/bin/env Rscript
# msstats_format.R
# Reads evidence.txt + proteinGroups.txt + annotation.csv
# Uses MSstatsConvert::MaxQtoMSstatsFormat()
# Writes: msstats_input.rds
#
# PROTEIN-LEVEL ONLY. The optional 4th argument (MaxQuant
# "Phospho (STY)Sites.txt") is accepted for signature compatibility but is
# ignored: it is not site-level group-comparison evidence. Site-level
# phosphorylation analysis is the separate, gated MSstatsPTM route
# (--phospho_route msstatsptm; bin/msstatsptm_compare.R).
#
# Args: evidence proteinGroups annotation [phospho_sites] out_rds

library(MSstats)
library(MSstatsConvert)

args <- commandArgs(trailingOnly=TRUE)
evidence_path    <- args[1]
pg_path          <- args[2]
annot_path       <- args[3]
phospho_path     <- if (length(args) >= 5 && args[4] != "") args[4] else NA
out_path         <- args[length(args)]

if (!is.na(phospho_path) && file.exists(phospho_path)) {
  message("msstats_format.R: protein-level only; Phospho (STY)Sites input ignored (site-level route: --phospho_route msstatsptm)")
}

evidence <- read.delim(evidence_path)
pg       <- read.delim(pg_path)
annot    <- read.csv(annot_path)

fmt <- MaxQtoMSstatsFormat(evidence=evidence, annotation=annot,
                            proteinGroups=pg, verbose=FALSE)
saveRDS(fmt, out_path)
cat("MSstats format complete:", nrow(fmt), "rows\n")
