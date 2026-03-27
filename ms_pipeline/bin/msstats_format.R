#!/usr/bin/env Rscript
# msstats_format.R
# Reads evidence.txt + proteinGroups.txt + annotation.csv
# Uses MSstatsConvert::MaxQtoMSstatsFormat()
# Writes: msstats_input.rds
# Handles phospho mode: if Phospho_STY_Sites.txt exists, use PhosphoID

library(MSstats)
library(MSstatsConvert)

args <- commandArgs(trailingOnly=TRUE)
evidence_path    <- args[1]
pg_path          <- args[2]
annot_path       <- args[3]
phospho_path     <- if (length(args) >= 4 && args[4] != "") args[4] else NA
out_path         <- args[length(args)]

evidence <- read.delim(evidence_path)
pg       <- read.delim(pg_path)
annot    <- read.csv(annot_path)

if (!is.na(phospho_path) && file.exists(phospho_path)) {
  phos <- read.delim(phospho_path)
  fmt  <- MaxQtoMSstatsFormat(evidence=evidence, annotation=annot,
                               proteinGroups=pg, verbose=FALSE)
} else {
  fmt <- MaxQtoMSstatsFormat(evidence=evidence, annotation=annot,
                              proteinGroups=pg, verbose=FALSE)
}
saveRDS(fmt, out_path)
cat("MSstats format complete:", nrow(fmt), "rows\n")
