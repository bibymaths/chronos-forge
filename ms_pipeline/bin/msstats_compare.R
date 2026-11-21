#!/usr/bin/env Rscript
# msstats_compare.R
# dataProcess -> groupComparison -> write fold_changes.csv

args         <- commandArgs(trailingOnly=TRUE)
rds_path     <- args[1]
contrasts_path <- args[2]
out_path     <- args[3]

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f) == 1L) dirname(normalizePath(f)) else "."
})
source(file.path(script_dir, "check_contrasts.R"))
# Validate contrasts before loading MSstats or the data (fail fast).
contrasts_df <- read_checked_contrasts(contrasts_path)

library(MSstats)

fmt     <- readRDS(rds_path)
qd      <- dataProcess(fmt, logTrans=2, normalization="equalizeMedians",
                        summaryMethod="TMP", censoredInt="NA",
                        MBimpute=TRUE, featureSubset="highQuality")

lvls <- levels(qd$RunlevelData$GROUP)
cmat <- do.call(rbind, lapply(1:nrow(contrasts_df), function(i) {
  v <- setNames(rep(0, length(lvls)), lvls)
  v[contrasts_df$Numerator[i]]   <-  1
  v[contrasts_df$Denominator[i]] <- -1
  v
}))
rownames(cmat) <- contrasts_df$Name

result <- groupComparison(contrast.matrix=cmat, data=qd)
out    <- result$ComparisonResult[, c("ProteinName","Label","logFC",
                                       "adj.pvalue","issue")]
write.csv(out, out_path, row.names=FALSE)
cat("Written:", nrow(out), "rows to", out_path, "\n")
