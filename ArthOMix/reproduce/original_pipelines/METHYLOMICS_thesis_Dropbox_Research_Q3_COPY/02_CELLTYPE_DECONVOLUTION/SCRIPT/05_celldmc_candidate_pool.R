#!/usr/bin/env Rscript
# 05_celldmc_candidate_pool.R -- consolidates 04_celldmc_bacon_correction.R's
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro")
N_CAP <- 1000

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")

one_sex <- function(sx, cap) {
  best <- rbindlist(lapply(CELLTYPES, function(ct) {
    d <- fread(file.path(DIR$tab, sprintf("celldmc_coef_%s_%s_bacon.csv", sx, ct)))
    d[fdr_bacon < 0.05, .(cpg, p_bacon, fdr_bacon, celltype = ct)]
  }))
  agg <- best[, .(min_p_bacon = min(p_bacon), min_fdr_bacon = min(fdr_bacon), best_celltype = celltype[which.min(p_bacon)], n_celltypes_sig = .N), by = cpg]
  setorder(agg, min_p_bacon)
  n_total <- nrow(agg)
  if (!is.null(cap) && n_total > cap) {
    log(sprintf("%s: %d total significant CpGs, capping to top %d by min p_bacon (SVM-RFE/Boruta feasibility, see header)", sx, n_total, cap))
    agg <- agg[seq_len(cap)]
  } else {
    log(sprintf("%s: %d total significant CpGs, used in full (no cap applied)", sx, n_total))
  }
  gene_of <- ifelse(is.na(pf[agg$cpg, "gene"]) | pf[agg$cpg, "gene"] == "", "", as.character(pf[agg$cpg, "gene"]))
  agg[, gene := gene_of]
  fwrite(agg, file.path(DIR$tab, sprintf("celldmc_candidates_%s.csv", sx)))
  print(table(agg$best_celltype))
  agg
}
`%||%` <- function(a, b) if (is.null(a)) b else a

f <- one_sex("female", cap = NULL)
m <- one_sex("male", cap = N_CAP)
log(sprintf("DONE. female candidate pool: %d CpGs; male candidate pool: %d CpGs", nrow(f), nrow(m)))
