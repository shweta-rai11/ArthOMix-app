#!/usr/bin/env Rscript
# 01_celltype_deconvolution.R — whole-blood cell-type deconvolution (EpiDISH)
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(EpiDISH)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

## This stage's own output folders.
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load QC-filtered data from 01_DATA_PREPROCESSING --------------------------------
log("loading beta_raw.rds / pheno.rds from 01_DATA_PREPROCESSING")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

## ---- 2. reference-based deconvolution (EpiDISH, Reinius 7-cell-type) -------
log("EpiDISH cell-type deconvolution (RPC, Reinius 7-cell-type reference)")
data("centDHSbloodDMC.m", package = "EpiDISH", envir = environment())
ref <- centDHSbloodDMC.m
common <- intersect(rownames(beta), rownames(ref))
log(sprintf("%d of %d reference probes present in the QC-filtered beta matrix", length(common), nrow(ref)))
stopifnot(length(common) >= 100)

frac <- epidish(beta.m = beta[common, ], ref.m = ref[common, ], method = "RPC")$estF
stopifnot(identical(rownames(frac), pheno$gsm))
celltypes <- colnames(frac)
log("estimated cell-type fractions (cohort column means):")
print(round(colMeans(frac), 3))
row_sums <- rowSums(frac)
log(sprintf("per-sample fraction sums: median=%.3f, range=[%.3f, %.3f]",
            median(row_sums), min(row_sums), max(row_sums)))

pheno_ct <- copy(pheno)
pheno_ct[, (celltypes) := as.data.table(frac)]

## ---- 3. diagnostic figure ----------------------------------------------------

## ---- 4. save -----------------------------------------------------------------
log("saving")
saveRDS(pheno_ct, F$pheno_celltype_rds)
fwrite(pheno_ct[, c("gsm", "group", "sex", celltypes), with = FALSE],
       file.path(DIR$tab, "celltype_fractions.csv"))
log(sprintf("DONE. cell-type fractions estimated for %d samples across %d cell types",
            nrow(pheno_ct), length(celltypes)))
