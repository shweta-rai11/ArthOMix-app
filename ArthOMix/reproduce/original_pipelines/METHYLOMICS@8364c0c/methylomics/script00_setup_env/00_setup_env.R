#!/usr/bin/env Rscript
# =============================================================================
# 00_setup_env.R — one-time environment setup for the GSE42861 methylomics
# pipeline. Run this before 01_loadandQC.R.
#
# What it does, in order:
#   1. Install required CRAN + Bioconductor packages (skips anything already
#      installed).
#   2. Source config.R to create the project folder structure.
#   3. Download the GEO series matrix for GSE42861 (processed/normalized beta
#      values + sample metadata) into data/raw/.
#   4. Build a full 450K probe -> chromosome lookup table (anno450k_full.rds)
#      from ChAMPdata::probe.features, used later for the chrY sex check.
# =============================================================================

## ---- 1. packages -----------------------------------------------------------
cran_pkgs <- c("data.table", "matrixStats", "BiocManager")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

# ChAMP pulls in ChAMPdata as a dependency automatically. We only use ChAMP for
# its bundled reference data (hm450 manifest, multi-hit list, probe features),
# not its analysis functions, but installing the package is still the
# standard way to get those resources.
# EpiDISH: reference-based cell-type deconvolution (script02_celltype).
# limma, bacon: differential methylation model + inflation correction
# (script03_dmp_sexstratified).
bioc_pkgs <- c("ChAMP", "ChAMPdata", "EpiDISH", "limma", "bacon")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

## ---- 2. project structure + paths ------------------------------------------
ROOT <- Sys.getenv("METH_ROOT",
  "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics")
source(file.path(ROOT, "config", "config.R"))

## ---- 3. download GSE42861 series matrix (processed beta values) ------------
# R's download.file() default timeout (options("timeout"), 60s) applies to
# the whole transfer, which a ~2.5 GB file will always exceed regardless of
# connection speed. Shelling out to curl instead, with --retry to survive
# transient drops. NOTE: this NCBI FTP mirror does not reliably honor HTTP
# Range requests, so curl's -C - resume was found to silently corrupt the
# output (server re-sent the full body, which got appended to the partial
# file instead of replacing it) -- resume is deliberately NOT used here.
# Integrity is instead verified after the fact with `gzip -t`.
series_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42861/matrix/GSE42861_series_matrix.txt.gz"

gz_is_valid <- function(path) {
  file.exists(path) &&
    system2("gzip", c("-t", shQuote(path)), stdout = FALSE, stderr = FALSE) == 0
}

if (!gz_is_valid(F$series_gz)) {
  if (file.exists(F$series_gz)) {
    message("existing series matrix file is incomplete/corrupt — re-downloading from scratch")
    file.remove(F$series_gz)
  }
  message("downloading GSE42861 series matrix (~2.5 GB, may take a while)...")
  status <- system2("curl", c(
    "-L",                    # follow redirects
    "--retry", "10",
    "--retry-delay", "5",
    "--connect-timeout", "30",
    "-o", shQuote(F$series_gz),
    shQuote(series_url)
  ))
  if (status != 0 || !gz_is_valid(F$series_gz)) {
    stop("download of GSE42861 series matrix failed or produced a corrupt file; rerun this script to retry")
  }
} else {
  message("series matrix already present and valid at ", F$series_gz, " — skipping download")
}

## ---- 4. build cpg -> chromosome annotation (for the chrY sex check) --------
if (!file.exists(F$anno_full_rds)) {
  suppressMessages(library(ChAMPdata))
  data("probe.features", package = "ChAMPdata", envir = environment())
  pf <- get("probe.features")
  anno_full <- data.table::data.table(
    cpg = rownames(pf),
    chr = paste0("chr", pf$CHR)
  )
  saveRDS(anno_full, F$anno_full_rds)
  message(sprintf("wrote anno450k_full.rds: %d probes", nrow(anno_full)))
} else {
  message("anno450k_full.rds already present — skipping")
}

message("setup complete. Next: run 01_loadandQC.R")
