#!/usr/bin/env Rscript
# 01_setup_env.R — one-time environment setup for the GSE42861 methylomics

## ---- 1. packages -----------------------------------------------------------
cran_pkgs <- c("data.table", "matrixStats", "BiocManager")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

bioc_pkgs <- c("ChAMP", "ChAMPdata", "EpiDISH", "limma", "bacon")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

## ---- 2. project structure + paths ------------------------------------------
ROOT <- Sys.getenv("METH_ROOT", getwd())
source(file.path(ROOT, "UTILITIES", "SCRIPT", "config.R"))

## ---- 3. download GSE42861 series matrix (processed beta values) ------------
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

message("setup complete. Next: run 02_load_qc.R")
