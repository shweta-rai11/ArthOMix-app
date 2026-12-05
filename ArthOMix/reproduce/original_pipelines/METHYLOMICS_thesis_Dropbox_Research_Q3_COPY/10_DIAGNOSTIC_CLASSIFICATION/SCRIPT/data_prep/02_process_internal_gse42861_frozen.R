#!/usr/bin/env Rscript
# 02_process_internal_gse42861_frozen.R -- reprocess GSE42861's raw IDATs
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
IDAT_DIR <- file.path(DIR$raw, "gse42861_idat", "idat")

## ---- 1. phenotype (reuse 01_DATA_PREPROCESSING's already-parsed pheno, not re-derived) -----
pheno_full <- readRDS(F$pheno_rds)  # gsm, disease, group, age, sex, smoking (01_DATA_PREPROCESSING)
log(sprintf("GSE42861 phenotype (reused from 01_DATA_PREPROCESSING): %d samples", nrow(pheno_full)))

## ---- 2. panel CpGs (both sexes' majority-vote panels) --------------------------
ev_f <- fread(fs_tab("ensemble_votes_female.csv"))
ev_m <- fread(fs_tab("ensemble_votes_male.csv"))
panel_all <- union(ev_f[n_votes >= 2, cpg], ev_m[n_votes >= 2, cpg])
log(sprintf("reprocessing %d panel CpGs (union of both sexes' majority-vote panels)", length(panel_all)))

## ---- 3. IDAT basenames -----------------------------------------------------------
idat_files <- list.files(IDAT_DIR, pattern = "_(Grn|Red)\\.idat(\\.gz)?$", full.names = TRUE)
stopifnot("no IDAT files found -- extract GSE42861_RAW.tar into data/raw/gse42861_idat/idat/ first" = length(idat_files) > 0)
basenames_full <- unique(sub("_(Grn|Red)\\.idat(\\.gz)?$", "", idat_files))
log(sprintf("found %d IDAT sample pairs", length(basenames_full)))

# GSE42861's raw filenames are GSM<id>_<barcode>_<position>_Grn/Red.idat(.gz)
gsm_of <- sub("_.*$", "", basename(basenames_full))
stopifnot("some IDAT basenames don't match a GSM in the parsed phenotype -- check filename pattern" =
            all(gsm_of %in% pheno_full$gsm))

## ---- 4. chunked Noob processing (memory-safe; result identical to unchunked) ---
CHUNK_SIZE <- 80
chunks <- split(seq_along(basenames_full), ceiling(seq_along(basenames_full) / CHUNK_SIZE))
log(sprintf("processing in %d chunks of up to %d samples each", length(chunks), CHUNK_SIZE))

beta_chunks <- vector("list", length(chunks))
for (ci in seq_along(chunks)) {
  idx <- chunks[[ci]]
  log(sprintf("chunk %d/%d: %d samples", ci, length(chunks), length(idx)))
  targets <- data.frame(Basename = basenames_full[idx], gsm = gsm_of[idx])
  rgset <- read.metharray.exp(targets = targets, force = TRUE)
  sampleNames(rgset) <- targets$gsm
  mset <- preprocessNoob(rgset)
  b <- getBeta(mset)
  present <- intersect(panel_all, rownames(b))
  beta_chunks[[ci]] <- b[present, , drop = FALSE]
  rm(rgset, mset, b); gc()
}
missing_probes <- setdiff(panel_all, rownames(beta_chunks[[1]]))
if (length(missing_probes) > 0) {
  log(sprintf("WARNING: %d panel CpG(s) not present after Noob processing: %s", length(missing_probes), paste(missing_probes, collapse = ", ")))
}
beta_panel_frozen <- do.call(cbind, beta_chunks)
stopifnot(ncol(beta_panel_frozen) == length(basenames_full))
beta_panel_frozen <- beta_panel_frozen[, gsm_of]  # order = gsm_of, for an explicit, checked column/gsm correspondence
colnames(beta_panel_frozen) <- gsm_of

saveRDS(list(beta = beta_panel_frozen, pheno = pheno_full), file.path(DIR$proc, "gse42861_internal_panel_frozen.rds"))
log(sprintf("saved frozen-pipeline internal panel data: %d CpGs x %d samples", nrow(beta_panel_frozen), ncol(beta_panel_frozen)))
log("DONE.")
