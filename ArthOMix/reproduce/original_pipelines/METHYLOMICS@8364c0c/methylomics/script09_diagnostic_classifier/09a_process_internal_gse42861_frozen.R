#!/usr/bin/env Rscript
# =============================================================================
# 09a_process_internal_gse42861_frozen.R -- reprocess GSE42861's raw IDATs
# through the SAME minfi::preprocessNoob() pipeline used for the external
# validation cohort (09_process_external_gse111942.R), producing a
# "frozen-pipeline" panel-CpG beta matrix for GSE42861.
#
# WHY THIS EXISTS: the diagnostic classifier's first external-validation run
# (09b/09c/09d/09e against GSE111942) produced external AUCs mostly BELOW
# 0.5 for the female panel -- worse than random. Investigating this
# honestly (not assumed to be "real non-generalisation" without checking):
# GSE42861 (training) was never reprocessed by this project at all --
# script01_dataload_QC loaded GEO's already-processed beta values directly
# from the series matrix, i.e. whatever normalisation the original
# submitters (Liu et al., 2013) used, which is undocumented in detail and
# not replicated here. GSE111942 (external), by contrast, was processed
# from raw IDATs using minfi::preprocessNoob() (09_process_external_
# gse111942.R). These are two independent, almost certainly different
# normalisation pipelines applied to two different cohorts -- exactly the
# kind of cross-batch technical artefact well documented in the methylation
# literature to produce spurious external-validation collapse, and a
# simpler, more likely explanation for the observed result than genuine
# non-generalisation of the biology. This script removes that confound by
# putting BOTH cohorts through the IDENTICAL normalisation code.
#
# Note on "frozen": preprocessNoob() is a single-sample, reference-free
# method (background correction + dye-bias normalisation using only each
# array's own out-of-band signal) -- it has no cross-sample fitted
# parameters to freeze from training and transfer to test in the classical
# sense. The correct realisation of "frozen/shared normalisation" for a
# method with this property is running the identical function on every
# sample in both cohorts, which is what this script and
# 09_process_external_gse111942.R together do. This is stated explicitly
# because it is a meaningful distinction, not a technicality being glossed
# over.
#
# Memory note: minfi::preprocessNoob() is per-sample, so this is processed
# in chunks of GSE42861's ~689 samples (not all at once) purely for memory
# safety on a 16GB machine -- chunking a per-sample method changes nothing
# about the result for any individual sample, confirmed by this method's
# own definition before relying on it here. Only the 21 panel CpGs are
# retained from each chunk; the full-array intermediate is discarded
# immediately after each chunk's Noob normalisation.
#
# Run standalone; needs data/raw/gse42861_idat/GSE42861_RAW.tar extracted.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script09_diagnostic_classifier")
IDAT_DIR <- file.path(DIR$raw, "gse42861_idat", "idat")

## ---- 1. phenotype (reuse script01's already-parsed pheno, not re-derived) -----
pheno_full <- readRDS(F$pheno_rds)  # gsm, disease, group, age, sex, smoking (script01)
log(sprintf("GSE42861 phenotype (reused from script01): %d samples", nrow(pheno_full)))

## ---- 2. panel CpGs (both sexes' majority-vote panels) --------------------------
ev_f <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
ev_m <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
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
