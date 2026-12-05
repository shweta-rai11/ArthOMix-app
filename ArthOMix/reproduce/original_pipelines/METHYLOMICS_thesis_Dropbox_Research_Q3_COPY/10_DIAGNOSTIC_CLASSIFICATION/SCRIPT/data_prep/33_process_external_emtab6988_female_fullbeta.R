#!/usr/bin/env Rscript
# 33_process_external_emtab6988_female_fullbeta.R -- re-reads and
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

EXT_DIR  <- file.path(DIR$raw, "emtab6988_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

ext <- readRDS(file.path(DIR$proc, "emtab6988_external_female_panel.rds"))
female_pheno <- ext$pheno
stopifnot("basename" %in% names(female_pheno))
log(sprintf("re-processing %d already-identified female IDAT pairs (%d families) for the full probe set",
            nrow(female_pheno), uniqueN(female_pheno$family_id)))

targets <- data.frame(Basename = file.path(IDAT_DIR, female_pheno$basename), basename = female_pheno$basename)
stopifnot(all(file.exists(paste0(targets$Basename, "_Grn.idat"))))

log("reading 130 female IDATs into RGChannelSet")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- female_pheno$sample_name
log(sprintf("RGChannelSet: %d probes/controls x %d samples", nrow(rgset), ncol(rgset)))
log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_full <- getBeta(mset)
log(sprintf("full beta matrix: %d probes x %d samples", nrow(beta_full), ncol(beta_full)))
rm(rgset); gc()

stopifnot(identical(colnames(beta_full), female_pheno$sample_name))
saveRDS(list(beta = beta_full, pheno = female_pheno), file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
log("saved emtab6988_external_female_fullbeta.rds")
log("DONE.")
