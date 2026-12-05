#!/usr/bin/env Rscript
# 19_process_external_emtab6988_male_fullbeta.R -- re-reads and re-processes
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

EXT_DIR  <- file.path(DIR$raw, "emtab6988_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

ext <- readRDS(file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
male_pheno <- ext$pheno
stopifnot("male_pheno must carry basename (from 15_process_external_emtab6988_male.R's SDRF parse)" = "basename" %in% names(male_pheno))
log(sprintf("re-processing %d already-identified male IDAT pairs (%d families) for the full probe set",
            nrow(male_pheno), uniqueN(male_pheno$family_id)))

targets <- data.frame(Basename = file.path(IDAT_DIR, male_pheno$basename), basename = male_pheno$basename)
stopifnot(all(file.exists(paste0(targets$Basename, "_Grn.idat"))))

log("reading 24 male IDATs into RGChannelSet")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- male_pheno$sample_name

log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_full <- getBeta(mset)
log(sprintf("full beta matrix: %d probes x %d samples", nrow(beta_full), ncol(beta_full)))
rm(rgset); gc()

stopifnot(identical(colnames(beta_full), male_pheno$sample_name))
saveRDS(list(beta = beta_full, pheno = male_pheno), file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
log("saved emtab6988_external_male_fullbeta.rds")
log("DONE.")
