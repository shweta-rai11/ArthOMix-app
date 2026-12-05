#!/usr/bin/env Rscript
# 32_process_external_gse111942_fullbeta.R -- re-reads and re-processes
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

EXT_DIR <- file.path(DIR$raw, "gse111942_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

mat_gz <- file.path(EXT_DIR, "GSE111942_series_matrix.txt.gz")
hdr <- readLines(gzfile(mat_gz), n = 40)
splitq <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]])
gsm <- splitq(grep("^!Sample_geo_accession", hdr, value = TRUE))[-1]
charL <- grep("^!Sample_characteristics_ch1", hdr, value = TRUE)
getchar <- function(key) {
  for (cl in charL) {
    v <- splitq(cl)[-1]
    if (any(grepl(paste0("^", key), v, ignore.case = TRUE)))
      return(trimws(sub(paste0("^", key, ":?\\s*"), "", v, ignore.case = TRUE)))
  }
  rep(NA_character_, length(gsm))
}
ext_pheno <- data.table(gsm = gsm, sex = toupper(substr(getchar("gender"), 1, 1)), disease = getchar("disease state"))
ext_pheno[, group := ifelse(grepl("rheumatoid", disease, ignore.case = TRUE), "RA", "Control")]

idat_files <- list.files(IDAT_DIR, pattern = "_(Grn|Red)\\.idat\\.gz$", full.names = TRUE)
basenames_full <- unique(sub("_(Grn|Red)\\.idat\\.gz$", "", idat_files))
targets <- data.frame(Basename = basenames_full, gsm = sub("_.*$", "", basename(basenames_full)))
targets <- merge(targets, ext_pheno, by = "gsm", sort = FALSE)

log("reading GSE111942 IDATs into RGChannelSet")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- targets$gsm
log(sprintf("RGChannelSet: %d probes/controls x %d samples", nrow(rgset), ncol(rgset)))
log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_full <- getBeta(mset)
log(sprintf("full beta matrix: %d probes x %d samples", nrow(beta_full), ncol(beta_full)))
rm(rgset); gc()

stopifnot(identical(colnames(beta_full), targets$gsm))
saveRDS(list(beta = beta_full, pheno = ext_pheno), file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
log("saved gse111942_external_fullbeta.rds")
log("DONE.")
