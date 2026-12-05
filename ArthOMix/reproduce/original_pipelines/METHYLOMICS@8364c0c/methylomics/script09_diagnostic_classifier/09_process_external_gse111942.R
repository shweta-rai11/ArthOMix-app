#!/usr/bin/env Rscript
# =============================================================================
# 09_process_external_gse111942.R -- process GSE111942 raw IDATs (Zhu et al.
# 2019, Ann Rheum Dis, PMID 30297333) into beta values, for use as an
# independent EXTERNAL VALIDATION cohort for the diagnostic classifier
# trained on GSE42861.
#
# Why this dataset, and its real limits (verified directly against GEO, not
# assumed): 25 RA vs 18 healthy control, PBMC, Illumina 450K, raw IDATs
# confirmed downloadable (http://fileserve.mrcieu.ac.uk-style direct FTP,
# ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111942/suppl/GSE111942_RAW.tar).
# Independent Chinese cohort (Soochow University) -- different population
# from GSE42861's Swedish EIRA cohort, which is the point of an external
# validation set. CONFIRMED via direct series-matrix inspection: all 43
# samples are female ("gender: female" on every sample, verified by
# downloading and parsing GSE111942_series_matrix.txt.gz directly, not
# assumed from incomplete per-sample queries). This dataset can therefore
# only serve as external validation for the FEMALE diagnostic panel; no
# adequate public whole-blood/PBMC RA methylation dataset with real male
# representation was found after two independent, exhaustive searches (see
# METHODS_diagnostic_classifier.md for the full account) -- the male panel's
# external-test result is reported as unavailable, not filled with a
# statistically meaningless substitute (the only male-inclusive dataset
# found, GSE121192, has just 3 unique male-RA and 3 unique male-control
# donors).
#
# Unlike GSE42861 (which shipped pre-processed beta values directly in its
# GEO series matrix, see script01_dataload_QC/01_loadandQC.R), GSE111942
# provides ONLY raw IDATs -- no processed beta matrix. This script performs
# the raw-to-beta conversion itself using minfi::preprocessNoob() (Triche et
# al. 2013, Nucleic Acids Res, PMID 23476028), a single-sample-based
# background correction + dye-bias normalization method appropriate for
# processing an external cohort independently of the training data (i.e. it
# does not require or use GSE42861's arrays at all, avoiding any risk of the
# two cohorts' normalizations leaking information into each other).
#
# Run standalone (independent of script01-08); needs
# data/raw/gse111942_external/idat/ (GSE111942_RAW.tar already extracted).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script09_diagnostic_classifier")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

EXT_DIR <- file.path(DIR$raw, "gse111942_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

## ---- 1. phenotype from the series matrix (GEO-provided, not re-derived) -----
# GSM3045494-3045518 = RA patients A01-A25 (n=25); GSM3045519-3045536 =
# healthy controls C01-C18 (n=18); confirmed directly from the series
# matrix's !Sample_title / !Sample_geo_accession / !Sample_characteristics_ch1
# rows (Section 2.GG.1 in METHODS -- not inferred from file order).
mat_gz <- file.path(EXT_DIR, "GSE111942_series_matrix.txt.gz")
stopifnot("GSE111942_series_matrix.txt.gz not found -- download from https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111942/matrix/" = file.exists(mat_gz))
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
ext_pheno <- data.table(
  gsm = gsm,
  sex = toupper(substr(getchar("gender"), 1, 1)),
  disease = getchar("disease state")
)
ext_pheno[, group := ifelse(grepl("rheumatoid", disease, ignore.case = TRUE), "RA", "Control")]
stopifnot(all(ext_pheno$sex == "F"))  # confirmed single-sex dataset; fail loudly if a future re-download ever differs
log(sprintf("GSE111942 phenotype: %d samples, RA=%d Control=%d, all female",
            nrow(ext_pheno), sum(ext_pheno$group == "RA"), sum(ext_pheno$group == "Control")))

## ---- 2. read raw IDATs (minfi) ------------------------------------------------
idat_files <- list.files(IDAT_DIR, pattern = "_(Grn|Red)\\.idat\\.gz$", full.names = TRUE)
stopifnot("no IDAT files found -- extract GSE111942_RAW.tar into data/raw/gse111942_external/idat/ first" = length(idat_files) > 0)
basenames_full <- unique(sub("_(Grn|Red)\\.idat\\.gz$", "", idat_files))
log(sprintf("found %d IDAT sample pairs", length(basenames_full)))
stopifnot(length(basenames_full) == nrow(ext_pheno))

# minfi::read.metharray() accepts gzipped idat directly in current versions;
# basenames must be full paths without the _Grn/_Red.idat.gz suffix.
targets <- data.frame(Basename = basenames_full, gsm = sub("_.*$", "", basename(basenames_full)))
stopifnot(setequal(targets$gsm, ext_pheno$gsm))
targets <- merge(targets, ext_pheno, by = "gsm", sort = FALSE)

log("reading IDATs into RGChannelSet (minfi::read.metharray.exp)")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- targets$gsm
log(sprintf("RGChannelSet: %d probes/controls x %d samples", nrow(rgset), ncol(rgset)))

## ---- 3. preprocessing: Noob background correction + dye-bias normalisation --
# Chosen because it operates per-sample (no reference to a training-cohort
# array), the standard choice for processing an independent validation
# cohort completely separately from the training data's own normalisation
# (script01_dataload_QC used GSE42861's own GEO-submitted, already-processed
# beta values, not a from-scratch normalisation this project performed
# itself -- so there is no single shared normalisation pipeline to literally
# re-run here; Noob is the standard, well-validated choice for this exact
# situation, not an arbitrary pick).
log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_ext <- getBeta(mset)
log(sprintf("beta matrix: %d probes x %d samples", nrow(beta_ext), ncol(beta_ext)))
rm(rgset); gc()

## ---- 4. extract panel CpGs (both sexes' panels, though only female has an --
## outcome label distribution suitable for external validation here) ----------
ev_f <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
ev_m <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
panel_female <- ev_f[n_votes >= 2, cpg]
panel_male   <- ev_m[n_votes >= 2, cpg]
panel_all <- union(panel_female, panel_male)

missing_probes <- setdiff(panel_all, rownames(beta_ext))
if (length(missing_probes) > 0) {
  log(sprintf("WARNING: %d panel CpG(s) not present on this array/after processing, will be NA: %s",
              length(missing_probes), paste(missing_probes, collapse = ", ")))
}
present_probes <- intersect(panel_all, rownames(beta_ext))
beta_panel <- beta_ext[present_probes, , drop = FALSE]
stopifnot(identical(colnames(beta_panel), targets$gsm))

saveRDS(list(beta = beta_panel, pheno = ext_pheno, panel_female = panel_female, panel_male = panel_male),
        file.path(DIR$proc, "gse111942_external_panel.rds"))
fwrite(ext_pheno, file.path(DIR$tab, "gse111942_external_pheno.csv"))
log(sprintf("saved external panel data: %d/%d panel CpGs present, %d samples", length(present_probes), length(panel_all), ncol(beta_panel)))
log("DONE.")
