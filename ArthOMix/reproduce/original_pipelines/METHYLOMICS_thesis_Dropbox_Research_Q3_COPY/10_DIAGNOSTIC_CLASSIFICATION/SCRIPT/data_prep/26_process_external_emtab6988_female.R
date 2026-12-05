#!/usr/bin/env Rscript
# 26_process_external_emtab6988_female.R -- processes the FEMALE subset of
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
EXT_DIR  <- file.path(DIR$raw, "emtab6988_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

## ---- 1. re-derive basename mapping from the SDRF (same parse as 15_...R) -----
sdrf <- fread(file.path(EXT_DIR, "E-MTAB-6988.sdrf.txt"))
ext_pheno <- unique(sdrf[, .(
  sample_name = `Source Name`, disease = `Characteristics[disease]`,
  family_id = as.character(`Characteristics[family id]`),
  beadchip_id = as.character(`Comment[beadchip_id]`), sentrix_position = `Comment[sentrix_position]`
)])
ext_pheno[, basename := paste(beadchip_id, sentrix_position, sep = "_")]
ext_pheno[, group := factor(ifelse(grepl("rheumatoid", disease, ignore.case = TRUE), "RA", "Control"), levels = c("Control", "RA"))]

## ---- 2. filter to female, chrY-concordant families (15_...R's inference) ----
sex_inf <- fread(file.path(DIR$tab, "emtab6988_sex_inference_all.csv"))
stopifnot(file.exists(file.path(DIR$tab, "emtab6988_sex_inference_all.csv")))
female_pheno <- merge(ext_pheno, sex_inf[, .(sample_name, sex_km)], by = "sample_name")
female_pheno <- droplevels(female_pheno[sex_km == "F"])
fam_sizes <- female_pheno[, .N, by = family_id]
stopifnot("every retained family must have exactly 2 samples (RA + co-twin control)" = all(fam_sizes$N == 2))
log(sprintf("female subset: %d samples, %d families (concordant, chrY-inferred by 15_process_external_emtab6988_male.R)",
            nrow(female_pheno), uniqueN(female_pheno$family_id)))

## ---- 3. read + preprocess only these 134 IDATs -------------------------------
targets <- data.frame(Basename = file.path(IDAT_DIR, female_pheno$basename), basename = female_pheno$basename)
stopifnot(all(file.exists(paste0(targets$Basename, "_Grn.idat"))))
log("reading female IDATs into RGChannelSet")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- female_pheno$sample_name
log(sprintf("RGChannelSet: %d probes/controls x %d samples", nrow(rgset), ncol(rgset)))
log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_ext <- getBeta(mset)
log(sprintf("beta matrix: %d probes x %d samples", nrow(beta_ext), ncol(beta_ext)))
rm(rgset); gc()

## ---- 4. restrict to the female majority-vote panel CpGs (live) --------------
ev_f <- fread(fs_tab("ensemble_votes_female.csv"))
panel_female <- ev_f[n_votes >= 2, cpg]
present_probes <- intersect(panel_female, rownames(beta_ext))
missing_probes <- setdiff(panel_female, present_probes)
if (length(missing_probes) > 0) log(sprintf("WARNING: %d female panel CpG(s) absent: %s", length(missing_probes), paste(missing_probes, collapse = ", ")))
beta_panel <- beta_ext[present_probes, female_pheno$sample_name, drop = FALSE]

saveRDS(list(beta = beta_panel, pheno = female_pheno, panel_female = panel_female, missing_probes = missing_probes),
        file.path(DIR$proc, "emtab6988_external_female_panel.rds"))
fwrite(female_pheno, file.path(DIR$tab, "emtab6988_external_female_pheno.csv"))
log(sprintf("saved external female panel data: %d/%d panel CpGs present, %d samples (%d families)",
            length(present_probes), length(panel_female), ncol(beta_panel), uniqueN(female_pheno$family_id)))
log("DONE.")
