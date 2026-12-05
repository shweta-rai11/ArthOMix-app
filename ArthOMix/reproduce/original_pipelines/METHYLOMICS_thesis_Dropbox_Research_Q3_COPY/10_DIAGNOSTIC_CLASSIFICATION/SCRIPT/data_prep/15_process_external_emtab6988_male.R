#!/usr/bin/env Rscript
# 15_process_external_emtab6988_male.R -- process E-MTAB-6988 raw IDATs
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

EXT_DIR  <- file.path(DIR$raw, "emtab6988_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

## ---- 1. phenotype from the SDRF (ArrayExpress-provided, not re-derived) -------
sdrf_path <- file.path(EXT_DIR, "E-MTAB-6988.sdrf.txt")
stopifnot("E-MTAB-6988.sdrf.txt not found" = file.exists(sdrf_path))
sdrf <- fread(sdrf_path)
stopifnot(all(c("Source Name", "Characteristics[disease]", "Characteristics[family id]",
                "Comment[beadchip_id]", "Comment[sentrix_position]") %in% names(sdrf)))

ext_pheno <- unique(sdrf[, .(
  sample_name = `Source Name`,
  disease     = `Characteristics[disease]`,
  family_id   = as.character(`Characteristics[family id]`),
  beadchip_id = as.character(`Comment[beadchip_id]`),
  sentrix_position = `Comment[sentrix_position]`
)])
ext_pheno[, basename := paste(beadchip_id, sentrix_position, sep = "_")]
ext_pheno[, group := ifelse(grepl("rheumatoid", disease, ignore.case = TRUE), "RA", "Control")]
ext_pheno[, group := factor(group, levels = c("Control", "RA"))]

stopifnot("expected exactly one collapsed row per (sample, basename)" =
            nrow(ext_pheno) == uniqueN(sdrf$`Source Name`),
          "duplicate basenames after collapsing SDRF rows" = !anyDuplicated(ext_pheno$basename))
n_fam <- uniqueN(ext_pheno$family_id)
fam_sizes <- ext_pheno[, .N, by = family_id]
stopifnot("every family id must contain exactly one RA-affected twin + one co-twin control (2 samples)" =
            all(fam_sizes$N == 2))
log(sprintf("E-MTAB-6988 phenotype: %d samples, %d families (twin pairs), RA=%d Control=%d",
            nrow(ext_pheno), n_fam, sum(ext_pheno$group == "RA"), sum(ext_pheno$group == "Control")))

## ---- 2. read raw IDATs (all samples; sex is inferred later, Section 4) ----
idat_files <- list.files(IDAT_DIR, pattern = "_(Grn|Red)\\.idat$", full.names = TRUE)
stopifnot("no IDAT files found -- extract E-MTAB-6988.raw.{1..5}.zip into data/raw/emtab6988_external/idat/ first" =
            length(idat_files) > 0)
basenames_full <- unique(sub("_(Grn|Red)\\.idat$", "", idat_files))
gsm_of <- basename(basenames_full)
stopifnot("not every SDRF sample has an IDAT pair on disk" = all(ext_pheno$basename %in% gsm_of))
log(sprintf("found %d IDAT sample pairs on disk (SDRF expects %d)", length(basenames_full), nrow(ext_pheno)))

targets <- data.frame(Basename = file.path(IDAT_DIR, ext_pheno$basename), basename = ext_pheno$basename)
targets <- merge(targets, ext_pheno, by = "basename", sort = FALSE)

log("reading IDATs into RGChannelSet (minfi::read.metharray.exp)")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- targets$sample_name
log(sprintf("RGChannelSet: %d probes/controls x %d samples", nrow(rgset), ncol(rgset)))

## ---- 3. preprocessNoob (same per-sample method used for GSE111942/GSE121192) --
log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_ext <- getBeta(mset)
log(sprintf("beta matrix: %d probes x %d samples", nrow(beta_ext), ncol(beta_ext)))
rm(rgset); gc()

## ---- 4. sex inference via chrY methylation (kmeans, 2 clusters) ---------------
anno_full <- readRDS(F$anno_full_rds)
yprobes <- anno_full[chr == "chrY", cpg]; yprobes <- intersect(yprobes, rownames(beta_ext))
stopifnot(length(yprobes) > 50)
ymean <- colMeans(beta_ext[yprobes, , drop = FALSE], na.rm = TRUE)

km <- kmeans(ymean, centers = 2, nstart = 25)
hi <- which.max(tapply(ymean, km$cluster, mean))
sex_km_cluster <- ifelse(km$cluster == hi, "hi", "lo")
sex_km <- ifelse(sex_km_cluster == "hi", "M", "F")  # direction from GSE42861 (see comment above)
names(sex_km) <- names(ymean)

clu_means <- tapply(ymean, sex_km_cluster, mean)
gap <- abs(diff(clu_means)) / mean(range(ymean))
log(sprintf("chrY kmeans: hi-cluster mean=%.4f (n=%d), lo-cluster mean=%.4f (n=%d), relative gap=%.2f",
            clu_means["hi"], sum(sex_km_cluster == "hi"), clu_means["lo"], sum(sex_km_cluster == "lo"), gap))
stopifnot("chrY kmeans clusters are not well separated -- sex inference unreliable, do not proceed" = gap > 0.3)

ext_pheno[, sex_km := sex_km[sample_name]]
fam_sex <- ext_pheno[, .(n_M = sum(sex_km == "M"), n_F = sum(sex_km == "F")), by = family_id]
discordant_fam <- fam_sex[n_M > 0 & n_F > 0, family_id]
if (length(discordant_fam) > 0) {
  log(sprintf("WARNING: %d/%d families have chrY-discordant twins (biologically impossible for MZ twins -- excluding these families entirely rather than guessing which twin's call is right): %s",
              length(discordant_fam), n_fam, paste(discordant_fam, collapse = ", ")))
  ext_pheno <- ext_pheno[!family_id %in% discordant_fam]
}
male_fam <- fam_sex[n_M == 2, family_id]
n_male_fam <- length(male_fam)
log(sprintf("inferred %d male twin pairs (%d samples) out of %d concordant families (expected ~12 pairs per Webster et al. 2018 Table 1, 79-67=12)",
            n_male_fam, n_male_fam * 2, nrow(fam_sex) - length(discordant_fam)))

fwrite(ext_pheno[, .(sample_name, family_id, group, sex_km)],
       file.path(DIR$tab, "emtab6988_sex_inference_all.csv"))

male_pheno <- droplevels(ext_pheno[family_id %in% male_fam])
stopifnot("male subset must retain exactly one RA + one Control per family" =
            all(male_pheno[, .N, by = .(family_id, group)]$N == 1))
log(sprintf("male subset: %d samples, %d families, RA=%d Control=%d",
            nrow(male_pheno), uniqueN(male_pheno$family_id),
            sum(male_pheno$group == "RA"), sum(male_pheno$group == "Control")))
print(male_pheno[, .(sample_name, family_id, group)][order(family_id, group)])

## ---- 5. extract current male panel CpGs (read live, not cached) ---------------
ev_m <- fread(fs_tab("ensemble_votes_male.csv"))
panel_male <- ev_m[n_votes >= 2, cpg]
missing_probes <- setdiff(panel_male, rownames(beta_ext))
if (length(missing_probes) > 0) {
  log(sprintf("WARNING: %d male panel CpG(s) not present on this array/after processing: %s",
              length(missing_probes), paste(missing_probes, collapse = ", ")))
}
present_probes <- intersect(panel_male, rownames(beta_ext))
beta_panel <- beta_ext[present_probes, male_pheno$sample_name, drop = FALSE]
stopifnot(identical(colnames(beta_panel), male_pheno$sample_name))

saveRDS(list(beta = beta_panel, pheno = male_pheno, panel_male = panel_male,
             missing_probes = missing_probes, n_male_families = n_male_fam),
        file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
fwrite(male_pheno, file.path(DIR$tab, "emtab6988_external_male_pheno.csv"))
log(sprintf("saved external male panel data: %d/%d panel CpGs present, %d samples (%d families)",
            length(present_probes), length(panel_male), ncol(beta_panel), n_male_fam))
log("DONE.")
