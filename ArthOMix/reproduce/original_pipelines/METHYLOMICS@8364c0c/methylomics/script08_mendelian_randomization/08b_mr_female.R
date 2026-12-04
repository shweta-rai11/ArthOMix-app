#!/usr/bin/env Rscript
# =============================================================================
# 08b_mr_female.R — Mendelian randomisation on the female majority-vote panel
# (12 CpGs; script07_ml_feature_selection/tables/ensemble_votes_female.csv,
# n_votes >= 2), using the harmonised cis-mQTL/RA-GWAS dataset built by
# 08_mr_instrument_prep.R.
#
# MR method applied is tiered by how many independent cis-mQTL instruments
# survived clumping for that CpG, NOT run uniformly across all CpGs:
#   n_snp == 1  -> Wald ratio only (no pleiotropy test is possible)
#   n_snp == 2  -> IVW only (Egger/weighted median are not meaningfully
#                  estimable with only 2 instruments -- reported as such,
#                  not silently attempted and left as NA)
#   n_snp >= 3  -> IVW (primary) + MR-Egger + weighted median + weighted mode
#                  + simple mode, plus the full sensitivity suite (MR-Egger
#                  intercept, Cochran's Q, leave-one-out)
# This differs from the eQTL-MR template (e.g. an mQTL-adapted reading of
# Wang et al., Cancer Informatics 2025, PMC12709030, which runs the full
# IVW/Egger/weighted-median/MR-PRESSO suite uniformly): that template
# assumes eQTL-scale instrument counts (often dozens of independent cis
# SNPs per gene). A single CpG's cis-mQTLs are typically far sparser, so
# applying that suite uniformly here would silently produce
# uninterpretable Egger/Q estimates for most CpGs rather than correctly
# reporting them as inapplicable.
#
# Run after 08_mr_instrument_prep.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({ library(data.table); library(TwoSampleMR); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script08_mendelian_randomization")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
SEX_LABEL <- "female"

## ---- 1. load harmonised data, subset to this sex's majority-vote panel ------
harmonised <- readRDS(F$mr_harmonised_rds)
ev <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
panel <- ev[n_votes >= 2, cpg]
dat <- harmonised[harmonised$exposure %in% panel, ]
stopifnot(nrow(dat) > 0)
missing_from_mr <- setdiff(panel, unique(dat$exposure))
if (length(missing_from_mr) > 0) {
  log(sprintf("%s: %d/%d panel CpG(s) have no surviving harmonised instrument, excluded from MR: %s",
              SEX_LABEL, length(missing_from_mr), length(panel), paste(missing_from_mr, collapse = ", ")))
}
n_snp_per_cpg <- as.data.table(table(dat$exposure))
setnames(n_snp_per_cpg, c("cpg", "n_snp"))
log(sprintf("%s: %d/%d panel CpGs carried into MR, instrument counts: %s",
            SEX_LABEL, uniqueN(dat$exposure), length(panel),
            paste(sprintf("%s=%d", n_snp_per_cpg$cpg, n_snp_per_cpg$n_snp), collapse = ", ")))

## ---- 2. tiered MR estimation --------------------------------------------------
tier_methods <- function(n_snp) {
  if (n_snp == 1) return("mr_wald_ratio")
  if (n_snp == 2) return("mr_ivw")
  c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode", "mr_simple_mode")
}

mr_results <- rbindlist(lapply(unique(dat$exposure), function(cpg_id) {
  sub <- dat[dat$exposure == cpg_id, ]
  n_snp <- nrow(sub)
  res <- mr(sub, method_list = tier_methods(n_snp))
  res$n_snp_tier <- n_snp
  as.data.table(res)
}), fill = TRUE)
fwrite(mr_results, file.path(DIR$tab, sprintf("mr_estimates_%s.csv", SEX_LABEL)))
print(mr_results[, .(exposure, method, n_snp_tier, b, se, pval)])

## ---- 3. sensitivity analyses (only for CpGs with >=3 instruments) -------------
cpgs_ge3 <- n_snp_per_cpg[n_snp >= 3, cpg]
if (length(cpgs_ge3) > 0) {
  dat_ge3 <- dat[dat$exposure %in% cpgs_ge3, ]
  het <- as.data.table(mr_heterogeneity(dat_ge3, method_list = c("mr_ivw", "mr_egger_regression")))
  pleio <- as.data.table(mr_pleiotropy_test(dat_ge3))
  loo <- as.data.table(mr_leaveoneout(dat_ge3))
  fwrite(het, file.path(DIR$tab, sprintf("mr_heterogeneity_%s.csv", SEX_LABEL)))
  fwrite(pleio, file.path(DIR$tab, sprintf("mr_pleiotropy_egger_intercept_%s.csv", SEX_LABEL)))
  fwrite(loo, file.path(DIR$tab, sprintf("mr_leaveoneout_%s.csv", SEX_LABEL)))
  log(sprintf("%s: sensitivity suite (Cochran's Q, MR-Egger intercept, leave-one-out) computed for %d CpG(s) with >=3 instruments: %s",
              SEX_LABEL, length(cpgs_ge3), paste(cpgs_ge3, collapse = ", ")))
} else {
  log(sprintf("%s: no CpG reached >=3 independent instruments -- full sensitivity suite not computable for any CpG in this panel; IVW/Wald-ratio point estimates should be read as unadjusted for directional pleiotropy",
              SEX_LABEL))
}
cpgs_1or2 <- n_snp_per_cpg[n_snp < 3, cpg]
if (length(cpgs_1or2) > 0) {
  log(sprintf("%s: %d CpG(s) have <3 instruments and carry no pleiotropy sensitivity check at all (Wald ratio/2-SNP IVW only): %s -- treat these MR estimates as the weakest-evidence tier, no stronger than the single/pair of SNPs they rest on",
              SEX_LABEL, length(cpgs_1or2), paste(cpgs_1or2, collapse = ", ")))
}

## ---- 4. Steiger direction summary (already flagged in 08_mr_instrument_prep) --
steiger_flag <- unique(as.data.table(dat)[, .(SNP, exposure, steiger_dir, steiger_pval)])
fwrite(steiger_flag, file.path(DIR$tab, sprintf("mr_steiger_%s.csv", SEX_LABEL)))

## ---- 5. forest plot (single-SNP estimates + combined estimate per CpG) --------
# Fixed canvas (FIG$w/h/res) and no in-plot title, per this thesis's figure
# convention (config.R) -- captions are written separately.
single_snp <- mr_singlesnp(dat)
forest_plots <- mr_forest_plot(single_snp)
for (cpg_id in names(forest_plots)) {
  p <- forest_plots[[cpg_id]] + ggtitle(NULL)
  ggsave(file.path(DIR$fig, sprintf("mr_forest_%s_%s.png", SEX_LABEL, cpg_id)),
         p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
}
log(sprintf("%s: saved %d per-CpG forest plots", SEX_LABEL, length(forest_plots)))

log("DONE.")
