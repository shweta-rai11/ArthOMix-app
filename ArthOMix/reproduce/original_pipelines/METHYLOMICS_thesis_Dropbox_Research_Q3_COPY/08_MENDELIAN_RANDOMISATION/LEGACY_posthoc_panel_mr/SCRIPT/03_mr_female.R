#!/usr/bin/env Rscript
# 03_mr_female.R — Mendelian randomisation on the female majority-vote panel
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(TwoSampleMR); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
SEX_LABEL <- "female"

## ---- 1. load harmonised data, subset to this sex's majority-vote panel ------
harmonised <- readRDS(F$mr_harmonised_rds)
ev <- fread(fs_tab("ensemble_votes_female.csv"))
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
single_snp <- mr_singlesnp(dat)
forest_plots <- mr_forest_plot(single_snp)
cpg_ids <- unique(single_snp$exposure)
stopifnot("forest_plots length does not match the number of distinct CpGs in single_snp -- the positional-order assumption below no longer holds" = length(forest_plots) == length(cpg_ids))

make_single_instrument_plot <- function(cpg_id, snp_row) {
  d <- data.frame(SNP = snp_row$SNP, b = snp_row$b, se = snp_row$se)
  d$lo <- d$b - 1.96 * d$se; d$hi <- d$b + 1.96 * d$se
  ggplot(d, aes(x = b, y = SNP)) +
    geom_vline(xintercept = 0, linetype = "dotted") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.8) +
    geom_point(size = 2.5) +
    labs(x = sprintf("MR effect size for '%s' on RA (Wald ratio)", cpg_id), y = NULL,
         caption = "Single instrument -- no combined estimate to compare against; this CpG's own point is the full MR result.") +
    theme_bw() +
    theme(plot.caption = element_text(hjust = 0, size = 8))
}

n_saved <- 0
for (i in seq_along(cpg_ids)) {
  cpg_id <- cpg_ids[i]
  sub <- single_snp[single_snp$exposure == cpg_id & !grepl("^All", single_snp$SNP), ]
  if (nrow(sub) < 2) {
    p <- make_single_instrument_plot(cpg_id, sub[1, ])
  } else {
    p <- forest_plots[[i]] + ggtitle(NULL)
  }
  ggsave(file.path(DIR$fig, sprintf("mr_forest_%s_%s.png", SEX_LABEL, cpg_id)),
         p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
  n_saved <- n_saved + 1
}
log(sprintf("%s: saved %d per-CpG forest plots (single-instrument CpGs use the custom point-and-CI fallback, not TwoSampleMR's blank placeholder)", SEX_LABEL, n_saved))

log("DONE.")
