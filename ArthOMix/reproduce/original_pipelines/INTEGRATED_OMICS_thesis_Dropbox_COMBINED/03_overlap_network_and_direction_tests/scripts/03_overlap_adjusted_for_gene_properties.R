#!/usr/bin/env Rscript
# 03_overlap_adjusted_for_gene_properties.R -- sensitivity analysis of the DEG x DMR overlap test
# (test A of 02_cross_omics_tests.R). Two properties of a gene affect its chance of being called in
# each layer regardless of disease: the number of CpGs tested for it (more CpGs, more chances of a
# region) and its mean expression in blood (weakly expressed genes are rarely called differentially
# expressed). The overlap is therefore re-estimated with adjustment for both, by logistic regression,
# by Cochran-Mantel-Haenszel tests across strata, by permutation of DEG status within strata, among
# genes above the median expression, and with MHC genes excluded.
suppressMessages({library(data.table); library(splines)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- normalizePath(file.path(here, "..", ".."))
fread2 <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)   # Dropbox-safe read
m <- fread2(file.path(root, "03_overlap_network_and_direction_tests/tables/script_output/MASTER_cross_omics_gene_by_sex.csv"))
degdir <- file.path(root, "02_upstream_evidence_layers_chapters_2_and_3/tables/script_output/transcriptomics_chapter_2/02_DIFFERENTIAL_GENE_EXPRESSION/TABLE")
set.seed(20261001); NPERM <- 10000
res <- list(); desc <- list()
orci <- function(fit, term = "E_DEGTRUE") { s <- summary(fit)$coefficients[term, ]; c(exp(s[1]), exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2]), s[4]) }
fis <- function(d) { f <- fisher.test(table(factor(d$E_DEG, c(TRUE, FALSE)), factor(d$M_DMR, c(TRUE, FALSE)))); c(f$estimate, f$conf.int, f$p.value) }
cmh <- function(d, strata) { h <- mantelhaen.test(table(factor(d$E_DEG, c(TRUE, FALSE)), factor(d$M_DMR, c(TRUE, FALSE)), droplevels(strata)), exact = FALSE); c(h$estimate, h$conf.int, h$p.value) }
perm <- function(d, strata) { idx <- split(seq_len(nrow(d)), droplevels(strata)); deg <- d$E_DEG; dmr <- d$M_DMR; obs <- sum(deg & dmr)
  null <- replicate(NPERM, { p <- deg; for (ii in idx) p[ii] <- sample(deg[ii]); sum(p & dmr) })
  list(exp = mean(null), p = (1 + sum(null >= obs)) / (NPERM + 1), lo = quantile(null, .025), hi = quantile(null, .975)) }
add <- function(sex, analysis, d, v, expected = NA_real_, note = "") res[[length(res) + 1]] <<-
  data.table(sex, analysis, n_genes = nrow(d), observed_both = sum(d$E_DEG & d$M_DMR), expected_both = expected, OR = v[1], ci_lo = v[2], ci_hi = v[3], p = v[4], note)

for (sx in c("female", "male")) {
  d <- m[sex == sx & X_both_measured == TRUE]
  ave <- fread2(file.path(degdir, sprintf("DEG_%s_full.csv", sx)))
  ## mean expression is taken from the discovery table; harmonised symbols are matched through the discovery log fold change
  ave[, k := sprintf("%.10f", logFC)]; d[, k := sprintf("%.10f", E_logFC)]; stopifnot(!anyDuplicated(ave$k))
  d <- merge(d, ave[, .(k, AveExpr)], by = "k", all.x = TRUE); stopifnot(!anyNA(d$AveExpr), nrow(d) == 14885)
  d[, lc := log2(M_n_cpgs_tested)]
  d[, cdec := cut(M_n_cpgs_tested, unique(quantile(M_n_cpgs_tested, 0:10 / 10)), include.lowest = TRUE)]
  d[, cq   := cut(M_n_cpgs_tested, unique(quantile(M_n_cpgs_tested, 0:5 / 5)), include.lowest = TRUE)]
  d[, edec := cut(AveExpr, quantile(AveExpr, 0:10 / 10), include.lowest = TRUE, labels = 1:10)]
  d[, joint := interaction(edec, cq, drop = TRUE)]
  desc[[sx]] <- d[, .(sex = sx, n_genes = .N, DEG_rate = mean(E_DEG), DMR_rate = mean(M_DMR), median_cpgs = as.numeric(median(M_n_cpgs_tested))), by = .(expression_decile = edec)][order(expression_decile)]

  add(sx, "0 unadjusted Fisher exact test (as in the chapter)", d, fis(d), sum(d$E_DEG) * sum(d$M_DMR) / nrow(d), "reference")
  add(sx, "1 logistic regression, adjusted for CpGs per gene", d, orci(glm(M_DMR ~ E_DEG + ns(lc, 4), binomial, d)), note = "natural spline of log2 CpGs, 4 df")
  add(sx, "2 logistic regression, adjusted for mean expression", d, orci(glm(M_DMR ~ E_DEG + ns(AveExpr, 4), binomial, d)), note = "natural spline, 4 df")
  add(sx, "3 logistic regression, adjusted for CpGs per gene and mean expression", d, orci(glm(M_DMR ~ E_DEG + ns(lc, 4) + ns(AveExpr, 4), binomial, d)), note = "both splines")
  add(sx, "4 Cochran-Mantel-Haenszel across deciles of CpGs per gene", d, cmh(d, d$cdec), note = sprintf("%d strata", nlevels(droplevels(d$cdec))))
  add(sx, "5 Cochran-Mantel-Haenszel across deciles of mean expression", d, cmh(d, d$edec), note = "10 strata")
  add(sx, "6 Cochran-Mantel-Haenszel across expression decile x CpG quintile", d, cmh(d, d$joint), note = sprintf("%d strata", nlevels(d$joint)))
  p1 <- perm(d, d$cdec);  add(sx, "7 permutation within deciles of CpGs per gene", d, c(NA, NA, NA, p1$p), p1$exp, sprintf("%d permutations; null 95%% range %.0f-%.0f", NPERM, p1$lo, p1$hi))
  p2 <- perm(d, d$joint); add(sx, "8 permutation within expression decile x CpG quintile", d, c(NA, NA, NA, p2$p), p2$exp, sprintf("%d permutations; null 95%% range %.0f-%.0f", NPERM, p2$lo, p2$hi))
  hi <- d[AveExpr > median(AveExpr)]
  add(sx, "9a genes above median expression, unadjusted Fisher", hi, fis(hi), sum(hi$E_DEG) * sum(hi$M_DMR) / nrow(hi))
  add(sx, "9b genes above median expression, adjusted for CpGs per gene", hi, orci(glm(M_DMR ~ E_DEG + ns(lc, 4), binomial, hi)))
  dn <- d[MHC == FALSE | is.na(MHC)]
  add(sx, "10a MHC genes excluded, unadjusted Fisher", dn, fis(dn), sum(dn$E_DEG) * sum(dn$M_DMR) / nrow(dn))
  add(sx, "10b MHC genes excluded, adjusted for CpGs per gene and mean expression", dn, orci(glm(M_DMR ~ E_DEG + ns(lc, 4) + ns(AveExpr, 4), binomial, dn)))
}
res <- rbindlist(res); desc <- rbindlist(desc)
out <- file.path(root, "03_overlap_network_and_direction_tests/tables/script_output")
fwrite(res, file.path(out, "CROSS_OMICS_overlap_adjusted_for_gene_properties.csv"))
fwrite(desc, file.path(out, "CROSS_OMICS_overlap_rates_by_expression_decile.csv"))
options(width = 230); print(res[, .(sex, analysis, n_genes, observed_both, expected_both = round(expected_both, 1), OR = round(OR, 2), ci_lo = round(ci_lo, 2), ci_hi = round(ci_hi, 2), p = signif(p, 2), note)])
print(dcast(desc, expression_decile ~ sex, value.var = c("DEG_rate", "DMR_rate"))[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
