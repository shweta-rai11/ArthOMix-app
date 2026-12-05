#!/usr/bin/env Rscript
# 59_lbr_design_tables.R -- the tables of the SECOND module x DMR design (LASSO + Boruta + RFE
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
TB <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE")
OUT <- file.path(TB, "6_modDMR_LBR"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
STRATA <- c("female", "male", "pooled"); SXL <- c(female = "female", male = "male", pooled = "combined")
EVS <- c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988")
ALG <- c(rf = "Random forest", svm = "SVM", xgboost = "XGBoost", ann = "ANN", knn = "k-NN", logreg = "Logistic regression")
rd <- function(f) if (file.exists(f)) fread(f) else NULL

t1 <- rbindlist(lapply(STRATA, function(s) {
  x <- rd(fs_tab(sprintf("feature_selection_summary_%s_lbr_moduledmr.csv", s))); if (is.null(x)) return(NULL)
  b <- rd(fs_tab(sprintf("boruta_decision_%s_lbr_moduledmr.csv", s)))
  x[, stratum := SXL[[s]]]
  x[method == "Boruta", n_tentative := sum(b$decision == "Tentative")]
  x[, .(stratum, method, n_selected, n_tentative, n_input, n_train)]
}))
fwrite(t1, file.path(OUT, "T1_selection_summary.csv")); log(sprintf("T1: %d rows", nrow(t1)))

for (s in STRATA) {
  v <- rd(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", s))); if (is.null(v)) next
  la <- rd(fs_tab(sprintf("lasso_selection_frequency_%s_lbr_moduledmr.csv", s)))[, .(cpg, lasso_frequency = freq)]
  bi <- rd(fs_tab(sprintf("boruta_importance_%s_lbr_moduledmr.csv", s)))[, .(cpg, boruta_decision = decision, boruta_median_importance = medianImp)]
  ri <- rd(fs_tab(sprintf("rfe_importance_%s_lbr_moduledmr.csv", s)))[, .(cpg, rfe_importance = importance)]
  x <- Reduce(function(a, b) merge(a, b, by = "cpg", all.x = TRUE), list(v[n_votes >= 2], la, bi, ri))
  setorder(x, -n_votes, -boruta_median_importance)
  x[, panel := ifelse(n_votes == 3, "all three (consensus)", "two of three (majority only)")]
  fwrite(x[, .(cpg, gene, panel, in_LASSO, in_Boruta, in_RFE, n_votes, lasso_frequency, boruta_decision, boruta_median_importance, rfe_importance)],
         file.path(OUT, sprintf("T2_panel_cpgs_%s.csv", SXL[[s]]))); log(sprintf("T2 %s: %d CpGs", s, nrow(x)))
}

PANELS <- c(majority = "p11", consensus = "p12")
for (pn in names(PANELS)) {
  pp <- PANELS[[pn]]
  auc <- rbindlist(lapply(STRATA, function(s) { x <- rd(file.path(TB, sprintf("diag_auc_%s_%s.csv", pp, s))); if (!is.null(x)) x[, stratum := SXL[[s]]]; x }), fill = TRUE)
  cpg <- rbindlist(lapply(STRATA, function(s) { x <- rd(file.path(TB, sprintf("diag_cpg_auc_%s_%s.csv", pp, s))); if (!is.null(x)) x[, stratum := SXL[[s]]]; x }), fill = TRUE)
  if (!nrow(auc)) { log(sprintf("no %s results yet", pp)); next }
  fwrite(auc[, .(stratum, algorithm, evaluation, n, n_RA, auc, lo, hi, boot_lo, boot_hi, apparent_full)], file.path(OUT, sprintf("T3_auc_%s.csv", pn)))
  for (s in unique(auc$stratum)) {
    a <- auc[stratum == s]
    w <- rbindlist(lapply(names(ALG), function(al) {
      r <- data.table(Algorithm = ALG[[al]])
      for (e in intersect(EVS, a$evaluation)) { z <- a[algorithm == al & evaluation == e]
        lo <- if (e == "E-MTAB-6988" && !is.na(z$boot_lo)) z$boot_lo else z$lo; hi <- if (e == "E-MTAB-6988" && !is.na(z$boot_hi)) z$boot_hi else z$hi
        r[[e]] <- sprintf("%.3f (%.3f-%.3f)", z$auc, lo, hi) }
      r }))
    fwrite(w, file.path(OUT, sprintf("T3w_auc_%s_%s.csv", pn, s)))
  }
  if (nrow(cpg)) fwrite(cpg[, .(stratum, cpg, direction, Training, `Internal test`, GSE111942, `E-MTAB-6988`)], file.path(OUT, sprintf("T4_single_cpg_auc_%s.csv", pn)))
  log(sprintf("T3/T4 %s: %d AUC rows, %d single-CpG rows", pn, nrow(auc), nrow(cpg)))
}

PAIRS <- list(list(kind = "majority (>= 2 of 3)", lbr = "p11", def = "p1"), list(kind = "all three", lbr = "p12", def = "p10"))
t5 <- rbindlist(lapply(PAIRS, function(pr) rbindlist(lapply(STRATA, function(s) {
  a <- rd(file.path(TB, sprintf("diag_auc_%s_%s.csv", pr$lbr, s))); b <- rd(file.path(TB, sprintf("diag_auc_%s_%s.csv", pr$def, s))); if (is.null(a) || is.null(b)) return(NULL)
  ev <- function(x) x[evaluation %in% EVS, .(median_auc = median(auc), min_auc = min(auc), max_auc = max(auc)), by = evaluation]
  m <- merge(ev(a), ev(b), by = "evaluation", suffixes = c("_LBR", "_default"))
  m[, `:=`(panel = pr$kind, stratum = SXL[[s]], n_cpgs_LBR = uniqueN(readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_%s.rds", pr$lbr, s)))$panel),
           n_cpgs_default = uniqueN(readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_%s.rds", pr$def, s)))$panel))]
  m[, delta_median := median_auc_LBR - median_auc_default]
  m }))), fill = TRUE)
if (nrow(t5)) { t5[, evaluation := factor(evaluation, levels = EVS)]; setorder(t5, panel, stratum, evaluation)
  fwrite(t5[, .(panel, stratum, evaluation, n_cpgs_LBR, median_auc_LBR, min_auc_LBR, max_auc_LBR, n_cpgs_default, median_auc_default, min_auc_default, max_auc_default, delta_median)],
         file.path(OUT, "T5_comparison_with_default_design.csv")) }
log(sprintf("T5: %d rows. DONE", nrow(t5)))
