#!/usr/bin/env Rscript
# 62_female_figure_source_tables.R -- source data tables behind the six female figures
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(pROC) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): log() is shadowed elsewhere in this repo

S10  <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
OUT  <- file.path(S10, "TABLE", "FEMALE_figure_source_tables")
PROC <- file.path(ROOT, "data", "processed")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

alg_order <- c("rf", "svm", "xgboost", "ann", "knn", "logreg")
alg_lab   <- c(rf = "Random forest", svm = "SVM", xgboost = "XGBoost", ann = "ANN", knn = "k-NN", logreg = "Logistic regression")
alg_short <- c(rf = "RF", svm = "SVM", xgboost = "XGB", ann = "ANN", knn = "kNN", logreg = "LR")
EVALS     <- c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988")

INDEX <- list()
wcsv <- function(dt, dir, file, fig, panel, what, source) {
  d <- file.path(OUT, dir); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  fwrite(dt, file.path(d, file))
  INDEX[[length(INDEX) + 1]] <<- data.table(figure = fig, panel = panel, file = file.path(dir, file), rows = nrow(dt), content = what, source = source)
}

FS <- file.path(ROOT, c("09a_FEATURE_SELECTION_LASSO_RF_SVMRFE", "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE", "09c_FEATURE_SELECTION_CELLDMC"), "TABLE")
gene_lookup <- function() {
  g <- rbindlist(list(
    fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))[, .(cpg, gene)],
    fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))[, .(cpg, gene)],
    fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "DMP_COMBINED_SVA.csv"))[, .(cpg = probe_id, gene)],
    rbindlist(lapply(list.files(FS, "^ensemble_votes_.*csv$", full.names = TRUE), function(f) fread(f, select = c("cpg", "gene"))))))
  reg <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_combined_significant.csv"))
  g <- rbind(g, reg[, .(cpg = unlist(strsplit(cpgs, ";")), gene = rep(genes, lengths(strsplit(cpgs, ";"))))])
  g <- unique(g[!is.na(gene) & gene != ""], by = "cpg"); setNames(gsub(";", "/", g$gene), g$cpg)
}
GENE <- gene_lookup()
gene_of  <- function(cg) ifelse(cg %in% names(GENE), GENE[cg], "")
n_genes  <- function(cpg) { g <- unique(unlist(strsplit(GENE[cpg[cpg %in% names(GENE)]], "/"))); length(g[!is.na(g) & g != ""]) }

lasso_block <- function(dir, fig) {                                               # LASSO CV curve (identical in both designs)
  cv <- fread(fs_tab("lasso_cv_curve_female_moduledmr.csv")); lm <- cv[is_lambda_min == TRUE]
  wcsv(cv, dir, "panel_a_lasso_cv_curve.csv", fig, "a", "cross-validated deviance (mean, SD) against log(lambda); is_lambda_min marks the red point", "09a/TABLE/lasso_cv_curve_female_moduledmr.csv")
  data.table(panel = "a", selector = "LASSO", printed_on_figure = sprintf("min at %.1f | %d nonzero", lm$log_lambda, lm$nzero), log_lambda_min = lm$log_lambda, deviance_at_min = lm$deviance, n_nonzero_at_lambda_min = lm$nzero)
}

roc_dt <- function(prob, obs, alg) {
  r <- roc(factor(obs, levels = c("Control", "RA")), prob, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
  data.table(algorithm = alg, fpr = 1 - r$specificities, tpr = r$sensitivities, auc_recomputed = as.numeric(auc(r)))[order(fpr, tpr)]
}

diag_figure <- function(pipe, dir, fig, panel_letters) {
  P <- readRDS(file.path(PROC, sprintf("diag_pred_%s_female.rds", pipe))); tab <- copy(P$auc_table)
  tab[, algorithm := factor(algorithm, levels = alg_order)]; setorder(tab, algorithm, evaluation); tab[, algorithm := as.character(algorithm)]
  src_auc <- sprintf("10/TABLE/diag_auc_%s_female.csv", pipe)
  pl <- panel_letters

  ca <- copy(P$cpg_auc); ca[, `:=`(figure_row = NA_integer_, abs_train_minus_0.5 = abs(Training - 0.5))]; setorder(ca, -abs_train_minus_0.5); ca[, figure_row := .I]
  ca[, gene_annotation := gene_of(cpg)]
  setcolorder(ca, c("figure_row", "cpg", "gene_annotation", "direction", "Training", "Internal test", "GSE111942", "E-MTAB-6988"))
  wcsv(ca[, !c("pipeline", "stratum")], dir, sprintf("panel_%s_single_cpg_auc.csv", pl$cpg), fig, pl$cpg, "single-CpG AUC per data set (tile labels are these values to 2 decimals); rows top to bottom as in the figure", sprintf("10/TABLE/diag_cpg_auc_%s_female.csv", pipe))

  ## AUC by set (ladder), only present in the MR and interaction figures
  if (!is.null(pl$ladder)) {
    lad <- dcast(tab[evaluation %in% EVALS], algorithm ~ evaluation, value.var = "auc")[match(alg_order, algorithm), c("algorithm", EVALS), with = FALSE]
    lad[, algorithm_label := alg_lab[algorithm]]
    wcsv(lad, dir, sprintf("panel_%s_auc_by_set.csv", pl$ladder), fig, pl$ladder, "AUC of each algorithm in each evaluation set (one line per algorithm in the figure; x axis Tr, CV, Int, GSE, EM)", src_auc)
  }

  ex <- tab[evaluation %in% c("GSE111942", "E-MTAB-6988")]
  ex[, `:=`(ci_lo_plotted = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), boot_lo, lo), ci_hi_plotted = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_hi), boot_hi, hi),
            ci_method_plotted = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), "family-clustered bootstrap", "analytic (DeLong)"))]
  ex[, algorithm_label := alg_lab[algorithm]]
  ex <- ex[order(match(algorithm, alg_order), evaluation), .(algorithm, algorithm_label, evaluation, n, n_RA, auc, ci_lo_plotted, ci_hi_plotted, ci_method_plotted, analytic_lo = lo, analytic_hi = hi, bootstrap_lo = boot_lo, bootstrap_hi = boot_hi)]
  wcsv(ex, dir, sprintf("panel_%s_external_auc_forest.csv", pl$forest), fig, pl$forest, "external AUC with the interval that is drawn (purple GSE111942, green E-MTAB-6988); analytic and bootstrap intervals both given", src_auc)

  ## ROC panels: AUC of the legend + recomputed curve points
  sets <- list(`Nested CV` = P$nested, `Internal test` = P$internal, GSE111942 = P$external[cohort == "GSE111942"], `E-MTAB-6988` = P$external[cohort == "E-MTAB-6988"])
  letters_roc <- setNames(pl$roc, names(sets))
  pts <- rbindlist(lapply(names(sets), function(e) rbindlist(lapply(alg_order, function(a) { d <- sets[[e]][algorithm == a]; cbind(evaluation = e, panel = letters_roc[[e]], roc_dt(d$prob, d$obs, a)) }))))
  chk <- unique(pts[, .(panel, evaluation, algorithm, auc_recomputed)])
  chk <- merge(chk, tab[, .(evaluation, algorithm, auc_table = auc, n)], by = c("evaluation", "algorithm"))
  chk[, `:=`(abs_difference = abs(auc_recomputed - auc_table), legend_label = sprintf("%s %.2f", alg_short[algorithm], auc_table))]
  chk <- chk[order(match(evaluation, names(sets)), match(algorithm, alg_order))]
  setcolorder(chk, c("panel", "evaluation", "n", "algorithm", "legend_label", "auc_table", "auc_recomputed", "abs_difference"))
  wcsv(chk, dir, sprintf("panel_%s_ROC_auc_legend_and_check.csv", paste(pl$roc, collapse = "")), fig, paste(pl$roc, collapse = ","), "AUC printed in the ROC legends (auc_table) and the same AUC recomputed from the saved predictions (auc_recomputed)", paste(src_auc, "+ data/processed/diag_pred", pipe, "female.rds"))
  pts[, `:=`(fpr = round(fpr, 6), tpr = round(tpr, 6), auc_recomputed = NULL)]
  wcsv(pts, dir, sprintf("panel_%s_ROC_curve_points.csv", paste(pl$roc, collapse = "")), fig, paste(pl$roc, collapse = ","), "points of the ROC curves (1 - specificity, sensitivity) per algorithm and panel", paste("data/processed/diag_pred", pipe, "female.rds"))

  tt <- tab[evaluation %in% EVALS, .(algorithm, evaluation, n, n_RA, auc, analytic_lo = lo, analytic_hi = hi, bootstrap_lo = boot_lo, bootstrap_hi = boot_hi)]
  tt[, `:=`(algorithm_label = alg_lab[algorithm], text_in_figure = sprintf("%.3f (%.3f-%.3f)", auc, analytic_lo, analytic_hi), bold_in_figure = !is.na(analytic_lo) & analytic_lo > 0.5)]
  tt <- tt[order(match(algorithm, alg_order), match(evaluation, EVALS))]
  setcolorder(tt, c("algorithm", "algorithm_label", "evaluation", "n", "n_RA"))
  wcsv(tt, dir, sprintf("panel_%s_auc_table.csv", pl$table), fig, pl$table, "the AUC (95% CI) table; text_in_figure is the printed cell, bold_in_figure = analytic lower limit above 0.5 (E-MTAB-6988 cells print the analytic interval, the forest panel the bootstrap one)", src_auc)
  invisible(list(P = P, tab = tab))
}

## Figure 1: feature selection, LASSO / random forest / SVM-RFE, female row
D1 <- "1_selection_LASSO_forest_SVMRFE"; F1 <- "Fig 1 (feature selection LASSO / forest / SVM-RFE, female)"
sm <- fread(fs_tab("feature_selection_summary_female_moduledmr.csv"))
ann1 <- list(lasso_block(D1, F1))
rf <- fread(fs_tab("rf_importance_female_moduledmr.csv"))[order(-MeanDecreaseGini)][, rank := .I]
rf[, `:=`(relative_gini = MeanDecreaseGini / max(MeanDecreaseGini), kept = MeanDecreaseGini > mean(MeanDecreaseGini), gene_annotation = gene_of(cpg))]
rf_thr <- mean(rf$MeanDecreaseGini)
wcsv(rf[, .(rank, cpg, gene_annotation, MeanDecreaseGini, MeanDecreaseAccuracy, relative_gini, kept)], D1, "panel_b_forest_gini_by_rank.csv", F1, "b", "Gini importance of every CpG of the pool, ranked; kept = Gini above the mean Gini (dashed line)", "09a/TABLE/rf_importance_female_moduledmr.csv")
ann1[[2]] <- data.table(panel = "b", selector = "Random forest", printed_on_figure = sprintf("%d kept", sum(rf$kept)), threshold_mean_gini = rf_thr, threshold_relative = rf_thr / max(rf$MeanDecreaseGini), n_kept = sum(rf$kept))
sv <- fread(fs_tab("svmrfe_rank_female_moduledmr.csv"))[order(rank)]; k <- which.min(sv$cv_error_at_k); sv[, `:=`(is_minimum = rank == k, gene_annotation = gene_of(cpg))]
wcsv(sv[, .(rank, cpg, gene_annotation, cv_error_at_k, is_minimum)], D1, "panel_c_svmrfe_cv_error.csv", F1, "c", "SVM-RFE: CV error when the top-k ranked CpGs are kept (k = rank); is_minimum marks the red point", "09a/TABLE/svmrfe_rank_female_moduledmr.csv")
ann1[[3]] <- data.table(panel = "c", selector = "SVM-RFE", printed_on_figure = sprintf("min at %d | error %.2f", k, sv$cv_error_at_k[k]), k_at_minimum = k, cv_error_at_minimum = sv$cv_error_at_k[k])
wcsv(rbindlist(ann1, fill = TRUE), D1, "panel_a-c_annotations.csv", F1, "a-c", "the numbers printed inside the three panels", "derived from the three panel tables above")
wcsv(sm[, .(method, n_selected, n_input, n_train)], D1, "selection_summary.csv", F1, "-", "CpGs kept by each selector and by their combinations (majority = at least 2 of 3, consensus = all three); pool size and training n", "09a/TABLE/feature_selection_summary_female_moduledmr.csv")
vt1 <- fread(fs_tab("ensemble_votes_female_moduledmr.csv")); vt1[, gene_annotation := gene_of(cpg)]
wcsv(vt1[order(-n_votes, cpg), .(cpg, gene_annotation, in_LASSO, in_RF, in_SVMRFE, n_votes)], D1, "selected_cpgs_by_selector.csv", F1, "-", "every CpG kept by at least one selector, which selectors kept it (feeds the Venn diagram of figure 3)", "09a/TABLE/ensemble_votes_female_moduledmr.csv")

## Figure 2: feature selection, LASSO / Boruta / RFE, female row
D2 <- "2_selection_LASSO_Boruta_RFE"; F2 <- "Fig 2 (feature selection LASSO / Boruta / RFE, female)"
sm2 <- fread(fs_tab("feature_selection_summary_female_lbr_moduledmr.csv"))
ann2 <- list(lasso_block(D2, F2))
bo <- fread(fs_tab("boruta_importance_female_lbr_moduledmr.csv"))[order(-medianImp)][, rank := .I][, gene_annotation := gene_of(cpg)]
bsh <- fread(fs_tab("boruta_shadow_female_lbr_moduledmr.csv"))
wcsv(bo[, .(rank, cpg, gene_annotation, medianImp, meanImp, minImp, maxImp, normHits, decision)], D2, "panel_b_boruta_importance_by_rank.csv", F2, "b", "Boruta importance of every CpG of the pool, ranked by median importance; decision = Confirmed / Tentative / Rejected", "09b/TABLE/boruta_importance_female_lbr_moduledmr.csv")
ann2[[2]] <- data.table(panel = "b", selector = "Boruta", printed_on_figure = sprintf("%d confirmed | %d tentative", sum(bo$decision == "Confirmed"), sum(bo$decision == "Tentative")),
                        n_confirmed = sum(bo$decision == "Confirmed"), n_tentative = sum(bo$decision == "Tentative"), n_rejected = sum(bo$decision == "Rejected"), dashed_line_shadowMax = bsh$shadowMax)
rp <- fread(fs_tab("rfe_profile_female_lbr_moduledmr.csv")); k2 <- which.max(rp$Accuracy)
rp[, `:=`(band_lo = Accuracy - AccuracySD, band_hi = Accuracy + AccuracySD, is_maximum = seq_len(.N) == k2)]
wcsv(rp, D2, "panel_c_rfe_cv_accuracy.csv", F2, "c", "RFE (caret, random-forest wrapper): CV accuracy against number of CpGs kept; band = accuracy +/- SD; is_maximum marks the red point", "09b/TABLE/rfe_profile_female_lbr_moduledmr.csv")
ann2[[3]] <- data.table(panel = "c", selector = "RFE", printed_on_figure = sprintf("max at %d | accuracy %.2f", rp$Variables[k2], rp$Accuracy[k2]), k_at_maximum = rp$Variables[k2], cv_accuracy_at_maximum = rp$Accuracy[k2], sd_at_maximum = rp$AccuracySD[k2])
wcsv(rbindlist(ann2, fill = TRUE), D2, "panel_a-c_annotations.csv", F2, "a-c", "the numbers printed inside the three panels", "derived from the three panel tables above")
wcsv(sm2[, .(method, n_selected, n_input, n_train)], D2, "selection_summary.csv", F2, "-", "CpGs kept by each selector and by their combinations; pool size and training n", "09b/TABLE/feature_selection_summary_female_lbr_moduledmr.csv")
vt2 <- fread(fs_tab("ensemble_votes_female_lbr_moduledmr.csv")); vt2[, gene_annotation := gene_of(cpg)]
wcsv(vt2[order(-n_votes, cpg), .(cpg, gene_annotation, in_LASSO, in_Boruta, in_RFE, n_votes)], D2, "selected_cpgs_by_selector.csv", F2, "-", "every CpG kept by at least one selector, which selectors kept it (feeds the Venn diagram of figure 4)", "09b/TABLE/ensemble_votes_female_lbr_moduledmr.csv")

## Figures 3 and 4: consensus panels (Venn + single-CpG AUC + external AUC + ROC + AUC table)
venn_tables <- function(v, cols, nm, dir, fig, src) {
  L <- v[[cols[1]]]; R <- v[[cols[2]]]; S <- v[[cols[3]]]
  reg <- data.table(region = c("selector 1 only", "selector 2 only", "selector 3 only", "selectors 1+2", "selectors 1+3", "selectors 2+3", "all three"),
                    selectors = c(nm[1], nm[2], nm[3], paste(nm[1:2], collapse = " + "), paste(nm[c(1, 3)], collapse = " + "), paste(nm[2:3], collapse = " + "), "all three"),
                    n_cpgs = c(sum(L & !R & !S), sum(!L & R & !S), sum(!L & !R & S), sum(L & R & !S), sum(L & !R & S), sum(!L & R & S), sum(L & R & S)))
  tot <- data.table(selectors = nm, n_cpgs = c(sum(L), sum(R), sum(S)), n_genes_annotation = c(n_genes(v[L, cpg]), n_genes(v[R, cpg]), n_genes(v[S, cpg])))
  wcsv(reg[, .(selectors, n_cpgs)], dir, "panel_a_venn_region_counts.csv", fig, "a", "numbers inside the seven regions of the Venn diagram", src)
  wcsv(tot, dir, "panel_a_venn_set_totals.csv", fig, "a", "CpG and gene counts printed under each selector name (genes = distinct annotated gene symbols)", src)
  invisible(NULL)
}
{ # figure 3
  D3 <- "3_p10_modDMR_all3_LASSO_forest_SVMRFE"; F3 <- "Fig 3 (p10: 11 CpGs picked by all three of LASSO / forest / SVM-RFE)"
  venn_tables(vt1, c("in_LASSO", "in_RF", "in_SVMRFE"), c("LASSO", "Forest", "SVM-RFE"), D3, F3, "09a/TABLE/ensemble_votes_female_moduledmr.csv")
  diag_figure("p10", D3, F3, list(cpg = "b", forest = "c", roc = c("d", "e", "f", "g"), table = "h"))
}
{ # figure 4
  D4 <- "4_p12_modDMR_all3_LASSO_Boruta_RFE"; F4 <- "Fig 4 (p12: 4 CpGs picked by all three of LASSO / Boruta / RFE)"
  venn_tables(vt2, c("in_LASSO", "in_Boruta", "in_RFE"), c("LASSO", "Boruta", "RFE"), D4, F4, "09b/TABLE/ensemble_votes_female_lbr_moduledmr.csv")
  diag_figure("p12", D4, F4, list(cpg = "b", forest = "c", roc = c("d", "e", "f", "g"), table = "h"))
}

## Figure 5: Mendelian randomisation CpGs (no selection)
{
  D5 <- "5_p9_MR_CpGs_no_selection"; F5 <- "Fig 5 (p9: 14 Mendelian-randomisation CpGs, FDR < 0.05)"
  mr <- fread(file.path(ROOT, "08_MENDELIAN_RANDOMISATION", "TABLE", "MR_causal_FDR_female.csv"))[FDR_stratum < 0.05]
  mr <- mr[order(-abs(b))][, figure_row := .I]
  mr[, `:=`(group_in_figure = ifelse(b > 0, "Risk", "Protective"), gene_annotation = ifelse(is.na(gene) | gene == "", gene_of(cpg), gene))]
  wcsv(mr[, .(figure_row, cpg, gene_annotation, chr, pos, in_MHC, method, n_snp, b_log_odds_ratio = b, se, OR, pval, FDR_stratum, group_in_figure, direction, instrument_source)],
       D5, "panel_a_MR_effect.csv", F5, "a", "MR estimate (log odds ratio of RA per unit change in methylation) of every CpG in the model, largest |effect| first; bar colour = group_in_figure", "08/TABLE/MR_causal_FDR_female.csv")
  diag_figure("p9", D5, F5, list(cpg = "b", ladder = "c", forest = "d", roc = c("e", "f", "g", "h"), table = "i"))
}

## Figure 6: sex x RA interaction, female-dominant CpGs (no selection)
{
  D6 <- "6_p5_interaction_CpGs_female_dominant"; F6 <- "Fig 6 (p5: female-dominant sex x RA interaction CpGs)"
  g <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))[dominant_sex == "F"][order(-dbeta_female)][, figure_row := .I]
  wcsv(g[, .(figure_row, cpg, gene_annotation = ifelse(is.na(gene) | gene == "", gene_of(cpg), gene), delta_beta_female_in_figure = dbeta_female, delta_beta_male_grey_bar = dbeta_male, dominant_sex, t, p_raw, p_bacon, fdr_bacon)],
       D6, "panel_a_effect_size.csv", F6, "a", "change in mean beta, RA vs control: orange bar = females (the sex of the model), grey bar = males; the CpGs whose interaction is female-dominant, largest female effect first", "03/TABLE/gene_panel_interaction.csv")
  diag_figure("p5", D6, F6, list(cpg = "b", ladder = "c", forest = "d", roc = c("e", "f", "g", "h"), table = "i"))
}

## Female-only summary tables (the four diagnostic CpG sets)
DES <- data.table(pipe = c("p10", "p12", "p9", "p5"), fig = c(3, 4, 5, 6),
                  cpg_set = c("Module x DMR pool, picked by all three of LASSO / forest / SVM-RFE", "Module x DMR pool, picked by all three of LASSO / Boruta / RFE",
                              "Mendelian-randomisation CpGs (FDR < 0.05)", "Female-dominant sex x RA interaction CpGs"),
                  selection = c("LASSO + random forest + SVM-RFE, consensus", "LASSO + Boruta + RFE, consensus", "none (all MR CpGs)", "none (all female-dominant interaction CpGs)"))
LOAD <- lapply(setNames(DES$pipe, DES$pipe), function(p) readRDS(file.path(PROC, sprintf("diag_pred_%s_female.rds", p))))
DES[, `:=`(n_cpgs = sapply(pipe, function(p) length(LOAD[[p]]$panel)), n_genes_annotation = sapply(pipe, function(p) n_genes(LOAD[[p]]$panel)))]

long <- rbindlist(lapply(DES$pipe, function(p) { t <- copy(LOAD[[p]]$auc_table); t[, design := p]; t }))
long <- merge(long, DES[, .(design = pipe, figure = fig, cpg_set, n_cpgs)], by = "design")
long[, `:=`(algorithm_label = alg_lab[algorithm], ci_analytic = sprintf("%.3f-%.3f", lo, hi), ci_bootstrap = ifelse(is.na(boot_lo), NA_character_, sprintf("%.3f-%.3f", boot_lo, boot_hi)),
            ci_excludes_0.5_analytic = lo > 0.5, ci_excludes_0.5_bootstrap = ifelse(is.na(boot_lo), NA, boot_lo > 0.5), auc_below_0.5 = auc < 0.5)]
distinct <- rbindlist(lapply(DES$pipe, function(p) { P <- LOAD[[p]]
  rbindlist(list(P$train[, .(evaluation = "Training (apparent)", n_distinct_predicted_values = uniqueN(round(prob, 6))), by = algorithm], P$nested[, .(evaluation = "Nested CV", n_distinct_predicted_values = uniqueN(round(prob, 6))), by = algorithm],
                 P$internal[, .(evaluation = "Internal test", n_distinct_predicted_values = uniqueN(round(prob, 6))), by = algorithm], P$external[, .(evaluation = cohort[1], n_distinct_predicted_values = uniqueN(round(prob, 6))), by = .(algorithm, cohort)][, cohort := NULL]))[, design := p] }))
long <- merge(long, distinct, by = c("design", "algorithm", "evaluation"), all.x = TRUE)
long[, few_distinct_predictions := n_distinct_predicted_values <= 5]
long <- long[order(match(design, DES$pipe), match(algorithm, alg_order), match(evaluation, EVALS))]
wcsv(long[, .(figure, design, cpg_set, n_cpgs, algorithm, algorithm_label, evaluation, n, n_RA, auc, analytic_lo = lo, analytic_hi = hi, bootstrap_lo = boot_lo, bootstrap_hi = boot_hi, ci_excludes_0.5_analytic, ci_excludes_0.5_bootstrap, auc_below_0.5, n_distinct_predicted_values, few_distinct_predictions)],
     ".", "FEMALE_summary_all_models_long.csv", "Summary", "-", "every female model: 4 CpG sets x 6 algorithms x 5 evaluation sets, AUC with both intervals", "10/TABLE/diag_auc_{p10,p12,p9,p5}_female.csv")

wide <- dcast(long[evaluation %in% EVALS], figure + design + cpg_set + n_cpgs + algorithm + algorithm_label ~ evaluation, value.var = "auc")
txt <- dcast(long[evaluation %in% EVALS, .(design, algorithm, evaluation, cell = sprintf("%.3f (%s)", auc, ifelse(evaluation == "E-MTAB-6988" & !is.na(ci_bootstrap), ci_bootstrap, ci_analytic)))], design + algorithm ~ evaluation, value.var = "cell")
txt <- merge(unique(long[, .(figure, design, cpg_set, n_cpgs, algorithm, algorithm_label)]), txt, by = c("design", "algorithm"))[order(match(design, DES$pipe), match(algorithm, alg_order))]
setcolorder(txt, c("figure", "design", "cpg_set", "n_cpgs", "algorithm", "algorithm_label", EVALS))
wcsv(txt, ".", "FEMALE_summary_all_models_AUC_CI_text.csv", "Summary", "-", "thesis-style table: AUC (95% CI) per model and evaluation set; E-MTAB-6988 shows the family-clustered bootstrap CI (twins), the other sets the analytic CI", "10/TABLE/diag_auc_{p10,p12,p9,p5}_female.csv")

by_design <- rbindlist(lapply(DES$pipe, function(p) rbindlist(lapply(EVALS, function(e) {
  t <- long[design == p & evaluation == e]; b <- t[which.max(auc)]
  data.table(design = p, evaluation = e, n = t$n[1], n_RA = t$n_RA[1], best_algorithm = b$algorithm_label, best_auc = b$auc, median_auc = median(t$auc), min_auc = min(t$auc), max_auc = max(t$auc),
             n_algorithms_analytic_CI_above_0.5 = sum(t$ci_excludes_0.5_analytic), n_algorithms_bootstrap_CI_above_0.5 = if (all(is.na(t$ci_excludes_0.5_bootstrap))) NA_integer_ else sum(t$ci_excludes_0.5_bootstrap, na.rm = TRUE),
             n_algorithms_auc_below_0.5 = sum(t$auc_below_0.5), n_algorithms_with_5_or_fewer_distinct_predictions = sum(t$few_distinct_predictions, na.rm = TRUE))
}))))
by_design <- merge(DES[, .(design = pipe, figure = fig, cpg_set, selection, n_cpgs, n_genes_annotation)], by_design, by = "design")[order(match(design, DES$pipe), match(evaluation, EVALS))]
wcsv(by_design, ".", "FEMALE_summary_by_design_and_evaluation.csv", "Summary", "-", "per CpG set and evaluation set: best algorithm, median and range of the six AUCs, and how many algorithms have an interval above 0.5 / a point AUC below 0.5", "derived from FEMALE_summary_all_models_long.csv")

hd <- dcast(by_design, figure + design + cpg_set + selection + n_cpgs + n_genes_annotation ~ evaluation, value.var = c("median_auc", "max_auc"))
gap <- long[evaluation %in% c("Nested CV", "Internal test"), .(auc = median(auc)), by = .(design, evaluation)]
gap <- dcast(gap, design ~ evaluation, value.var = "auc")[, .(design, gap_nested_minus_internal_median_auc = `Nested CV` - `Internal test`)]
best_hold <- long[evaluation == "Internal test"][order(-auc), .SD[1], by = design][, .(design, best_internal_algorithm = algorithm_label, best_internal_auc = auc)]
head_tab <- merge(merge(hd, gap, by = "design"), best_hold, by = "design")[order(match(design, DES$pipe))]
wcsv(head_tab, ".", "FEMALE_summary_headline_table.csv", "Summary", "-", "ONE ROW PER FEMALE CpG SET: median and best AUC in each evaluation set, nested-minus-internal gap, best internal-test algorithm (the compact results table for the chapter)", "derived from FEMALE_summary_by_design_and_evaluation.csv")

## feature-selection summary (figures 1 and 2)
fs <- rbind(cbind(design = "LASSO + forest + SVM-RFE (09a)", sm), cbind(design = "LASSO + Boruta + RFE (09b)", sm2), fill = TRUE)
extra <- rbind(data.table(design = "LASSO + forest + SVM-RFE (09a)", method = c("LASSO", "RandomForest", "SVM-RFE"),
                          detail = c(sprintf("lambda.min log %.2f, %d nonzero coefficients", ann1[[1]]$log_lambda_min, ann1[[1]]$n_nonzero_at_lambda_min), sprintf("Gini above mean Gini (relative threshold %.3f)", ann1[[2]]$threshold_relative), sprintf("CV error minimum at k = %d (error %.3f)", ann1[[3]]$k_at_minimum, ann1[[3]]$cv_error_at_minimum))),
               data.table(design = "LASSO + Boruta + RFE (09b)", method = c("LASSO", "Boruta", "RFE"),
                          detail = c(sprintf("lambda.min log %.2f, %d nonzero coefficients", ann2[[1]]$log_lambda_min, ann2[[1]]$n_nonzero_at_lambda_min), sprintf("%d confirmed, %d tentative (only confirmed kept)", ann2[[2]]$n_confirmed, ann2[[2]]$n_tentative), sprintf("CV accuracy maximum at k = %d (accuracy %.3f)", ann2[[3]]$k_at_maximum, ann2[[3]]$cv_accuracy_at_maximum))))
fs <- merge(fs, extra, by = c("design", "method"), all.x = TRUE)[, pct_of_pool := round(100 * n_selected / n_input, 1)][order(design, -n_input)]
wcsv(fs, ".", "FEMALE_summary_feature_selection.csv", "Summary", "-", "female feature selection, both designs: pool, training n, CpGs kept per selector, majority (>=2 of 3) and consensus (all three); detail = what is printed in the panels", "09a/09b feature_selection_summary_female*_moduledmr.csv + the panel tables")

## which CpG is in which female model (for the comparison across sets)
mem <- rbindlist(lapply(DES$pipe, function(p) data.table(cpg = LOAD[[p]]$panel, design = p, member = 1L)))
mem <- dcast(mem, cpg ~ design, value.var = "member", fill = 0L)
for (p in DES$pipe) if (!p %in% names(mem)) mem[, (p) := 0L]
mem[, `:=`(gene_annotation = gene_of(cpg), n_sets = p10 + p12 + p9 + p5)]
setcolorder(mem, c("cpg", "gene_annotation", DES$pipe, "n_sets")); setorder(mem, -n_sets, cpg)
wcsv(mem, ".", "FEMALE_summary_cpg_membership.csv", "Summary", "-", "every CpG used in any of the four female diagnostic models and which models contain it (1 = member)", "predictions files: panel of each model")

## index
IDX <- rbindlist(INDEX); setorder(IDX, figure, panel, file)
fwrite(IDX, file.path(OUT, "00_INDEX_figure_panel_to_csv.csv"))
logmsg(sprintf("wrote %d csv files to %s", nrow(IDX) + 1, OUT))
chk_all <- rbindlist(lapply(list.files(OUT, "ROC_auc_legend_and_check\\.csv$", recursive = TRUE, full.names = TRUE), fread))
logmsg(sprintf("ROC legend check over figures 3-6 (%d curves): largest |table AUC - recomputed AUC| = %.2e; curves differing by more than 0.005: %d",
               nrow(chk_all), max(chk_all$abs_difference), sum(chk_all$abs_difference > 0.005)))
cat("DONE\n")
