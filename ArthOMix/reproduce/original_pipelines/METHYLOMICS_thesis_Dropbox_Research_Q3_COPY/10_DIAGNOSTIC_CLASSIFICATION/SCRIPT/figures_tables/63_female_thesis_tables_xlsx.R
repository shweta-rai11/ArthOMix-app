#!/usr/bin/env Rscript
# 63_female_thesis_tables_xlsx.R -- the female diagnostic results tables
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(openxlsx) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): log() is shadowed elsewhere in this repo

SRC <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE", "FEMALE_figure_source_tables")
OUT <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE", "FEMALE_thesis_tables.xlsx")
rd <- function(...) fread(file.path(SRC, ...))
EVALS <- c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988")
DES <- data.table(design = c("p10", "p12", "p9", "p5"), cpg_set = c("Module by DMR, design 1 (LASSO, forest, SVM-RFE)", "Module by DMR, design 2 (LASSO, Boruta, RFE)", "Mendelian randomisation (FDR < 0.05)", "Sex by RA interaction, female-dominant"))
gene_lab <- function(g) ifelse(is.na(g) | g == "", "none annotated", g)

sheets <- list()
## F1 feature selection
fs <- rd("FEMALE_summary_feature_selection.csv")
fs[, design := ifelse(grepl("09a", design), "1 (LASSO, forest, SVM-RFE)", "2 (LASSO, Boruta, RFE)")]
fs[, method := c(LASSO = "LASSO", RandomForest = "Random forest", `SVM-RFE` = "SVM-RFE", Boruta = "Boruta", RFE = "RFE", `Majority (>=2 of 3)` = "At least two of three", `Consensus (all three)` = "All three")[method]]
fs[, ord := match(method, c("LASSO", "Random forest", "SVM-RFE", "Boruta", "RFE", "At least two of three", "All three"))]
sheets[["F1 feature selection"]] <- fs[order(design, ord), .(Design = design, Selector = method, `CpGs retained` = n_selected, `% of 864` = pct_of_pool, `Pool` = n_input, `Training n` = n_train, Rule = detail)]

## F2 consensus CpGs by design
v1 <- rd("1_selection_LASSO_forest_SVMRFE", "selected_cpgs_by_selector.csv")[n_votes == 3]
v2 <- rd("2_selection_LASSO_Boruta_RFE", "selected_cpgs_by_selector.csv")
f2 <- v1[, .(CpG = cpg, `Nearest gene (annotation only)` = gene_lab(gene_annotation), `Design 1 (all three)` = "yes")]
v2[, d2 := if (n_votes == 3) "yes" else paste(c("LASSO", "Boruta", "RFE")[c(in_LASSO, in_Boruta, in_RFE)], collapse = " and "), by = cpg]
f2 <- merge(f2, v2[, .(CpG = cpg, d2)], by = "CpG", all.x = TRUE)
f2[is.na(d2) | d2 == "", d2 := "no"]; setnames(f2, "d2", "Design 2")
sheets[["F2 consensus CpGs"]] <- f2[order(-(`Design 2` == "yes"), CpG)]

## F3 overview
bd <- rd("FEMALE_summary_by_design_and_evaluation.csv")
bd[, n_above := ifelse(evaluation == "E-MTAB-6988", n_algorithms_bootstrap_CI_above_0.5, n_algorithms_analytic_CI_above_0.5)]
bd[, cell := sprintf("%.3f (%.3f to %.3f); %d", median_auc, min_auc, max_auc, n_above)]
f3 <- dcast(bd, design + n_cpgs ~ evaluation, value.var = "cell")[match(DES$design, design)]
f3 <- cbind(DES[, .(`CpG set` = cpg_set)], f3[, c("n_cpgs", EVALS), with = FALSE]); setnames(f3, "n_cpgs", "CpGs")
sheets[["F3 overview"]] <- f3

## F4 AUC (CI) all algorithms; bold flag as a column
lg <- rd("FEMALE_summary_all_models_long.csv")
lg[, `:=`(lo = ifelse(evaluation == "E-MTAB-6988", bootstrap_lo, analytic_lo), hi = ifelse(evaluation == "E-MTAB-6988", bootstrap_hi, analytic_hi))]
lg[, cell := sprintf("%.3f (%.3f to %.3f)%s", auc, lo, hi, ifelse(lo > 0.5, " *", ""))]
f4 <- dcast(lg, design + algorithm_label ~ evaluation, value.var = "cell")
alg <- c("Random forest", "SVM", "XGBoost", "ANN", "k-NN", "Logistic regression")
f4 <- f4[order(match(design, DES$design), match(algorithm_label, alg))]
f4 <- merge(DES, f4, by = "design", sort = FALSE)[, c("cpg_set", "algorithm_label", EVALS), with = FALSE]
setnames(f4, c("cpg_set", "algorithm_label"), c("CpG set", "Algorithm"))
sheets[["F4 AUC CI all models"]] <- f4
## numeric long version for checking
sheets[["F4 numeric long"]] <- lg[, .(`CpG set` = DES$cpg_set[match(design, DES$design)], Algorithm = algorithm_label, Setting = evaluation, n, n_RA, AUC = auc, `CI low (plotted)` = lo, `CI high (plotted)` = hi, `Analytic low` = analytic_lo, `Analytic high` = analytic_hi, `Bootstrap low` = bootstrap_lo, `Bootstrap high` = bootstrap_hi, `Distinct predicted values` = n_distinct_predicted_values)]

## F5, F6, F8, F10 single-CpG tables
single <- function(dir, file) { x <- rd(dir, file); x[, .(CpG = cpg, `Nearest gene (annotation only)` = gene_lab(gene_annotation), `Direction in RA (training fold)` = sub(" in RA", "", direction), Training = round(Training, 2), `Internal test` = round(`Internal test`, 2), GSE111942 = round(GSE111942, 2), `E-MTAB-6988` = round(`E-MTAB-6988`, 2), `Training (3 dp)` = Training, `Internal test (3 dp)` = `Internal test`, `GSE111942 (3 dp)` = GSE111942, `E-MTAB-6988 (3 dp)` = `E-MTAB-6988`)] }
sheets[["F5 design1 11 CpGs"]] <- single("3_p10_modDMR_all3_LASSO_forest_SVMRFE", "panel_b_single_cpg_auc.csv")
sheets[["F6 design2 4 CpGs"]]  <- single("4_p12_modDMR_all3_LASSO_Boruta_RFE", "panel_b_single_cpg_auc.csv")
## F7 MR estimates
mr <- rd("5_p9_MR_CpGs_no_selection", "panel_a_MR_effect.csv")
sheets[["F7 MR estimates"]] <- mr[, .(CpG = cpg, `Nearest gene (annotation only)` = gene_lab(gene_annotation), Chromosome = sub("chr", "", chr), Position = pos, `In MHC` = ifelse(in_MHC, "yes", "no"), Method = method, `SNPs` = n_snp, `Log odds ratio` = b_log_odds_ratio, SE = se, OR = OR, P = pval, FDR = FDR_stratum, Direction = group_in_figure)]
sheets[["F8 MR 14 CpGs"]] <- single("5_p9_MR_CpGs_no_selection", "panel_b_single_cpg_auc.csv")
## F9 interaction effect sizes
ia <- rd("6_p5_interaction_CpGs_female_dominant", "panel_a_effect_size.csv")
sheets[["F9 interaction effects"]] <- ia[, .(CpG = cpg, `Nearest gene (annotation only)` = gene_lab(gene_annotation), `Delta beta, females` = delta_beta_female_in_figure, `Delta beta, males` = delta_beta_male_grey_bar, `Interaction t` = t, `P (raw)` = p_raw, `P (bacon)` = p_bacon, `FDR (bacon)` = fdr_bacon)]
sheets[["F10 interaction 9 CpGs"]] <- single("6_p5_interaction_CpGs_female_dominant", "panel_b_single_cpg_auc.csv")

## F11 membership + above 0.5 everywhere
mem <- rd("FEMALE_summary_cpg_membership.csv")
allpos <- rbindlist(lapply(c("3_p10_modDMR_all3_LASSO_forest_SVMRFE", "4_p12_modDMR_all3_LASSO_Boruta_RFE", "5_p9_MR_CpGs_no_selection", "6_p5_interaction_CpGs_female_dominant"), function(d) rd(d, "panel_b_single_cpg_auc.csv")[, .(cpg, ok = Training > 0.5 & `Internal test` > 0.5 & GSE111942 > 0.5 & `E-MTAB-6988` > 0.5)]))
allpos <- unique(allpos, by = "cpg")
mem <- merge(mem, allpos, by = "cpg", all.x = TRUE)
yn <- function(x) ifelse(x == 1, "yes", "")
f11 <- mem[, .(CpG = cpg, `Nearest gene (annotation only)` = gene_lab(gene_annotation), `Design 1 (11)` = yn(p10), `Design 2 (4)` = yn(p12), `Mendelian randomisation (14)` = yn(p9), `Interaction (9)` = yn(p5), `Above 0.5 alone in all four settings` = ifelse(ok, "yes", "no"))]
sheets[["F11 CpG membership"]] <- f11[order(-(`Design 2 (4)` == "yes"), -(`Design 1 (11)` == "yes"), -(`Mendelian randomisation (14)` == "yes"), -(`Above 0.5 alone in all four settings` == "yes"), CpG)]

## F12 verdict
hd <- rd("FEMALE_summary_headline_table.csv")
ext_above <- lg[evaluation %in% c("GSE111942", "E-MTAB-6988") & lo > 0.5, .(txt = paste(sprintf("%s in %s", algorithm_label, evaluation), collapse = "; "), n = .N), by = design]
f12 <- merge(hd[, .(design, n_cpgs, best_internal_algorithm, best_internal_auc, gap_nested_minus_internal_median_auc)], ext_above, by = "design", all.x = TRUE)[match(DES$design, design)]
f12[is.na(n), `:=`(n = 0L, txt = "none")]
sheets[["F12 verdict"]] <- data.table(`CpG set` = DES$cpg_set, CpGs = f12$n_cpgs, `Best internal-test AUC` = f12$best_internal_auc, Algorithm = f12$best_internal_algorithm, `Optimism (nested CV minus internal test, median)` = f12$gap_nested_minus_internal_median_auc, `External intervals above 0.5 (of 12)` = f12$n, Which = f12$txt,
                                       Verdict = c("supported internally, not externally", "supported internally, not externally; reversed in GSE111942", "supported internally; weak, inconsistent external support", "marginal internally, not externally"))

## README sheet
readme <- data.table(Sheet = names(sheets), Note = c(
  "Table F1: CpGs retained per selector; pool 864 module x DMR CpGs; training fold n 345",
  "Table F2: the 11 CpGs picked by all three selectors of design 1 and their status in design 2",
  "Table F3: median (range) AUC across six algorithms; the number after the semicolon = algorithms whose 95% interval lies above 0.5 (E-MTAB-6988: family-clustered bootstrap interval)",
  "Table F4: AUC (95% CI) of every algorithm; * = interval above 0.5 (bold in the thesis); E-MTAB-6988 uses the bootstrap interval, which differs from the analytic interval printed inside the figure",
  "Table F4 in numeric form with both intervals and the number of distinct predicted values (5 or fewer = the AUC comes from a near-constant score; interval not informative)",
  "Table F5", "Table F6", "Table F7: MR log odds ratio of RA per unit change in methylation, female stratum", "Table F8", "Table F9: delta beta RA minus control; FDR of the sex x RA interaction after bacon", "Table F10",
  "Table F11: which model contains each CpG; last column = single-CpG AUC above 0.5 in training, internal test, GSE111942 and E-MTAB-6988",
  "Table F12: one-line verdict per model"))
sheets <- c(list(README = readme), sheets)

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#E7E6E6", border = "bottom")
for (nm in names(sheets)) { addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]], headerStyle = hs); setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto"); freezePane(wb, nm, firstRow = TRUE) }
saveWorkbook(wb, OUT, overwrite = TRUE)
logmsg(sprintf("wrote %s (%d sheets)", OUT, length(sheets)))
cat("DONE\n")
