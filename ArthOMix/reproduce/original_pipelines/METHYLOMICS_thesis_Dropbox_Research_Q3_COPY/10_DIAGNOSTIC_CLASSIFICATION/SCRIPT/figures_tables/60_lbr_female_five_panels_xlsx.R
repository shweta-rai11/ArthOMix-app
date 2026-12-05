#!/usr/bin/env Rscript
# 60_lbr_female_five_panels_xlsx.R -- FEMALE_LBR_five_panels_AUC.xlsx
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(openxlsx) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
TB <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE")
OUTDIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "FIGURE", "6_modDMR_LBR", "FEMALE")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
SETS <- data.table(pipe = c("p13", "p14", "p15", "p11", "p12"), sheet = c("1_LASSO", "2_Boruta", "3_RFE", "4_2of3", "5_All3"),
                   panel = c("LASSO only", "Boruta only", "RFE only", "At least 2 of 3", "All three"))
EVS <- c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988")
ALG <- c(rf = "Random forest", svm = "SVM", xgboost = "XGBoost", ann = "ANN", knn = "k-NN", logreg = "Logistic regression")

auc <- rbindlist(lapply(seq_len(nrow(SETS)), function(i) {
  x <- fread(file.path(TB, sprintf("diag_auc_%s_female.csv", SETS$pipe[i])))
  x[, `:=`(panel = SETS$panel[i], n_cpgs = length(readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_female.rds", SETS$pipe[i])))$panel))]
  x }))
auc[, `:=`(ci_lo = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), boot_lo, lo), ci_hi = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_hi), boot_hi, hi))]
auc[, `:=`(evaluation = factor(evaluation, levels = EVS), algorithm_name = ALG[algorithm], panel = factor(panel, levels = SETS$panel))]
setorder(auc, panel, evaluation, algorithm)

votes <- fread(fs_tab("ensemble_votes_female_lbr_moduledmr.csv"))
genes_of <- function(cp) { g <- unique(unlist(strsplit(votes[cpg %in% cp, gene], ";"))); length(g[!is.na(g) & g != ""]) }
panels <- setNames(lapply(SETS$pipe, function(p) readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_female.rds", p)))$panel), SETS$panel)
summ <- rbindlist(lapply(SETS$panel, function(pn) {
  a <- auc[panel == pn]; r <- data.table(Panel = pn, `CpGs` = length(panels[[pn]]), `Genes` = genes_of(panels[[pn]]))
  for (e in EVS) r[[paste("Median AUC,", e)]] <- round(median(a[evaluation == e, auc]), 3)
  for (e in EVS) { z <- a[evaluation == e][which.max(auc)]; r[[paste("Best algorithm,", e)]] <- sprintf("%s (%.3f)", ALG[[z$algorithm]], z$auc) }
  r }))

wide <- function(pn) {
  a <- auc[panel == pn]
  rbindlist(lapply(names(ALG), function(al) { r <- data.table(Algorithm = ALG[[al]])
    for (e in EVS) { z <- a[algorithm == al & evaluation == e]; r[[paste(e, "AUC")]] <- z$auc; r[[paste(e, "CI low")]] <- z$ci_lo; r[[paste(e, "CI high")]] <- z$ci_hi }
    r }))
}
ns <- auc[panel == SETS$panel[1], .(evaluation, n, n_RA)][, .SD[1], by = evaluation]

allc <- unique(unlist(panels))
cp <- votes[cpg %in% allc, .(CpG = cpg, Gene = gene)]
for (i in seq_len(nrow(SETS))) cp[[SETS$panel[i]]] <- ifelse(cp$CpG %in% panels[[SETS$panel[i]]], "yes", "")
cp[, `Selectors (of 3)` := votes[match(CpG, cpg), n_votes]]; setorder(cp, -`Selectors (of 3)`, Gene, CpG)
cpg_auc <- rbindlist(lapply(seq_len(nrow(SETS)), function(i) { x <- fread(file.path(TB, sprintf("diag_cpg_auc_%s_female.csv", SETS$pipe[i]))); x[, Panel := SETS$panel[i]]
  x[, .(Panel, CpG = cpg, Direction = direction, Training, `Internal test`, GSE111942, `E-MTAB-6988`)] }))
long <- auc[, .(Panel = panel, Algorithm = algorithm_name, Evaluation = evaluation, n, n_RA, AUC = auc, `CI low` = ci_lo, `CI high` = ci_hi,
                `CI method` = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), "family-clustered bootstrap", "DeLong"))]

notes <- data.table(Item = c("Cohort", "Candidate pool", "Panels", "Training (apparent)", "Nested CV", "Internal test", "GSE111942 / E-MTAB-6988", "Confidence intervals", "Caution"),
  Description = c("GSE42861 females, n = 491 (253 RA); 70/30 split: 345 training, 146 hold-out.",
                  "864 module x DMR convergence CpGs (female blue module x DMRs); selectors were fitted on the training fold only.",
                  "1 LASSO only: 16 CpGs kept at frequency >= 0.5 over 100 repeated CV fits. 2 Boruta only: 29 confirmed. 3 RFE only: 18 (caret::rfe, random-forest wrapper, optimum by accuracy). 4 at least 2 of 3: 17. 5 all three: 4. Panels 4 and 5 are subsets of the union of 1-3.",
                  "Six algorithms fitted on the training fold and scored on the same samples: an apparent AUC, expected to be near 1 for flexible models; not a performance estimate.",
                  "Out-of-fold probabilities, 10-fold x 5 repeats on all 491 samples, panel fixed. The panel was chosen on the training fold that lies inside these samples, so this AUC is optimistic.",
                  "The training-fold fits scored on the 146 held-out samples: the unbiased internal estimate.",
                  "Fits on all 491 samples scored on external cohorts: GSE111942 (female PBMC, n = 43), E-MTAB-6988 (whole-blood twins, n = 130). Probes missing from a cohort are set to 0.",
                  "DeLong 95% CI; for E-MTAB-6988 a family-clustered bootstrap CI (twin pairs share a family).",
                  "AUC below 0.5 in an external cohort means the direction learned in GSE42861 reverses there."))

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#E8EEF4", border = "bottom", halign = "center", wrapText = TRUE, valign = "center")
num <- createStyle(numFmt = "0.000")
add <- function(name, dt, numcols = integer(0), widths = "auto") {
  addWorksheet(wb, name); writeData(wb, name, dt, headerStyle = hs); freezePane(wb, name, firstRow = TRUE, firstActiveCol = 2)
  if (length(numcols)) addStyle(wb, name, num, rows = 2:(nrow(dt) + 1), cols = numcols, gridExpand = TRUE)
  setColWidths(wb, name, cols = seq_len(ncol(dt)), widths = widths); setRowHeights(wb, name, rows = 1, heights = 32)
}
add("Summary", summ, numcols = 4:8, widths = c(18, 8, 8, rep(14, 5), rep(24, 5)))
add("AUC_all", long, numcols = 6:8, widths = c(18, 20, 20, 8, 8, 9, 9, 9, 28))
for (i in seq_len(nrow(SETS))) {
  w <- wide(SETS$panel[i]); add(SETS$sheet[i], w, numcols = 2:ncol(w), widths = c(20, rep(11, ncol(w) - 1)))
  hdr <- sprintf("%s: %d CpGs. n: %s", SETS$panel[i], length(panels[[SETS$panel[i]]]), paste(sprintf("%s %d (%d RA)", EVS, ns$n[match(EVS, ns$evaluation)], ns$n_RA[match(EVS, ns$evaluation)]), collapse = "; "))
  writeData(wb, SETS$sheet[i], hdr, startRow = nrow(w) + 3, startCol = 1)
}
add("CpGs", cp, widths = c(14, 22, rep(16, 5), 16))
add("Single_CpG_AUC", cpg_auc, numcols = 4:7, widths = c(18, 14, 16, 10, 12, 11, 12))
add("Notes", notes, widths = c(26, 140)); addStyle(wb, "Notes", createStyle(wrapText = TRUE, valign = "top"), rows = 2:(nrow(notes) + 1), cols = 1:2, gridExpand = TRUE)
f <- file.path(OUTDIR, "FEMALE_LBR_five_panels_AUC.xlsx")
saveWorkbook(wb, f, overwrite = TRUE)
log(sprintf("wrote %s (%d sheets)", f, length(names(wb))))
print(summ[, 1:8])
