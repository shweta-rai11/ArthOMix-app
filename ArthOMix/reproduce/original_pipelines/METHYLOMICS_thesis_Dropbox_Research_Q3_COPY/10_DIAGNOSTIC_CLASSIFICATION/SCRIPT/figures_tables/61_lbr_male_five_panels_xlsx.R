#!/usr/bin/env Rscript
# 61_lbr_male_five_panels_xlsx.R -- MALE_LBR_five_panels_AUC.xlsx
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(openxlsx) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
TB <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE")
OUTDIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "FIGURE", "6_modDMR_LBR", "MALE")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
SETS <- data.table(pipe = c("p13", "p14", "p15", "p11", "p12"), sheet = c("1_LASSO", "2_Boruta", "3_RFE", "4_2of3", "5_All3"),
                   panel = c("LASSO only", "Boruta only", "RFE only", "At least 2 of 3", "All three"))
EVS <- c("Training (apparent)", "Nested CV", "Internal test", "E-MTAB-6988")
ALG <- c(rf = "Random forest", svm = "SVM", xgboost = "XGBoost", ann = "ANN", knn = "k-NN", logreg = "Logistic regression")
votes <- fread(fs_tab("ensemble_votes_male_lbr_moduledmr.csv")); lasso <- fread(fs_tab("lasso_selection_frequency_male_lbr_moduledmr.csv"))
POOL <- nrow(votes)

panels <- list(`LASSO only` = votes[in_LASSO == TRUE, cpg], `Boruta only` = votes[in_Boruta == TRUE, cpg], `RFE only` = votes[in_RFE == TRUE, cpg],
               `At least 2 of 3` = votes[n_votes >= 2, cpg], `All three` = votes[n_votes == 3, cpg])
SETS[, fitted := file.exists(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_male.rds", pipe)))]
stopifnot(all(SETS$fitted == (lengths(panels) > 0)))             # every non-empty panel has its model, every empty one has none

auc <- rbindlist(lapply(which(SETS$fitted), function(i) {
  x <- fread(file.path(TB, sprintf("diag_auc_%s_male.csv", SETS$pipe[i])))
  x[, `:=`(panel = SETS$panel[i], n_cpgs = length(readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_male.rds", SETS$pipe[i])))$panel))]
  x }))
stopifnot(!"GSE111942" %in% auc$evaluation)                      # male has no GSE111942 samples
auc[, `:=`(ci_lo = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), boot_lo, lo), ci_hi = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_hi), boot_hi, hi))]
auc[, `:=`(evaluation = factor(evaluation, levels = EVS), algorithm_name = ALG[algorithm], panel = factor(panel, levels = SETS$panel))]
setorder(auc, panel, evaluation, algorithm)
degen <- rbindlist(lapply(which(SETS$fitted), function(i) { P <- readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_male.rds", SETS$pipe[i])))
  P$internal[, .(const = uniqueN(prob) == 1), by = algorithm][const == TRUE, .(panel = SETS$panel[i], algorithm)] }))
auc[, degenerate := paste(panel, algorithm) %in% paste(degen$panel, degen$algorithm)]

genes_of <- function(cp) { g <- unique(unlist(strsplit(votes[cpg %in% cp, gene], ";"))); length(g[!is.na(g) & g != ""]) }

summ <- rbindlist(lapply(SETS$panel, function(pn) {
  r <- data.table(Panel = pn, `CpGs` = length(panels[[pn]]), `Genes` = genes_of(panels[[pn]]))
  a <- auc[panel == pn & degenerate == FALSE]
  for (e in EVS) r[[paste("Median AUC,", e)]] <- if (nrow(a)) round(median(a[evaluation == e, auc]), 3) else NA_real_
  for (e in EVS) r[[paste("Best algorithm,", e)]] <- if (nrow(a)) { z <- a[evaluation == e][which.max(auc)]; sprintf("%s (%.3f)", ALG[[z$algorithm]], z$auc) } else "no model (0 CpGs)"
  dg <- degen[panel == pn, algorithm]; r[["Excluded from medians (degenerate fit)"]] <- if (length(dg)) paste(ALG[dg], collapse = ", ") else ""
  r }))

sel <- data.table(Selector = c("LASSO (frequency >= 0.5 over 100 repeated CV fits)", "Boruta (confirmed)", "RFE (caret::rfe, optimum by accuracy)", "At least 2 of 3", "All three", "Union of the three"),
                  `CpGs kept` = c(votes[, sum(in_LASSO)], votes[, sum(in_Boruta)], votes[, sum(in_RFE)], votes[n_votes >= 2, .N], votes[n_votes == 3, .N], votes[in_LASSO | in_Boruta | in_RFE, .N]),
                  `Of candidates` = POOL,
                  Comment = c(sprintf("highest selection frequency %.2f (%s), below the 0.5 threshold", max(lasso$freq), lasso[which.max(freq), cpg]),
                              "", sprintf("RFE keeps the whole pool: cross-validated accuracy rises with subset size, so the accuracy-optimal subset is all %d CpGs", POOL),
                              "the 13 Boruta CpGs (every one of them is also kept by RFE), so this panel is not an independent agreement of two selectors", "LASSO keeps none", "equal to the RFE set"))

wide <- function(pn) {
  a <- auc[panel == pn]
  rbindlist(lapply(names(ALG), function(al) { r <- data.table(Algorithm = ALG[[al]])
    for (e in EVS) { z <- a[algorithm == al & evaluation == e]; r[[paste(e, "AUC")]] <- z$auc; r[[paste(e, "CI low")]] <- z$ci_lo; r[[paste(e, "CI high")]] <- z$ci_hi }
    r }))
}
ns <- auc[, .SD[1], by = evaluation][, .(evaluation, n, n_RA)]

allc <- unique(unlist(panels))
cp <- votes[cpg %in% allc, .(CpG = cpg, Gene = gene)]
for (i in seq_len(nrow(SETS))) cp[[SETS$panel[i]]] <- ifelse(cp$CpG %in% panels[[SETS$panel[i]]], "yes", "")
cp[, `Selectors (of 3)` := votes[match(CpG, cpg), n_votes]]; setorder(cp, -`Selectors (of 3)`, Gene, CpG)
cpg_auc <- rbindlist(lapply(which(SETS$fitted), function(i) { x <- fread(file.path(TB, sprintf("diag_cpg_auc_%s_male.csv", SETS$pipe[i]))); x[, Panel := SETS$panel[i]]
  x[, .(Panel, CpG = cpg, Direction = direction, Training, `Internal test`, `E-MTAB-6988`)] }))
long <- auc[, .(Panel = panel, Algorithm = algorithm_name, Evaluation = evaluation, n, n_RA, AUC = auc, `CI low` = ci_lo, `CI high` = ci_hi,
                `CI method` = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), "family-clustered bootstrap", "DeLong"),
                `Degenerate fit` = ifelse(degenerate, "yes: constant predictions, AUC not meaningful", ""))]

notes <- data.table(Item = c("Cohort", "Candidate pool", "Panels", "Empty panels", "Training (apparent)", "Nested CV", "Internal test", "External", "Confidence intervals", "SVM with 733 CpGs", "ANN with 733 CpGs", "Caution"),
  Description = c(sprintf("GSE42861 males, n = %d (%d RA); 70/30 split: %d training, %d hold-out.", ns[evaluation == "Nested CV", n], ns[evaluation == "Nested CV", n_RA], ns[evaluation == "Training (apparent)", n], ns[evaluation == "Internal test", n]),
                  sprintf("%d module x DMR convergence CpGs (male module x DMRs); selectors were fitted on the training fold only.", POOL),
                  sprintf("1 LASSO only: %d CpGs. 2 Boruta only: %d confirmed. 3 RFE only: %d (the whole pool). 4 at least 2 of 3: %d. 5 all three: %d. Panel 4 is the Boruta set; panel 3 contains every other panel.", length(panels[[1]]), length(panels[[2]]), length(panels[[3]]), length(panels[[4]]), length(panels[[5]])),
                  "Panels 1 and 5 contain no CpG (male LASSO keeps none, so no CpG is picked by all three selectors). No model can be fitted, so they have no ROC and no AUC. Reading 'all' as the union of the three selectors gives the RFE set (panel 3), which is already reported.",
                  "Six algorithms fitted on the training fold and scored on the same samples: an apparent AUC, expected to be near 1 for flexible models; not a performance estimate.",
                  sprintf("Out-of-fold probabilities, 10-fold x 5 repeats on all %d samples, panel fixed. The panel was chosen on the training fold that lies inside these samples, so this AUC is optimistic.", ns[evaluation == "Nested CV", n]),
                  sprintf("The training-fold fits scored on the %d held-out samples: the unbiased internal estimate. With %d hold-out samples the AUC is imprecise (see the CIs).", ns[evaluation == "Internal test", n], ns[evaluation == "Internal test", n]),
                  sprintf("Fits on all %d samples scored on E-MTAB-6988 (whole-blood twins, %d males, %d RA), the only external cohort with male samples: GSE111942 contains females only. Probes missing from a cohort are set to 0.", ns[evaluation == "Nested CV", n], ns[evaluation == "E-MTAB-6988", n], ns[evaluation == "E-MTAB-6988", n_RA]),
                  "DeLong 95% CI; for E-MTAB-6988 a family-clustered bootstrap CI (twin pairs share a family).",
                  "The SVM of the RFE-only panel is degenerate: the kernel grid of the runner (sigma 2^-4 to 1 on 733 standardised inputs) makes the kernel matrix close to the identity, so the hold-out and external predictions are a single constant (AUC exactly 0.500) and the Platt-scaled training probabilities are inverted (apparent AUC 0.000). These values are shown in the tables, flagged, and left out of the medians. A sigma grid scaled to the number of inputs (about 1/733) would need a rerun of the panel.",
                  "With 733 inputs nnet's default limit of 1,000 weights is exceeded for 3, 5 and 7 hidden units, so caret could tune the ANN of the RFE-only panel over one hidden unit only (the other grid points return no result). The other five algorithms use their full grids.",
                  "AUC below 0.5 in an external cohort means the direction learned in GSE42861 reverses there."))

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#E8EEF4", border = "bottom", halign = "center", wrapText = TRUE, valign = "center")
num <- createStyle(numFmt = "0.000")
add <- function(name, dt, numcols = integer(0), widths = "auto") {
  addWorksheet(wb, name); writeData(wb, name, dt, headerStyle = hs); freezePane(wb, name, firstRow = TRUE, firstActiveCol = 2)
  if (length(numcols)) addStyle(wb, name, num, rows = 2:(nrow(dt) + 1), cols = numcols, gridExpand = TRUE)
  setColWidths(wb, name, cols = seq_len(ncol(dt)), widths = widths); setRowHeights(wb, name, rows = 1, heights = 32)
}
add("Summary", summ, numcols = 4:7, widths = c(18, 8, 8, rep(14, 4), rep(24, 4), 30))
add("Selection", sel, widths = c(52, 10, 14, 110))
add("AUC_all", long, numcols = 6:8, widths = c(18, 20, 20, 8, 8, 9, 9, 9, 28, 44))
for (i in seq_len(nrow(SETS))) {
  if (SETS$fitted[i]) {
    w <- wide(SETS$panel[i]); add(SETS$sheet[i], w, numcols = 2:ncol(w), widths = c(20, rep(11, ncol(w) - 1)))
    hdr <- sprintf("%s: %d CpGs. n: %s", SETS$panel[i], length(panels[[SETS$panel[i]]]), paste(sprintf("%s %d (%d RA)", EVS, ns$n[match(EVS, ns$evaluation)], ns$n_RA[match(EVS, ns$evaluation)]), collapse = "; "))
    writeData(wb, SETS$sheet[i], hdr, startRow = nrow(w) + 3, startCol = 1)
    dg <- degen[panel == SETS$panel[i], algorithm]
    if (length(dg)) writeData(wb, SETS$sheet[i], sprintf("%s: degenerate fit (constant predictions with %d inputs); its AUCs are not meaningful and are left out of the Summary medians.", paste(ALG[dg], collapse = ", "), length(panels[[SETS$panel[i]]])), startRow = nrow(w) + 4, startCol = 1)
  } else {
    add(SETS$sheet[i], data.table(Algorithm = names(ALG)[0]), widths = 20)
    writeData(wb, SETS$sheet[i], sprintf("%s: no CpG selected (0 of %d candidates), so no model was fitted and there is no ROC or AUC. See the Selection and Notes sheets.", SETS$panel[i], POOL), startRow = 1, startCol = 1)
  }
}
add("CpGs", cp, widths = c(14, 22, rep(16, 5), 16))
add("Single_CpG_AUC", cpg_auc, numcols = 4:6, widths = c(18, 14, 16, 10, 12, 12))
add("Notes", notes, widths = c(26, 140)); addStyle(wb, "Notes", createStyle(wrapText = TRUE, valign = "top"), rows = 2:(nrow(notes) + 1), cols = 1:2, gridExpand = TRUE)
f <- file.path(OUTDIR, "MALE_LBR_five_panels_AUC.xlsx")
saveWorkbook(wb, f, overwrite = TRUE)
log(sprintf("wrote %s (%d sheets)", f, length(names(wb))))
print(summ)
