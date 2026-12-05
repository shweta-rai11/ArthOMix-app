#!/usr/bin/env Rscript
# 01_feature_selection.R -- sex-stratified LASSO / Random Forest / SVM-RFE
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
if (!exists("VARIANT")) VARIANT <- ""
sfx <- if (VARIANT == "") "" else paste0("_", VARIANT)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE); dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
MR_TAB <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION", "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

run_sex <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s%s ===", SEX_LABEL, sfx))
  ph <- droplevels(pheno[sex == SEX_LVL])
  stopifnot("train/test split not found -- run 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R first" = file.exists(split_file))
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  fs_in <- fread(file.path(MR_TAB, sprintf("FS_input_%s%s.csv", SEX_LABEL, sfx)))
  cpgs <- fs_in$cpg[fs_in$cpg %in% rownames(beta)]
  log(sprintf("%s: %d MR-prioritised CpGs as selector input (tiers: %s)", SEX_LABEL, length(cpgs), paste(names(table(fs_in$tier)), table(fs_in$tier), sep = "=", collapse = ", ")))
  stopifnot("fewer than 3 MR-prioritised CpGs -- selection is not meaningful" = length(cpgs) >= 3)
  X <- build_feature_matrix(beta, ph, cpgs); y <- ph$group

  ## LASSO
  las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
  fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s%s.csv", SEX_LABEL, sfx)))
  log(sprintf("%s: LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", SEX_LABEL, length(las$selected), ncol(X)))
  ## Random Forest
  rf <- sel_rf(X, y, ntree = 1000, seed = PARAM$seed, tune = TRUE)
  fwrite(rf$importance, file.path(DIR$tab, sprintf("rf_importance_%s%s.csv", SEX_LABEL, sfx)))
  log(sprintf("%s: RF selected %d/%d (Gini > mean %.3f; tuned mtry=%d of %s; OOB=%.3f)", SEX_LABEL, length(rf$selected), ncol(X), rf$gini_cut, rf$mtry, paste(rf$mtry_grid, collapse = "/"), rf$oob))
  ## SVM-RFE
  sv <- sel_svmrfe(X, y, seed = PARAM$seed, tune = TRUE)
  fwrite(data.table(rank = seq_along(sv$rank), cpg = sv$rank, cv_error_at_k = sv$curve$err), file.path(DIR$tab, sprintf("svmrfe_rank_%s%s.csv", SEX_LABEL, sfx)))
  log(sprintf("%s: SVM-RFE selected %d/%d (tuned cost=%s; CV-optimal size %d, error %.3f)", SEX_LABEL, length(sv$selected), ncol(X), sv$cost, sv$curve$best, sv$curve$besterr))

  votes <- vote_table(las$selected, rf$selected, sv$selected)
  votes <- merge(votes, fs_in[, .(cpg, gene, in_MHC, MR_b = b, MR_pval = pval, MR_FDR = FDR_stratum, MR_tier = tier)], by = "cpg", all.x = TRUE)[order(-n_votes, cpg)]
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s%s.csv", SEX_LABEL, sfx)))
  fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s%s.csv", SEX_LABEL, sfx)))
  summ <- data.table(method = c("LASSO", "RandomForest", "SVM-RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                     n_selected = c(length(las$selected), length(rf$selected), length(sv$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                     tuned = c("lambda.min, freq>=0.5/100 repeats", sprintf("mtry=%d, ntree=1000, Gini>mean", rf$mtry), sprintf("cost=%s, size=%d", sv$cost, sv$curve$best), "", ""),
                     n_input = ncol(X), n_train = nrow(X))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s%s.csv", SEX_LABEL, sfx)))
  log(sprintf("%s: majority panel = %d CpGs: %s | consensus = %d", SEX_LABEL, sum(votes$n_votes >= 2), paste(votes[n_votes >= 2, cpg], collapse = ", "), sum(votes$n_votes == 3)))

  ## figures (fixed canvas, no in-plot titles)
  top <- head(las$freq, 30)
  png(file.path(DIR$fig, sprintf("lasso_selection_frequency_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4, 8, 1, 1)); barplot(rev(top$freq), horiz = TRUE, names.arg = rev(top$cpg), las = 1, cex.names = 0.7,
                                   col = ifelse(rev(top$freq) >= 0.5, "#0072B2", "grey75"), xlab = "LASSO selection frequency (100 x 10-fold CV, lambda.min)")
  abline(v = 0.5, lty = 2); dev.off()
  ti <- head(rf$importance, 30)
  png(file.path(DIR$fig, sprintf("rf_importance_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4, 8, 1, 1)); barplot(rev(ti$MeanDecreaseGini), horiz = TRUE, names.arg = rev(ti$cpg), las = 1, cex.names = 0.7,
                                   col = ifelse(rev(ti$MeanDecreaseGini) > rf$gini_cut, "#009E73", "grey75"), xlab = "Random Forest mean decrease in Gini")
  abline(v = rf$gini_cut, lty = 2); dev.off()
  png(file.path(DIR$fig, sprintf("svmrfe_error_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
  plot(sv$curve$k, sv$curve$err, type = "b", pch = 16, xlab = "Number of CpGs retained (SVM-RFE)", ylab = "10-fold CV error")
  abline(v = sv$curve$best, col = "firebrick", lty = 2); dev.off()
  saveRDS(list(lasso = las, rf = list(selected = rf$selected, importance = rf$importance, mtry = rf$mtry, oob = rf$oob), svm = sv, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
          file.path(DIR$proc, sprintf("fs_objects_%s%s.rds", SEX_LABEL, sfx)))
  invisible(votes)
}
run_sex("F", "female", F$split_female_rds)
run_sex("M", "male",   F$split_male_rds)
log("DONE")
