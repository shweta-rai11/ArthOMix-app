#!/usr/bin/env Rscript
# 05_feature_selection_dmp.R -- alternative candidate source for the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages(library(ChAMPdata))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
DMP_TAB <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE")
N_CANDIDATES <- 1000

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

run_sex <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s (DMP-fed) ===", SEX_LABEL))
  ph <- droplevels(pheno[sex == SEX_LVL])
  stopifnot("train/test split not found" = file.exists(split_file))
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  dmp <- fread(file.path(DMP_TAB, sprintf("dmp_%s_full.csv", SEX_LABEL)))
  setorder(dmp, p_raw)   # top-N by nominal p_raw; 0 CpGs reach fdr_bacon<0.05 in either sex (see header)
  cpgs <- head(dmp$cpg[dmp$cpg %in% rownames(beta)], N_CANDIDATES)
  log(sprintf("%s: top %d DMP CpGs by p_raw as selector input (p_raw range [%.2e, %.2e], min fdr_bacon in this set = %.3f)",
              SEX_LABEL, length(cpgs), dmp$p_raw[1], dmp$p_raw[N_CANDIDATES], min(dmp$fdr_bacon[seq_len(N_CANDIDATES)], na.rm = TRUE)))
  X <- build_feature_matrix(beta, ph, cpgs); y <- ph$group

  las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
  fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s_dmp.csv", SEX_LABEL)))
  log(sprintf("%s: LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", SEX_LABEL, length(las$selected), ncol(X)))

  rf <- sel_rf(X, y, ntree = 1000, seed = PARAM$seed, tune = TRUE)
  fwrite(rf$importance, file.path(DIR$tab, sprintf("rf_importance_%s_dmp.csv", SEX_LABEL)))
  log(sprintf("%s: RF selected %d/%d (Gini > mean %.3f; tuned mtry=%d; OOB=%.3f)", SEX_LABEL, length(rf$selected), ncol(X), rf$gini_cut, rf$mtry, rf$oob))

  sv <- sel_svmrfe(X, y, seed = PARAM$seed, tune = TRUE)
  fwrite(data.table(rank = seq_along(sv$rank), cpg = sv$rank, cv_error_at_k = sv$curve$err), file.path(DIR$tab, sprintf("svmrfe_rank_%s_dmp.csv", SEX_LABEL)))
  log(sprintf("%s: SVM-RFE selected %d/%d (tuned cost=%s; CV-optimal size %d, error %.3f)", SEX_LABEL, length(sv$selected), ncol(X), sv$cost, sv$curve$best, sv$curve$besterr))

  votes <- vote_table(las$selected, rf$selected, sv$selected)
  data("probe.features", package = "ChAMPdata", envir = environment())
  pf <- get("probe.features")
  gene_of <- ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))
  votes[, gene := gene_of]
  votes <- merge(votes, dmp[, .(cpg, dbeta, p_raw, fdr_bacon)], by = "cpg", all.x = TRUE)[order(-n_votes, cpg)]
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s_dmp.csv", SEX_LABEL)))
  fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s_dmp.csv", SEX_LABEL)))
  summ <- data.table(method = c("LASSO", "RandomForest", "SVM-RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                     n_selected = c(length(las$selected), length(rf$selected), length(sv$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                     n_input = ncol(X), n_train = nrow(X))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s_dmp.csv", SEX_LABEL)))
  log(sprintf("%s: DMP-fed majority panel = %d CpGs: %s | consensus = %d", SEX_LABEL, sum(votes$n_votes >= 2), paste(votes[n_votes >= 2, cpg], collapse = ", "), sum(votes$n_votes == 3)))

  saveRDS(list(lasso = las, rf = list(selected = rf$selected, importance = rf$importance, mtry = rf$mtry, oob = rf$oob), svm = sv, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
          file.path(DIR$proc, sprintf("fs_objects_%s_dmp.rds", SEX_LABEL)))
  invisible(votes)
}
run_sex("F", "female", F$split_female_rds)
run_sex("M", "male",   F$split_male_rds)
log("DONE")
