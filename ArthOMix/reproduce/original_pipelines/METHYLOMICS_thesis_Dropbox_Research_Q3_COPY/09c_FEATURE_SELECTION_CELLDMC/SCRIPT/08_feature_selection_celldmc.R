#!/usr/bin/env Rscript
# 08_feature_selection_celldmc.R -- Pipeline 4 feature selection: four
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages({ library(Boruta); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09c_FEATURE_SELECTION_CELLDMC")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CELLDMC_TAB <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION", "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")

run_sex <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s (CellDMC candidate pool) ===", SEX_LABEL))
  ph <- droplevels(pheno[sex == SEX_LVL])
  stopifnot("train/test split not found" = file.exists(split_file))
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  cand <- fread(file.path(CELLDMC_TAB, sprintf("celldmc_candidates_%s.csv", SEX_LABEL)))
  cpgs <- cand$cpg[cand$cpg %in% rownames(beta)]
  log(sprintf("%s: %d CellDMC candidate CpGs as selector input", SEX_LABEL, length(cpgs)))
  X <- build_feature_matrix(beta, ph, cpgs); y <- ph$group

  las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
  fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s_celldmc.csv", SEX_LABEL)))
  log(sprintf("%s: LASSO selected %d/%d", SEX_LABEL, length(las$selected), ncol(X)))

  rf <- sel_rf(X, y, ntree = 1000, seed = PARAM$seed, tune = TRUE)
  fwrite(rf$importance, file.path(DIR$tab, sprintf("rf_importance_%s_celldmc.csv", SEX_LABEL)))
  log(sprintf("%s: RF selected %d/%d (mtry=%d, OOB=%.3f)", SEX_LABEL, length(rf$selected), ncol(X), rf$mtry, rf$oob))

  sv <- sel_svmrfe(X, y, seed = PARAM$seed, tune = TRUE)
  fwrite(data.table(rank = seq_along(sv$rank), cpg = sv$rank, cv_error_at_k = sv$curve$err), file.path(DIR$tab, sprintf("svmrfe_rank_%s_celldmc.csv", SEX_LABEL)))
  log(sprintf("%s: SVM-RFE selected %d/%d (cost=%s, size=%d)", SEX_LABEL, length(sv$selected), ncol(X), sv$cost, sv$curve$best))

  bo <- sel_boruta(X, y, seed = PARAM$seed)
  fwrite(bo$decision, file.path(DIR$tab, sprintf("boruta_decision_%s_celldmc.csv", SEX_LABEL)))
  log(sprintf("%s: Boruta confirmed %d/%d (%d tentative)", SEX_LABEL, length(bo$selected), ncol(X), length(bo$tentative)))

  votes <- vote_table4(las$selected, rf$selected, sv$selected, bo$selected)
  gene_of <- ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))
  votes[, gene := gene_of]
  votes <- merge(votes, cand[, .(cpg, best_celltype, min_p_bacon, n_celltypes_sig)], by = "cpg", all.x = TRUE)[order(-n_votes, cpg)]
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s_celldmc.csv", SEX_LABEL)))
  fwrite(votes[n_votes == 4, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s_celldmc.csv", SEX_LABEL)))
  summ <- data.table(method = c("LASSO", "RandomForest", "SVM-RFE", "Boruta", "Majority (>=3 of 4)", "Consensus (all four)"),
                     n_selected = c(length(las$selected), length(rf$selected), length(sv$selected), length(bo$selected), sum(votes$n_votes >= 3), sum(votes$n_votes == 4)),
                     n_input = ncol(X), n_train = nrow(X))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s_celldmc.csv", SEX_LABEL)))
  log(sprintf("%s: majority panel (>=3/4) = %d CpGs: %s | consensus (4/4) = %d",
              SEX_LABEL, sum(votes$n_votes >= 3), paste(votes[n_votes >= 3, cpg], collapse = ", "), sum(votes$n_votes == 4)))

  saveRDS(list(lasso = las, rf = list(selected = rf$selected, importance = rf$importance, mtry = rf$mtry, oob = rf$oob),
               svm = sv, boruta = list(selected = bo$selected, tentative = bo$tentative), votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
          file.path(DIR$proc, sprintf("fs_objects_%s_celldmc.rds", SEX_LABEL)))
  invisible(votes)
}
run_sex("F", "female", F$split_female_rds)
run_sex("M", "male",   F$split_male_rds)
log("DONE")
