#!/usr/bin/env Rscript
# 07_feature_selection_moduledmr_enet.R -- diagnoses and addresses the male
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages(library(ChAMPdata))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

run_sex <- function(SEX_LVL, SEX_LABEL) {
  log(sprintf("=== %s (module x DMR pool, elastic-net LASSO leg) ===", SEX_LABEL))
  fo <- readRDS(file.path(DIR$proc, sprintf("fs_objects_%s_moduledmr.rds", SEX_LABEL)))
  ph <- droplevels(pheno[sex == SEX_LVL])
  ph <- ph[match(fo$train_gsm, ph$gsm)]
  stopifnot(identical(ph$gsm, fo$train_gsm))
  X <- build_feature_matrix(beta, ph, fo$cpgs); y <- ph$group
  log(sprintf("%s: %d candidates, training fold n=%d (%s) -- reusing cached RF (%d) and SVM-RFE (%d) selections",
              SEX_LABEL, length(fo$cpgs), nrow(X), paste(names(table(y)), table(y), sep = "=", collapse = ", "),
              length(fo$rf$selected), length(fo$svm$selected)))

  en <- sel_enet(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed, alpha = 0.5)
  fwrite(en$freq, file.path(DIR$tab, sprintf("enet_selection_frequency_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: elastic net (alpha=0.5) selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min); max frequency achieved = %.2f (LASSO alpha=1 achieved %.2f on the same pool)",
              SEX_LABEL, length(en$selected), ncol(X), max(en$freq$freq), max(fo$lasso$freq$freq)))

  votes <- vote_table(en$selected, fo$rf$selected, fo$svm$selected)
  data("probe.features", package = "ChAMPdata", envir = environment())
  pf <- get("probe.features")
  gene_of <- ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))
  votes[, gene := gene_of]
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s_moduledmr_enet.csv", SEX_LABEL)))
  fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s_moduledmr_enet.csv", SEX_LABEL)))

  # for comparison: what the ORIGINAL (pure-LASSO) votes looked like
  old_votes <- fo$votes
  summ <- data.table(
    method = c("LASSO (alpha=1, original)", "Elastic net (alpha=0.5)", "RandomForest (unchanged)", "SVM-RFE (unchanged)",
               "Majority (>=2 of 3), original LASSO leg", "Majority (>=2 of 3), elastic-net LASSO leg", "Consensus (all three), original", "Consensus (all three), elastic-net"),
    n_selected = c(length(fo$lasso$selected), length(en$selected), length(fo$rf$selected), length(fo$svm$selected),
                   sum(old_votes$n_votes >= 2), sum(votes$n_votes >= 2), sum(old_votes$n_votes == 3), sum(votes$n_votes == 3)))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s_moduledmr_enet.csv", SEX_LABEL)))
  log(sprintf("%s: majority panel (elastic-net leg) = %d CpGs (was %d with pure LASSO) | consensus = %d (was %d)",
              SEX_LABEL, sum(votes$n_votes >= 2), sum(old_votes$n_votes >= 2), sum(votes$n_votes == 3), sum(old_votes$n_votes == 3)))
  invisible(votes)
}

run_sex("F", "female")
run_sex("M", "male")
log("DONE")
