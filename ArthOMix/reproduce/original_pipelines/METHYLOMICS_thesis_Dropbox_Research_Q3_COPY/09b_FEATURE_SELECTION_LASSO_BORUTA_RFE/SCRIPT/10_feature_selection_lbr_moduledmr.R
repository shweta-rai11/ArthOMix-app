#!/usr/bin/env Rscript
# 10_feature_selection_lbr_moduledmr.R -- ALTERNATIVE selector ensemble
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CONV_TAB <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

run_sex <- function(SEX_LVL, SEX_LABEL, split_file, conv_file) {
  log(sprintf("=== %s (module x DMR convergence-fed, LASSO/Boruta/RFE) ===", SEX_LABEL))
  ph <- droplevels(pheno[sex == SEX_LVL])
  stopifnot("train/test split not found" = file.exists(split_file))
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  conv <- fread(file.path(CONV_TAB, conv_file))
  cpgs <- conv$cpg[conv$cpg %in% rownames(beta)]
  log(sprintf("%s: %d module x DMR convergence CpGs as selector input (%s)", SEX_LABEL, length(cpgs), conv_file))
  X <- build_feature_matrix(beta, ph, cpgs); y <- ph$group

  las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
  fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s_lbr_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", SEX_LABEL, length(las$selected), ncol(X)))

  bo <- sel_boruta(X, y, seed = PARAM$seed)
  fwrite(bo$decision, file.path(DIR$tab, sprintf("boruta_decision_%s_lbr_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: Boruta confirmed %d/%d (%d tentative)", SEX_LABEL, length(bo$selected), ncol(X), length(bo$tentative)))

  rfe_res <- sel_rfe(X, y, seed = PARAM$seed)
  fwrite(rfe_res$profile, file.path(DIR$tab, sprintf("rfe_profile_%s_lbr_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: RFE selected %d/%d (caret::rfe, RF wrapper, ROC-optimal size=%d)", SEX_LABEL, length(rfe_res$selected), ncol(X), rfe_res$optsize))

  votes <- vote_table_lbr(las$selected, bo$selected, rfe_res$selected)
  suppressMessages(library(ChAMPdata))   ## loaded here, not at script start -- see header
  data("probe.features", package = "ChAMPdata", envir = environment())
  pf <- get("probe.features")
  gene_of <- ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))
  votes[, gene := gene_of]
  setorder(votes, -n_votes, cpg)
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s_lbr_moduledmr.csv", SEX_LABEL)))
  fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s_lbr_moduledmr.csv", SEX_LABEL)))
  summ <- data.table(method = c("LASSO", "Boruta", "RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                     n_selected = c(length(las$selected), length(bo$selected), length(rfe_res$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                     n_input = ncol(X), n_train = nrow(X))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s_lbr_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: module x DMR-fed majority panel (LBR) = %d CpGs | consensus = %d", SEX_LABEL, sum(votes$n_votes >= 2), sum(votes$n_votes == 3)))

  saveRDS(list(lasso = las, boruta = list(selected = bo$selected, tentative = bo$tentative), rfe = rfe_res, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
          file.path(DIR$proc, sprintf("fs_objects_%s_lbr_moduledmr.rds", SEX_LABEL)))
  invisible(votes)
}
run_sex("F", "female", F$split_female_rds, "blue_module_x_dmr_common_probes_female.csv")
run_sex("M", "male",   F$split_male_rds,   "darkgrey_module_x_dmr_common_probes_male.csv")
log("DONE")
