#!/usr/bin/env Rscript
# 13_lbr_moduledmr_selector_diagnostics.R -- the Boruta and RFE diagnostics of the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
DIR$tab <- file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE", "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

one <- function(SEX_LVL, SEX_LABEL, split_file) {
  obj <- readRDS(file.path(DIR$proc, sprintf("fs_objects_%s_lbr_moduledmr.rds", SEX_LABEL)))
  ph <- droplevels(pheno[sex == SEX_LVL][readRDS(split_file)[fold == "train"], on = "gsm"])
  stopifnot(identical(ph$gsm, obj$train_gsm))
  X <- build_feature_matrix(beta, ph, obj$cpgs); y <- ph$group
  log(sprintf("%s: X %d x %d", SEX_LABEL, nrow(X), ncol(X)))

  a <- fread(file.path(DIR$tab, sprintf("lasso_selection_frequency_%s_lbr_moduledmr.csv", SEX_LABEL))); b <- fread(fs_tab(sprintf("lasso_selection_frequency_%s_moduledmr.csv", SEX_LABEL)))
  stopifnot("LASSO frequencies differ between the two designs" = isTRUE(all.equal(a[order(cpg)], b[order(cpg)])))
  log(sprintf("%s: CHECK LASSO selection frequencies identical in the LASSO/RF/SVM-RFE and LASSO/Boruta/RFE designs", SEX_LABEL))

  bo <- sel_boruta(X, y, seed = PARAM$seed)
  stopifnot("Boruta refit does not reproduce the saved confirmed set" = setequal(bo$selected, obj$boruta$selected),
            "Boruta refit does not reproduce the saved tentative set" = setequal(bo$tentative, obj$boruta$tentative))
  log(sprintf("%s: Boruta refit reproduces the saved decisions (%d confirmed, %d tentative)", SEX_LABEL, length(bo$selected), length(bo$tentative)))
  st <- as.data.table(Boruta::attStats(bo$boruta), keep.rownames = "cpg")
  fwrite(st[order(-medianImp)], file.path(DIR$tab, sprintf("boruta_importance_%s_lbr_moduledmr.csv", SEX_LABEL)))
  sh <- as.data.table(bo$boruta$ImpHistory)[, .(shadowMax, shadowMean, shadowMin)]
  fwrite(sh[, lapply(.SD, median, na.rm = TRUE)], file.path(DIR$tab, sprintf("boruta_shadow_%s_lbr_moduledmr.csv", SEX_LABEL)))

  vi <- caret::varImp(obj$rfe$rfe)
  fwrite(data.table(cpg = rownames(vi), importance = vi$Overall)[order(-importance)], file.path(DIR$tab, sprintf("rfe_importance_%s_lbr_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: RFE importance of %d CpGs written", SEX_LABEL, nrow(vi)))
}
one("F", "female", F$split_female_rds)
one("M", "male",   F$split_male_rds)
log("DONE")
