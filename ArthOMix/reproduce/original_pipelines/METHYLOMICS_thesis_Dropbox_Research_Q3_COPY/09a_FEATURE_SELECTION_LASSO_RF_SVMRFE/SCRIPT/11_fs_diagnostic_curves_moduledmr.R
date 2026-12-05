#!/usr/bin/env Rscript
# 11_fs_diagnostic_curves_moduledmr.R -- the three selector diagnostics of the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

one <- function(SEX_LVL, SEX_LABEL, split_file) {
  obj <- readRDS(file.path(DIR$proc, sprintf("fs_objects_%s_moduledmr.rds", SEX_LABEL)))
  ph <- droplevels(pheno[sex == SEX_LVL][readRDS(split_file)[fold == "train"], on = "gsm"])
  stopifnot(identical(ph$gsm, obj$train_gsm))
  X <- build_feature_matrix(beta, ph, obj$cpgs); y <- ph$group
  majority <- obj$votes[n_votes >= 2, cpg]
  log(sprintf("%s: X %d x %d, majority panel %d", SEX_LABEL, nrow(X), ncol(X), length(majority)))

  set.seed(PARAM$seed + 1)
  cv <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10, type.measure = "deviance")
  fwrite(data.table(log_lambda = base::log(cv$lambda), deviance = cv$cvm, cvsd = cv$cvsd, nzero = cv$nzero,
                    is_lambda_min = cv$lambda == cv$lambda.min, is_lambda_1se = cv$lambda == cv$lambda.1se),
         file.path(DIR$tab, sprintf("lasso_cv_curve_%s_moduledmr.csv", SEX_LABEL)))
  bp <- as.matrix(cv$glmnet.fit$beta); ll <- base::log(cv$glmnet.fit$lambda)
  path <- data.table(cpg = rep(rownames(bp), times = ncol(bp)), log_lambda = rep(ll, each = nrow(bp)), coef = as.vector(bp))
  fwrite(path[coef != 0 | cpg %in% obj$votes[in_LASSO == TRUE, cpg]], file.path(DIR$tab, sprintf("lasso_path_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: LASSO lambda.min %.4f (%d nonzero at lambda.min)", SEX_LABEL, cv$lambda.min, cv$nzero[cv$lambda == cv$lambda.min]))

  set.seed(PARAM$seed)
  rf <- randomForest(X[, majority, drop = FALSE], y, importance = TRUE, ntree = 500)
  fwrite(data.table(trees = seq_len(nrow(rf$err.rate)), OOB = rf$err.rate[, "OOB"], Control = rf$err.rate[, "Control"], RA = rf$err.rate[, "RA"]),
         file.path(DIR$tab, sprintf("rf_oob_curve_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: panel forest OOB %.3f", SEX_LABEL, rf$err.rate[nrow(rf$err.rate), "OOB"]))
}
one("F", "female", F$split_female_rds)
one("M", "male",   F$split_male_rds)
log("DONE")
