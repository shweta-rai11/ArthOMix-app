#!/usr/bin/env Rscript
# 02_diagnostic_panels_and_venn.R -- three-way Venn (LASSO / Random Forest /
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages(library(eulerr))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
beta <- readRDS(F$beta_rds); pheno <- load_pheno_fs()

one <- function(SEX_LVL, SEX_LABEL, split_file, sfx) {
  vf <- file.path(DIR$tab, sprintf("ensemble_votes_%s%s.csv", SEX_LABEL, sfx))
  if (!file.exists(vf)) { log(sprintf("skip %s%s (no ensemble_votes file)", SEX_LABEL, sfx)); return(invisible(NULL)) }
  log(sprintf("=== %s%s ===", SEX_LABEL, sfx))
  votes <- fread(vf); obj <- readRDS(file.path(DIR$proc, sprintf("fs_objects_%s%s.rds", SEX_LABEL, sfx)))
  ph <- droplevels(pheno[sex == SEX_LVL][readRDS(split_file)[fold == "train"], on = "gsm"])
  X <- build_feature_matrix(beta, ph, obj$cpgs); y <- ph$group
  lasso <- votes[in_LASSO == TRUE, cpg]; rfs <- votes[in_RF == TRUE, cpg]; svs <- votes[in_SVMRFE == TRUE, cpg]
  majority <- votes[n_votes >= 2, cpg]

  ## Venn
  n12 <- length(intersect(lasso, rfs)); n13 <- length(intersect(lasso, svs)); n23 <- length(intersect(rfs, svs)); n123 <- length(Reduce(intersect, list(lasso, rfs, svs)))
  sizes <- c(LASSO = length(lasso) - n12 - n13 + n123, "Random Forest" = length(rfs) - n12 - n23 + n123, "SVM-RFE" = length(svs) - n13 - n23 + n123,
             "LASSO&Random Forest" = n12 - n123, "LASSO&SVM-RFE" = n13 - n123, "Random Forest&SVM-RFE" = n23 - n123, "LASSO&Random Forest&SVM-RFE" = n123)
  png(file.path(DIR$fig, sprintf("venn_feature_selection_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
  print(plot(venn(sizes), quantities = list(fontsize = 13), fills = list(fill = c("#E69F00", "#009E73", "#56B4E9"), alpha = 0.5), labels = list(fontsize = 15)))
  dev.off()

  ## LASSO representative fit: shrinkage path + coefficient direction
  set.seed(PARAM$seed + 1)
  cv <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10, type.measure = "deviance")
  bp <- as.matrix(cv$glmnet.fit$beta); ll <- base::log(cv$glmnet.fit$lambda)
  png(file.path(DIR$fig, sprintf("lasso_shrinkage_path_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4, 4, 1, 8)); matplot(ll, t(bp), type = "l", lty = 1, col = "grey80", xlab = "log(lambda)", ylab = "Coefficient")
  cols <- rainbow(max(1, length(lasso)))
  for (k in seq_along(lasso)) if (lasso[k] %in% rownames(bp)) lines(ll, bp[lasso[k], ], col = cols[k], lwd = 2)
  abline(v = base::log(cv$lambda.min), lty = 2)
  if (length(lasso)) legend("topright", inset = c(-0.32, 0), legend = lasso, col = cols, lwd = 2, xpd = TRUE, bty = "n", cex = 0.6, title = "Selected CpG")
  dev.off()
  cf <- coef(cv, s = "lambda.min"); cd <- data.table(cpg = lasso, coef_rep_fit = as.numeric(cf[lasso, 1]))[order(coef_rep_fit)]
  fwrite(cd, file.path(DIR$tab, sprintf("lasso_coefficient_direction_%s%s.csv", SEX_LABEL, sfx)))
  if (nrow(cd)) {
    png(file.path(DIR$fig, sprintf("lasso_coefficient_direction_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
    par(mar = c(4, 8, 1, 2)); barplot(cd$coef_rep_fit, horiz = TRUE, names.arg = cd$cpg, las = 1, col = ifelse(cd$coef_rep_fit > 0, "#E69F00", "#0072B2"), cex.names = 0.7, xlab = "LASSO coefficient (representative fit, lambda.min)")
    abline(v = 0); dev.off()
  }

  ## supplementary RF on the final majority panel
  if (length(majority) >= 2) {
    set.seed(PARAM$seed)
    rf <- randomForest(X[, majority, drop = FALSE], y, importance = TRUE, ntree = 500)
    oob <- rf$err.rate[nrow(rf$err.rate), "OOB"]
    log(sprintf("%s%s: supplementary RF on %d-CpG majority panel, OOB=%.3f", SEX_LABEL, sfx, length(majority), oob))
    png(file.path(DIR$fig, sprintf("rf_oob_error_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
    matplot(seq_len(nrow(rf$err.rate)), rf$err.rate, type = "l", lty = c(1, 2, 3), col = c("black", "steelblue", "firebrick"), xlab = "Number of trees", ylab = "Error rate")
    legend("topright", legend = c(sprintf("OOB (overall) final=%.3f", oob), "Control error", "RA error"), col = c("black", "steelblue", "firebrick"), lty = c(1, 2, 3), bty = "n", cex = 0.8); dev.off()
    imp <- as.data.table(importance(rf), keep.rownames = "cpg")[order(-MeanDecreaseGini)]
    fwrite(imp, file.path(DIR$tab, sprintf("rf_panel_importance_%s%s.csv", SEX_LABEL, sfx)))
    png(file.path(DIR$fig, sprintf("rf_panel_importance_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
    par(mar = c(4, 8, 1, 1)); barplot(rev(imp$MeanDecreaseGini), horiz = TRUE, names.arg = rev(imp$cpg), las = 1, cex.names = 0.7, col = "#009E73", xlab = "Mean decrease in Gini (RF on majority panel)"); dev.off()
  } else log(sprintf("%s%s: majority panel has %d CpG(s); supplementary RF skipped", SEX_LABEL, sfx, length(majority)))
}
for (sfx in c("", "_noMHC", "_moduledmr")) { one("F", "female", F$split_female_rds, sfx); one("M", "male", F$split_male_rds, sfx) }
log("DONE")
