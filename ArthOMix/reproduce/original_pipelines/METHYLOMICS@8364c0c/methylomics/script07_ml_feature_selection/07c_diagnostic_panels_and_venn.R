#!/usr/bin/env Rscript
# =============================================================================
# 07c_diagnostic_panels_and_venn.R — three-way consensus Venn (LASSO +
# Boruta + SVM-RFE) and matching diagnostic figures, styled to a reference
# figure format the user supplied (a different, unrelated transcriptomics
# chapter). In that reference, the Venn's three circles are LASSO/Boruta/
# SVM-RFE; Random Forest is a SUPPLEMENTARY diagnostic model fit only on
# the final selected panel, not a fourth/replacement selection method. An
# earlier version of this stage's third method briefly swapped in RF as an
# independent selector in place of SVM-RFE; that design is not used here,
# for exactly this reason.
#
# Nothing is recomputed for LASSO, Boruta, or SVM-RFE here: all three are
# read directly from 07_feature_selection_female.R / 07b_feature_selection_
# male.R's saved output (lasso_selection_frequency_{sex}.csv,
# boruta_decisions_{sex}.csv, svmrfe_selected_{sex}.csv,
# svmrfe_size_performance_{sex}.csv). This script: (1) builds the
# LASSO+Boruta+SVM-RFE Venn and consensus/vote tables (fast, no modelling),
# (2) builds the SVM-RFE accuracy/error panels from the already-saved
# performance table, and (3) fits ONE new Random Forest (ntree=500) on the
# FINAL panel -- defined here as the majority-vote (>=2 of 3) tier, since
# the strict three-way intersection is a single CpG for female and empty
# for male, too small/degenerate for a meaningful multi-feature RF
# diagnostic -- for the OOB-error and Gini-importance panels, matching the
# reference's "Random forest (N-gene panel)" style.
#
# Run after 07_feature_selection_female.R / 07b_feature_selection_male.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(glmnet); library(randomForest); library(eulerr)
})
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script07_ml_feature_selection")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")

# Feature-selection outputs (tables and figures below) report CpG probe
# IDs only, not gene symbols -- per request, to avoid the mixed
# probe-ID/gene-symbol labelling seen when some CpGs have no annotated
# gene (ChAMPdata::probe.features leaves the gene field empty for
# intergenic probes) and others do.

run_sex <- function(SEX_LVL, SEX_LABEL, candidate_file) {
  logmsg(sprintf("=== %s ===", SEX_LABEL))
  pheno <- readRDS(F$pheno_celltype_rds)
  keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno <- pheno[keep_smoke]
  pheno[, group := factor(group, levels = c("Control", "RA"))]
  pheno[, sex   := factor(sex, levels = c("F", "M"))]
  pheno[, smoking := factor(smoking)]
  ph <- droplevels(pheno[sex == SEX_LVL])

  candidate_cpgs <- fread(candidate_file)$cpg
  beta <- readRDS(F$beta_rds)
  beta <- beta[candidate_cpgs, ph$gsm]

  celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
  ct_means <- sapply(celltypes, function(ct) mean(ph[[ct]]))
  ref_ct <- names(which.max(ct_means))
  adj_ct <- setdiff(celltypes, ref_ct)
  eps <- 1e-6
  beta_c <- pmin(pmax(beta, eps), 1 - eps)
  M <- log2(beta_c / (1 - beta_c))
  null_form <- as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + ")))
  mod0 <- model.matrix(null_form, data = ph)
  fit0 <- limma::lmFit(M, mod0)
  resid_mat <- M - fit0$coefficients %*% t(mod0)
  X <- t(resid_mat)
  y <- ph$group
  logmsg(sprintf("%s: rebuilt feature matrix, %d samples x %d CpGs", SEX_LABEL, nrow(X), ncol(X)))

  ## ==== reuse LASSO / Boruta / SVM-RFE, unchanged throughout ==================
  lasso_selected  <- fread(file.path(DIR$tab, sprintf("lasso_selection_frequency_%s.csv", SEX_LABEL)))[freq >= 0.5, cpg]
  boruta_selected <- fread(file.path(DIR$tab, sprintf("boruta_decisions_%s.csv", SEX_LABEL)))[decision == "Confirmed", cpg]
  svmrfe_selected <- fread(file.path(DIR$tab, sprintf("svmrfe_selected_%s.csv", SEX_LABEL)))$cpg
  logmsg(sprintf("%s: LASSO=%d, Boruta=%d, SVM-RFE=%d (all reused, not recomputed)",
                 SEX_LABEL, length(lasso_selected), length(boruta_selected), length(svmrfe_selected)))

  ## ==== LASSO panels rebuilt with plain CpG-ID labels (no gene symbols) =======
  # Representative single fit only (seed = PARAM$seed + 1), for illustrating
  # shrinkage behaviour and coefficient direction; the reported selected-CpG
  # list above is the 100-repeat majority-frequency result already computed,
  # not re-derived from this single fit.
  set.seed(PARAM$seed + 1)
  rep_fit <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10, type.measure = "class")
  rep_beta_path  <- as.matrix(rep_fit$glmnet.fit$beta)
  rep_log_lambda <- log(rep_fit$glmnet.fit$lambda)
  rep_lambda_1se <- rep_fit$lambda.1se
  rep_coef_1se <- coef(rep_fit, s = "lambda.1se")
  stopifnot(!is.null(rep_beta_path), !is.null(rep_log_lambda))
  rm(rep_fit)

  png(file.path(DIR$fig, sprintf("lasso_shrinkage_path_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4, 4, 3, 8))
  # No plot title rendered (project figure convention: captions are written
  # separately, not baked into the image); dotted vertical line marks
  # lambda.1se, coloured curves are the selected CpGs, grey = shrunk to zero.
  matplot(rep_log_lambda, t(rep_beta_path), type = "l", lty = 1, col = "grey80",
          xlab = "log(lambda)", ylab = "Coefficient", main = "")
  sel_colors <- rainbow(length(lasso_selected))
  for (k in seq_along(lasso_selected)) {
    if (lasso_selected[k] %in% rownames(rep_beta_path)) lines(rep_log_lambda, rep_beta_path[lasso_selected[k], ], col = sel_colors[k], lwd = 2)
  }
  abline(v = log(rep_lambda_1se), lty = 2, col = "black")
  legend("topright", inset = c(-0.32, 0), legend = lasso_selected, col = sel_colors, lwd = 2,
         xpd = TRUE, bty = "n", cex = 0.7, title = "Selected CpG")
  dev.off()

  coef_vals <- rep_coef_1se[lasso_selected, 1]
  coef_dt <- data.table(cpg = lasso_selected, coef_rep_fit = coef_vals)
  setorder(coef_dt, coef_rep_fit)
  fwrite(coef_dt, file.path(DIR$tab, sprintf("lasso_coefficient_direction_%s.csv", SEX_LABEL)))
  png(file.path(DIR$fig, sprintf("lasso_coefficient_direction_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4, 8, 3, 2))
  bar_cols <- ifelse(coef_dt$coef_rep_fit > 0, "#E69F00", "#0072B2")
  # Control is the reference level; positive coefficients = up in RA.
  barplot(coef_dt$coef_rep_fit, horiz = TRUE, names.arg = coef_dt$cpg, las = 1, col = bar_cols,
          xlab = "LASSO coefficient (representative fit, lambda.1se)", cex.names = 0.7)
  abline(v = 0, col = "black")
  dev.off()
  logmsg(sprintf("%s: LASSO panels rebuilt with plain CpG-ID labels", SEX_LABEL))

  ## ==== 3-way Venn (LASSO, Boruta, SVM-RFE) + consensus/votes =================
  n12 <- length(intersect(lasso_selected, boruta_selected))
  n13 <- length(intersect(lasso_selected, svmrfe_selected))
  n23 <- length(intersect(boruta_selected, svmrfe_selected))
  n123 <- length(Reduce(intersect, list(lasso_selected, boruta_selected, svmrfe_selected)))
  consensus <- Reduce(intersect, list(lasso_selected, boruta_selected, svmrfe_selected))
  logmsg(sprintf("%s: three-way consensus = %d", SEX_LABEL, n123))
  fwrite(data.table(cpg = consensus), file.path(DIR$tab, sprintf("consensus_features_%s.csv", SEX_LABEL)))

  all_cpgs <- unique(c(lasso_selected, boruta_selected, svmrfe_selected))
  votes <- data.table(cpg = all_cpgs,
                       in_LASSO = all_cpgs %in% lasso_selected,
                       in_Boruta = all_cpgs %in% boruta_selected,
                       in_SVMRFE = all_cpgs %in% svmrfe_selected)
  votes[, n_votes := in_LASSO + in_Boruta + in_SVMRFE]
  setorder(votes, -n_votes)
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s.csv", SEX_LABEL)))
  majority_panel <- votes[n_votes >= 2, cpg]
  logmsg(sprintf("%s: majority-vote (>=2 of 3) panel = %d CpGs: %s",
                 SEX_LABEL, length(majority_panel), paste(majority_panel, collapse = ", ")))

  # Rendered with eulerr::venn() rather than VennDiagram::draw.triple.venn:
  # both sexes' overlap pattern is very skewed (LASSO tiny, mostly nested
  # inside SVM-RFE, several pairwise overlaps at or near zero), and
  # draw.triple.venn's fixed non-proportional template floated the smallest
  # set's category label away from its own tiny/nested circle for exactly
  # this kind of topology. eulerr::venn() draws a classic all-regions-shown
  # Venn (like draw.triple.venn's scaled=FALSE schematic intent) but places
  # every label/count inside its own region automatically, correctly, for
  # any overlap pattern.
  region_sizes <- c(
    LASSO = length(lasso_selected) - n12 - n13 + n123,
    Boruta = length(boruta_selected) - n12 - n23 + n123,
    "SVM-RFE" = length(svmrfe_selected) - n13 - n23 + n123,
    "LASSO&Boruta" = n12 - n123,
    "LASSO&SVM-RFE" = n13 - n123,
    "Boruta&SVM-RFE" = n23 - n123,
    "LASSO&Boruta&SVM-RFE" = n123
  )
  # No plot title rendered (project figure convention); majority-vote panel
  # size (n_votes >= 2) = sum of the six pairwise-or-triple regions below.
  venn_fit <- venn(region_sizes)
  venn_path <- file.path(DIR$fig, sprintf("venn_feature_selection_%s.png", SEX_LABEL))
  png(venn_path, FIG$w, FIG$h, res = FIG$res)
  print(plot(venn_fit, quantities = TRUE,
             fills = list(fill = c("#E69F00", "#56B4E9", "#009E73"), alpha = 0.5),
             labels = list(fontsize = 15),
             quantities.list = list(fontsize = 13)))
  dev.off()
  logmsg(sprintf("%s: saved Venn: %s", SEX_LABEL, venn_path))

  ## ==== SVM-RFE accuracy / error panels (from already-saved performance table) =
  perf <- fread(file.path(DIR$tab, sprintf("svmrfe_size_performance_%s.csv", SEX_LABEL)))
  png(file.path(DIR$fig, sprintf("svmrfe_accuracy_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  plot(perf$size, perf$Accuracy, type = "b", pch = 16, log = "x",
       xlab = "Number of CpGs", ylab = "5-fold CV accuracy")
  abline(v = length(svmrfe_selected), col = "firebrick", lty = 2)
  dev.off()

  png(file.path(DIR$fig, sprintf("svmrfe_error_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  plot(perf$size, 1 - perf$Accuracy, type = "b", pch = 16, log = "x",
       xlab = "Number of CpGs", ylab = "5-fold CV error (1 - Accuracy)")
  abline(v = length(svmrfe_selected), col = "firebrick", lty = 2)
  dev.off()

  ## ==== supplementary Random Forest, fit ONLY on the final majority-vote panel =
  if (length(majority_panel) >= 2) {
    set.seed(PARAM$seed)
    rf_final <- randomForest(X[, majority_panel, drop = FALSE], y, importance = TRUE, ntree = 500)
    final_oob <- rf_final$err.rate[nrow(rf_final$err.rate), "OOB"]
    logmsg(sprintf("%s: supplementary RF on %d-CpG majority-vote panel, mtry=%d, OOB=%.3f",
                   SEX_LABEL, length(majority_panel), rf_final$mtry, final_oob))

    png(file.path(DIR$fig, sprintf("rf_oob_error_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
    matplot(seq_len(nrow(rf_final$err.rate)), rf_final$err.rate, type = "l", lty = c(1, 2, 3),
            col = c("black", "steelblue", "firebrick"), xlab = "Number of trees", ylab = "Error rate")
    legend("topright", legend = c(sprintf("OOB (overall) final=%.3f", final_oob), "Control error", "RA error"),
           col = c("black", "steelblue", "firebrick"), lty = c(1, 2, 3), bty = "n", cex = 0.8)
    dev.off()

    imp <- as.data.table(importance(rf_final), keep.rownames = "cpg")
    setorder(imp, -MeanDecreaseGini)
    fwrite(imp, file.path(DIR$tab, sprintf("rf_importance_%s.csv", SEX_LABEL)))
    png(file.path(DIR$fig, sprintf("rf_importance_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
    par(mar = c(4, 8, 3, 2))
    imp_ord <- imp[order(MeanDecreaseGini)]
    plot(imp_ord$MeanDecreaseGini, seq_len(nrow(imp_ord)), pch = 16, col = "firebrick",
         yaxt = "n", ylab = "", xlab = "Importance (MeanDecreaseGini)",
         xlim = c(0, max(imp_ord$MeanDecreaseGini) * 1.15))
    segments(0, seq_len(nrow(imp_ord)), imp_ord$MeanDecreaseGini, seq_len(nrow(imp_ord)), col = "grey60")
    axis(2, at = seq_len(nrow(imp_ord)), labels = imp_ord$cpg, las = 1, cex.axis = 0.8)
    dev.off()
  } else {
    logmsg(sprintf("%s: majority-vote panel has <2 CpGs, skipping RF diagnostic", SEX_LABEL))
  }
  logmsg(sprintf("%s: DONE", SEX_LABEL))
}

run_sex("F", "female", file.path(ROOT, "script06_module_dmr_venn", "tables", "black_module_x_dmr_common_probes_female.csv"))
run_sex("M", "male",   file.path(ROOT, "script06_module_dmr_venn", "tables", "cyan_module_x_dmr_common_probes_male.csv"))
logmsg("ALL DONE.")
