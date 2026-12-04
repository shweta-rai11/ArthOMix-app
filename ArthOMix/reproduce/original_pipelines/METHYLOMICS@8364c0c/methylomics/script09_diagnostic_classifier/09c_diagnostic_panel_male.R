#!/usr/bin/env Rscript
# =============================================================================
# 09c_diagnostic_panel_male.R -- diagnostic classification of RA vs Control
# using the male majority-vote CpG panel (9 CpGs, Section 2.EE.3) as a
# COMBINED multi-marker panel. Same six algorithms and grid-search CV tuning
# as 09b_diagnostic_panel_female.R (see that script for the full rationale,
# including why raw M-values rather than covariate-adjusted residuals are
# used as features).
#
# NO EXTERNAL TEST SET for this panel: after two independent, exhaustive
# searches (documented in METHODS_diagnostic_classifier.md), no adequate
# public whole-blood/PBMC RA methylation dataset with real male
# representation was found. The only male-inclusive dataset located
# (GSE121192) has just 3 unique male-RA and 3 unique male-control donors
# (cell-sorted PBMC subsets, not bulk blood) -- computing an "external AUC"
# from 3-vs-3 individuals would not be a meaningful estimate and is not
# reported here. This is stated as an explicit limitation, not filled with
# a statistically hollow substitute result.
#
# Run standalone (does not depend on 09_process_external_gse111942.R).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2)
  library(randomForest); library(glmnet); library(kernlab); library(nnet); library(xgboost)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "script09_diagnostic_classifier")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
SEX_LABEL <- "male"

## ---- 1. panel + internal (GSE42861) data --------------------------------------
ev <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
panel <- ev[n_votes >= 2, cpg]
log(sprintf("%s: %d-CpG majority-vote panel: %s", SEX_LABEL, length(panel), paste(panel, collapse = ", ")))

# Frozen-pipeline internal data -- see 09b_diagnostic_panel_female.R for
# the full rationale (identical minfi::preprocessNoob() pipeline as the
# external cohort, replacing script01's originally-loaded GEO-submitted
# beta values, to remove cross-cohort normalisation as a confound).
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "M"])
stopifnot(all(panel %in% rownames(frozen$beta)))
beta_panel <- frozen$beta[panel, ph$gsm]
stopifnot(identical(colnames(beta_panel), ph$gsm))

eps <- 1e-6
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group
log(sprintf("%s: internal cohort n=%d (%s)", SEX_LABEL, nrow(X), paste(names(table(y)), table(y), sep = "=", collapse = ", ")))

## ---- 2. stratified train / internal-test split (75/25) ------------------------
train_idx <- createDataPartition(y, p = 0.75, list = FALSE)
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_itest <- X[-train_idx, ]; y_itest <- y[-train_idx]
log(sprintf("%s: train n=%d (%s), internal test n=%d (%s)", SEX_LABEL,
            nrow(X_train), paste(names(table(y_train)), table(y_train), sep = "=", collapse = ", "),
            nrow(X_itest), paste(names(table(y_itest)), table(y_itest), sep = "=", collapse = ", ")))

## ---- 3. hyperparameter grids + CV control --------------------------------------
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary,
                      savePredictions = "final", search = "grid")

grids <- list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = seq(1, length(panel)))),
  logreg  = list(method = "glmnet",    tuneGrid = expand.grid(alpha = seq(0, 1, 0.2), lambda = 10^seq(-4, 0, length.out = 10))),
  svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 2))),
  knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 2))),
  ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5, 7), decay = 10^seq(-4, 0, length.out = 5)))
)

## ---- 4. fit + tune each caret-based algorithm on the training split -----------
fits <- list()
for (nm in names(grids)) {
  log(sprintf("%s: tuning %s (grid size %d)", SEX_LABEL, nm, nrow(grids[[nm]]$tuneGrid)))
  set.seed(PARAM$seed)
  fits[[nm]] <- train(x = X_train, y = y_train, method = grids[[nm]]$method,
                       trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid,
                       metric = "ROC", preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL)
  log(sprintf("%s: %s best params: %s (CV ROC=%.3f)", SEX_LABEL, nm,
              paste(names(fits[[nm]]$bestTune), unlist(fits[[nm]]$bestTune), sep = "=", collapse = ", "),
              max(fits[[nm]]$results$ROC)))
}

## ---- 4b. XGBoost: native xgboost API, not caret's xgbTree ---------------------
# See 09b_diagnostic_panel_female.R Section 5b for the full account: caret's
# xgbTree wrapper was found, by direct isolated testing, to return NA ROC
# for every resample against the installed xgboost version (3.2.0.1) due to
# a confirmed API-breaking change (objective must now be passed inside
# params). Fixed by calling xgboost::xgb.cv()/xgb.train() directly.
log(sprintf("%s: tuning xgboost (native xgboost API, grid size 24, 10-fold CV)", SEX_LABEL))
xgb_grid <- expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3),
                         colsample_bytree = c(0.7, 1), min_child_weight = 1, subsample = 1)
y_train_bin <- ifelse(y_train == "RA", 1, 0)
dtrain <- xgboost::xgb.DMatrix(data = as.matrix(X_train), label = y_train_bin)
xgb_grid$best_nrounds <- NA_integer_; xgb_grid$cv_auc <- NA_real_
for (i in seq_len(nrow(xgb_grid))) {
  set.seed(PARAM$seed)
  cvres <- xgboost::xgb.cv(
    data = dtrain, nrounds = 150, nfold = 10, verbose = 0, early_stopping_rounds = 20,
    params = list(objective = "binary:logistic", eval_metric = "auc",
                  max_depth = xgb_grid$max_depth[i], eta = xgb_grid$eta[i],
                  colsample_bytree = xgb_grid$colsample_bytree[i],
                  min_child_weight = xgb_grid$min_child_weight[i], subsample = xgb_grid$subsample[i])
  )
  xgb_grid$best_nrounds[i] <- cvres$early_stop$best_iteration
  xgb_grid$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
}
xgb_best <- xgb_grid[which.max(xgb_grid$cv_auc), ]
set.seed(PARAM$seed)
xgb_final <- xgboost::xgb.train(
  data = dtrain, nrounds = xgb_best$best_nrounds, verbose = 0,
  params = list(objective = "binary:logistic", eval_metric = "auc",
                max_depth = xgb_best$max_depth, eta = xgb_best$eta,
                colsample_bytree = xgb_best$colsample_bytree,
                min_child_weight = xgb_best$min_child_weight, subsample = xgb_best$subsample)
)
fits[["xgboost"]] <- list(native_xgb = TRUE, model = xgb_final, best = xgb_best)
log(sprintf("%s: xgboost best params: max_depth=%d, eta=%.2f, colsample_bytree=%.1f, nrounds=%d (CV ROC=%.3f)",
            SEX_LABEL, xgb_best$max_depth, xgb_best$eta, xgb_best$colsample_bytree, xgb_best$best_nrounds, xgb_best$cv_auc))

predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) {
    predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  } else {
    predict(fit, newX, type = "prob")[, "RA"]
  }
}

saveRDS(fits, file.path(DIR$proc, sprintf("diagnostic_panel_fits_%s.rds", SEX_LABEL)))

## ---- 5. evaluate on train / internal test (no external test for male) ---------
auc_ci <- function(probs, truth) {
  r <- roc(truth, probs, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
  ci_ <- ci.auc(r, method = "delong")
  list(roc = r, auc = as.numeric(auc(r)), lo = ci_[1], hi = ci_[3])
}

results <- rbindlist(lapply(names(fits), function(nm) {
  p_train <- predict_prob(fits[[nm]], X_train)
  p_itest <- predict_prob(fits[[nm]], X_itest)
  a_train <- auc_ci(p_train, y_train); a_itest <- auc_ci(p_itest, y_itest)
  data.table(
    algorithm = nm,
    train_auc = a_train$auc, train_lo = a_train$lo, train_hi = a_train$hi,
    internal_test_auc = a_itest$auc, internal_test_lo = a_itest$lo, internal_test_hi = a_itest$hi,
    external_test_auc = NA_real_, external_test_lo = NA_real_, external_test_hi = NA_real_
  )
}))
setorder(results, -internal_test_auc)
fwrite(results, file.path(DIR$tab, sprintf("diagnostic_panel_auc_%s.csv", SEX_LABEL)))
print(results)
log(sprintf("%s: best algorithm by internal-test AUC: %s (%.3f) -- no external test set available (see header)",
            SEX_LABEL, results$algorithm[1], results$internal_test_auc[1]))

## ---- 6. ROC curve figure (2-panel: train | internal test) ---------------------
suppressMessages(library(patchwork))
alg_colors <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"), names(fits))
alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")

make_alg_roc_panel <- function(Xs, ys, panel_title) {
  curve_dt <- rbindlist(lapply(names(fits), function(nm) {
    p <- predict_prob(fits[[nm]], Xs)
    r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
    a <- as.numeric(auc(r))
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities,
               curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
  }))
  setorder(curve_dt, nm, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(names(fits), nm), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(alg_colors, curve_levels); col_map[diag_label] <- "#7f4f24"

  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
              aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"),
          panel.grid.minor = element_blank())
}

p_train <- make_alg_roc_panel(X_train, y_train, "Combined panel ROC (training cohort)")
p_itest <- make_alg_roc_panel(X_itest, y_itest, "Combined panel ROC (internal test)")
combined <- p_train + p_itest
ggsave(file.path(DIR$fig, sprintf("diagnostic_panel_roc_%s.png", SEX_LABEL)), combined,
       width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log(sprintf("%s: saved ROC figure and AUC table", SEX_LABEL))

## ---- 7. variable importance (best algorithm by internal-test AUC) -------------
best_alg <- results$algorithm[1]
imp <- tryCatch(varImp(fits[[best_alg]])$importance, error = function(e) NULL)
if (!is.null(imp)) {
  imp_dt <- data.table(cpg = rownames(imp), importance = imp[[1]])
  setorder(imp_dt, -importance)
  fwrite(imp_dt, file.path(DIR$tab, sprintf("diagnostic_panel_importance_%s.csv", SEX_LABEL)))
  print(imp_dt)
}

log("DONE.")
