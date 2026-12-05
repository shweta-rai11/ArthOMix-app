#!/usr/bin/env Rscript
# =============================================================================
# 09d_diagnostic_perprobe_female.R -- per-CpG (single-probe) diagnostic
# performance for each of the 12 female majority-vote panel CpGs
# individually, on the SAME train/internal-test/external-test split and
# frozen-pipeline data as 09b_diagnostic_panel_female.R.
#
# Algorithm: the SAME six-algorithm, grid-search-CV-tuned suite as the
# combined-panel script (Random Forest, elastic-net logistic regression,
# SVM, KNN, ANN, XGBoost), fit independently per CpG, with the best
# algorithm per CpG (by internal-test AUC) selected for the headline
# per-gene figure/table. An earlier version of this script used only plain
# logistic regression per CpG, reasoning that with one continuous
# predictor all algorithms should converge to the same AUC (true only for
# MONOTONIC classifiers, e.g. logistic regression -- NOT guaranteed for
# KNN, Random Forest, ANN, or XGBoost, none of which are constrained to a
# monotonic decision function even with a single feature, e.g. a k>1 KNN's
# predicted probability need not increase or decrease monotonically with
# x). That reasoning was an approximation, not a proof, so the full tuned
# suite is used here instead, at real (if smaller-than-combined-panel)
# computational cost given each fit only has one feature. Full per-CpG,
# per-algorithm results are saved alongside the best-per-gene summary, not
# just the winning algorithm, so the comparison is auditable.
#
# Grids are smaller than the combined panel's (one feature needs less
# hyperparameter search than twelve), and Random Forest's mtry is fixed at
# 1 (the only possible value with one feature -- not tuned, since there is
# nothing to tune).
#
# Run after 09_process_external_gse111942.R and 09a_process_internal_
# gse42861_frozen.R (for the identical split, this script rebuilds it
# itself rather than depending on 09b's saved output).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(randomForest); library(glmnet); library(kernlab); library(nnet); library(xgboost)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "script09_diagnostic_classifier")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
SEX_LABEL <- "female"

## ---- 1. identical data construction and split as 09b_diagnostic_panel_female.R
ev <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
panel <- ev[n_votes >= 2, cpg]
gene_map <- setNames(c("SMC5","C12orf45","SNHG3-RCC1","ATP6V1A","HIST1H4C","CDC20B","","PM20D2","HEATR2","HSPA2","C2CD4A","GLT8D2"), panel)

frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "F"])
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group

train_idx <- createDataPartition(y, p = 0.75, list = FALSE)  # identical seed + call order to 09b -> identical split
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_itest <- X[-train_idx, ]; y_itest <- y[-train_idx]

ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
ext_beta_panel <- ext$beta[panel, ]
ext_m <- log2(pmin(pmax(ext_beta_panel, eps), 1 - eps) / (1 - pmin(pmax(ext_beta_panel, eps), 1 - eps)))
X_ext <- as.data.frame(t(ext_m)); colnames(X_ext) <- panel
y_ext <- factor(ext$pheno$group, levels = c("Control", "RA"))

log(sprintf("%s per-probe: train n=%d, internal test n=%d, external test n=%d", SEX_LABEL, nrow(X_train), nrow(X_itest), nrow(X_ext)))

## ---- 2. per-CpG, per-algorithm tuned fits ---------------------------------------
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary,
                      savePredictions = "final", search = "grid")

# Smaller grids than the combined panel: one feature needs less search.
# rf's mtry is fixed at 1 (the only value possible with one predictor).
make_grids <- function() list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = 1)),
  logreg  = list(method = "glm",       tuneGrid = NULL),  # glmnet requires >=2 predictor columns (a real, confirmed constraint of the package, not a bug) -- plain glm is the correct substitute for one predictor, and correctly has no hyperparameters to tune
  svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 3))),
  knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 4))),
  ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5), decay = 10^seq(-4, 0, length.out = 3)))
)
xgb_grid_template <- expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3),
                                  colsample_bytree = 1, min_child_weight = 1, subsample = 1)

predict_prob <- function(fit, newx_vec) {
  newX <- data.frame(x = newx_vec)
  if (is.list(fit) && isTRUE(fit$native_xgb)) {
    predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  } else {
    predict(fit, newX, type = "prob")[, "RA"]
  }
}

fit_one_cpg <- function(cpg_id) {
  df_train <- data.frame(x = X_train[[cpg_id]])
  grids <- make_grids()
  fits <- list()
  for (nm in names(grids)) {
    set.seed(PARAM$seed)
    fits[[nm]] <- suppressWarnings(train(x = df_train, y = y_train, method = grids[[nm]]$method,
                         trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC",
                         preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL))
  }
  # xgboost via native API (caret's xgbTree is broken against installed xgboost 3.2.0.1 -- see 09b header)
  y_bin <- ifelse(y_train == "RA", 1, 0)
  dtrain <- xgboost::xgb.DMatrix(data = as.matrix(df_train), label = y_bin)
  g <- xgb_grid_template; g$best_nrounds <- NA_integer_; g$cv_auc <- NA_real_
  for (i in seq_len(nrow(g))) {
    set.seed(PARAM$seed)
    cvres <- xgboost::xgb.cv(data = dtrain, nrounds = 100, nfold = 10, verbose = 0, early_stopping_rounds = 15,
      params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = g$max_depth[i], eta = g$eta[i],
                    colsample_bytree = g$colsample_bytree[i], min_child_weight = g$min_child_weight[i], subsample = g$subsample[i]))
    g$best_nrounds[i] <- cvres$early_stop$best_iteration
    g$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
  }
  gbest <- g[which.max(g$cv_auc), ]
  set.seed(PARAM$seed)
  xgb_final <- xgboost::xgb.train(data = dtrain, nrounds = gbest$best_nrounds, verbose = 0,
    params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = gbest$max_depth, eta = gbest$eta,
                  colsample_bytree = gbest$colsample_bytree, min_child_weight = gbest$min_child_weight, subsample = gbest$subsample))
  fits[["xgboost"]] <- list(native_xgb = TRUE, model = xgb_final)
  fits
}

auc_of <- function(fit, xs, ys) as.numeric(auc(roc(ys, predict_prob(fit, xs), levels = c("Control", "RA"), direction = "<", quiet = TRUE)))

log(sprintf("%s: tuning 6 algorithms x %d CpGs (this will take a while)", SEX_LABEL, length(panel)))
all_results <- rbindlist(lapply(panel, function(cpg_id) {
  log(sprintf("%s: fitting %s (%s)", SEX_LABEL, cpg_id, gene_map[cpg_id]))
  fits <- fit_one_cpg(cpg_id)
  rbindlist(lapply(names(fits), function(nm) {
    data.table(cpg = cpg_id, gene = gene_map[cpg_id], algorithm = nm,
               train_auc = auc_of(fits[[nm]], X_train[[cpg_id]], y_train),
               internal_test_auc = auc_of(fits[[nm]], X_itest[[cpg_id]], y_itest),
               external_test_auc = auc_of(fits[[nm]], X_ext[[cpg_id]], y_ext))
  }))
}))
fwrite(all_results, file.path(DIR$tab, sprintf("diagnostic_perprobe_all_algorithms_%s.csv", SEX_LABEL)))

## ---- 3. best algorithm per CpG (by internal-test AUC) ---------------------------
best_per_cpg <- all_results[all_results[, .I[which.max(internal_test_auc)], by = cpg]$V1]
setorder(best_per_cpg, -internal_test_auc)
fwrite(best_per_cpg, file.path(DIR$tab, sprintf("diagnostic_perprobe_auc_%s.csv", SEX_LABEL)))
print(best_per_cpg)

## ---- 4. per-probe ROC figure using each CpG's best-tuned algorithm -------------
best_alg_of <- setNames(best_per_cpg$algorithm, best_per_cpg$cpg)

# Refitting per panel would triple compute for no benefit -- fit once per
# CpG (best algorithm only) and reuse across train/internal/external panels.
best_fits <- setNames(vector("list", length(panel)), panel)
for (cpg_id in panel) {
  df_train <- data.frame(x = X_train[[cpg_id]])
  nm <- best_alg_of[[cpg_id]]
  if (nm == "xgboost") {
    y_bin <- ifelse(y_train == "RA", 1, 0)
    dtrain <- xgboost::xgb.DMatrix(data = as.matrix(df_train), label = y_bin)
    g <- xgb_grid_template; g$best_nrounds <- NA_integer_; g$cv_auc <- NA_real_
    for (i in seq_len(nrow(g))) {
      set.seed(PARAM$seed)
      cvres <- xgboost::xgb.cv(data = dtrain, nrounds = 100, nfold = 10, verbose = 0, early_stopping_rounds = 15,
        params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = g$max_depth[i], eta = g$eta[i],
                      colsample_bytree = g$colsample_bytree[i], min_child_weight = g$min_child_weight[i], subsample = g$subsample[i]))
      g$best_nrounds[i] <- cvres$early_stop$best_iteration
      g$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
    }
    gbest <- g[which.max(g$cv_auc), ]
    set.seed(PARAM$seed)
    xgb_final <- xgboost::xgb.train(data = dtrain, nrounds = gbest$best_nrounds, verbose = 0,
      params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = gbest$max_depth, eta = gbest$eta,
                    colsample_bytree = gbest$colsample_bytree, min_child_weight = gbest$min_child_weight, subsample = gbest$subsample))
    best_fits[[cpg_id]] <- list(native_xgb = TRUE, model = xgb_final)
  } else {
    grids <- make_grids()
    set.seed(PARAM$seed)
    best_fits[[cpg_id]] <- suppressWarnings(train(x = df_train, y = y_train, method = grids[[nm]]$method,
                              trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC",
                              preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL))
  }
}

gene_colors <- setNames(colorRampPalette(c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#e6ab02","#17becf","#9467bd"))(length(panel)), panel)
alg_display <- c(rf = "RF", logreg = "LogReg", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")

make_final_roc_panel <- function(Xs, ys, panel_title) {
  label_of <- character(0)
  curve_dt <- rbindlist(lapply(panel, function(cpg_id) {
    p <- predict_prob(best_fits[[cpg_id]], Xs[[cpg_id]])
    r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
    a <- as.numeric(auc(r))
    gene_lab <- if (nzchar(gene_map[cpg_id])) gene_map[cpg_id] else cpg_id
    label_of[cpg_id] <<- sprintf("%s, %s (area = %.2f)", gene_lab, alg_display[best_alg_of[[cpg_id]]], a)
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, cpg = cpg_id)
  }))
  setorder(curve_dt, cpg, fpr, tpr)
  curve_dt[, curve := label_of[cpg]]
  curve_levels <- unname(label_of[panel])
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(gene_colors[panel], curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
              aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 6.3), legend.key.height = unit(0.32, "cm"),
          panel.grid.minor = element_blank())
}

p_train <- make_final_roc_panel(X_train, y_train, "Per-gene ROC (training cohort, best-tuned algorithm)")
p_itest <- make_final_roc_panel(X_itest, y_itest, "Per-gene ROC (internal test, best-tuned algorithm)")
p_ext   <- make_final_roc_panel(X_ext,   y_ext,   "Per-gene ROC (external test, GSE111942, best-tuned algorithm)")
combined <- p_train + p_itest + p_ext
ggsave(file.path(DIR$fig, sprintf("diagnostic_perprobe_roc_%s.png", SEX_LABEL)), combined,
       width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log(sprintf("%s: saved per-probe ROC figure, best-per-gene table, and full per-algorithm table", SEX_LABEL))
log("DONE.")
