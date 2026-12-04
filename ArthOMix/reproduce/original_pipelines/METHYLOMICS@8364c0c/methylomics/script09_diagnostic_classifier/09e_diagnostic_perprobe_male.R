#!/usr/bin/env Rscript
# =============================================================================
# 09e_diagnostic_perprobe_male.R -- per-CpG (single-probe) diagnostic
# performance for each of the 9 male majority-vote panel CpGs individually,
# on the SAME train/internal-test split and frozen-pipeline data as
# 09c_diagnostic_panel_male.R. Same tuned six-algorithm design as
# 09d_diagnostic_perprobe_female.R (see that script's header for the full
# rationale, including the glmnet-requires->=2-columns fix). NO EXTERNAL
# TEST for male (see 09c's header).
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
SEX_LABEL <- "male"

## ---- 1. identical data construction and split as 09c_diagnostic_panel_male.R --
ev <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
panel <- ev[n_votes >= 2, cpg]
gene_map <- setNames(c("C19orf54","PICALM","POP4","HDLBP","C5orf44","ZFAT","SEMA4F","EML2","ELOVL6"), panel)

frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "M"])
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group

train_idx <- createDataPartition(y, p = 0.75, list = FALSE)  # identical seed + call order to 09c -> identical split
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_itest <- X[-train_idx, ]; y_itest <- y[-train_idx]

log(sprintf("%s per-probe: train n=%d, internal test n=%d", SEX_LABEL, nrow(X_train), nrow(X_itest)))

## ---- 2. per-CpG, per-algorithm tuned fits ---------------------------------------
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary,
                      savePredictions = "final", search = "grid")

make_grids <- function() list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = 1)),
  logreg  = list(method = "glm",       tuneGrid = NULL),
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

fit_xgb <- function(df_train) {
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
  list(native_xgb = TRUE, model = xgb_final)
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
  fits[["xgboost"]] <- fit_xgb(df_train)
  fits
}

auc_of <- function(fit, xs, ys) as.numeric(auc(roc(ys, predict_prob(fit, xs), levels = c("Control", "RA"), direction = "<", quiet = TRUE)))

log(sprintf("%s: tuning 6 algorithms x %d CpGs", SEX_LABEL, length(panel)))
all_results <- rbindlist(lapply(panel, function(cpg_id) {
  log(sprintf("%s: fitting %s (%s)", SEX_LABEL, cpg_id, gene_map[cpg_id]))
  fits <- fit_one_cpg(cpg_id)
  rbindlist(lapply(names(fits), function(nm) {
    data.table(cpg = cpg_id, gene = gene_map[cpg_id], algorithm = nm,
               train_auc = auc_of(fits[[nm]], X_train[[cpg_id]], y_train),
               internal_test_auc = auc_of(fits[[nm]], X_itest[[cpg_id]], y_itest))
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

best_fits <- setNames(vector("list", length(panel)), panel)
for (cpg_id in panel) {
  df_train <- data.frame(x = X_train[[cpg_id]])
  nm <- best_alg_of[[cpg_id]]
  if (nm == "xgboost") {
    best_fits[[cpg_id]] <- fit_xgb(df_train)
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
combined <- p_train + p_itest
ggsave(file.path(DIR$fig, sprintf("diagnostic_perprobe_roc_%s.png", SEX_LABEL)), combined,
       width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log(sprintf("%s: saved per-probe ROC figure, best-per-gene table, and full per-algorithm table", SEX_LABEL))
log("DONE.")
