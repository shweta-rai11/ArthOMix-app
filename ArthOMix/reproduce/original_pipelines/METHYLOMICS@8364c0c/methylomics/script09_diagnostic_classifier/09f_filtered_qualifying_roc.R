#!/usr/bin/env Rscript
# =============================================================================
# 09f_filtered_qualifying_roc.R -- ROC figures restricted to results that
# clear BOTH train AUC > 0.70 AND internal-test AUC > 0.70 (the threshold
# requested after reviewing the full results in 09b-09e).
#
# Combined-panel figures: reuse the already-fitted models saved by
# 09b/09c (diagnostic_panel_fits_{female,male}.rds) -- no retraining,
# just a filtered subset of algorithms plotted.
#
# Per-probe figures: female has ZERO CpG-algorithm combinations clearing
# both thresholds (checked directly against diagnostic_perprobe_all_
# algorithms_female.csv, not assumed) -- no female per-probe filtered
# figure is produced, since there is nothing to plot; stated here rather
# than silently omitted. Male has exactly two qualifying CpGs
# (cg15643574/PICALM, cg06999776/SEMA4F), both already using ANN as their
# best-by-internal-test algorithm (09e) -- refit here (fast: 1 algorithm x
# 2 CpGs) rather than re-running 09e's full 6-algorithm x 9-CpG sweep.
#
# Run after 09b, 09c, 09e (needs their saved outputs / re-derivable split).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(nnet); library(xgboost)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "script09_diagnostic_classifier")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")

predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) {
    predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  } else {
    predict(fit, newX, type = "prob")[, "RA"]
  }
}

THRESH <- 0.70

## ---- 1. combined panel, female: algorithms clearing both thresholds -----------
res_f <- fread(file.path(DIR$tab, "diagnostic_panel_auc_female.csv"))
qual_f <- res_f[train_auc > THRESH & internal_test_auc > THRESH, algorithm]
log(sprintf("female combined panel, qualifying algorithms (train>%.2f & internal test>%.2f): %s",
            THRESH, THRESH, paste(qual_f, collapse = ", ")))

res_m <- fread(file.path(DIR$tab, "diagnostic_panel_auc_male.csv"))
qual_m <- res_m[train_auc > THRESH & internal_test_auc > THRESH, algorithm]
log(sprintf("male combined panel, qualifying algorithms: %s", paste(qual_m, collapse = ", ")))

fits_f <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female.rds"))
fits_m <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male.rds"))

## rebuild the same train/test/external splits as 09b/09c (identical seed + call order)
build_split <- function(sex_code, ev_file) {
  ev <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", ev_file))
  panel <- ev[n_votes >= 2, cpg]
  frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
  pheno <- as.data.table(frozen$pheno)
  keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno <- pheno[keep_smoke]; pheno[, group := factor(group, levels = c("Control", "RA"))]
  ph <- droplevels(pheno[sex == sex_code])
  eps <- 1e-6
  beta_panel <- frozen$beta[panel, ph$gsm]
  m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
  X <- as.data.frame(t(m_panel)); colnames(X) <- panel
  y <- ph$group
  set.seed(PARAM$seed)
  train_idx <- createDataPartition(y, p = 0.75, list = FALSE)
  list(panel = panel, X_train = X[train_idx, ], y_train = y[train_idx],
       X_itest = X[-train_idx, ], y_itest = y[-train_idx])
}
splF <- build_split("F", "ensemble_votes_female.csv")
splM <- build_split("M", "ensemble_votes_male.csv")

ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
eps <- 1e-6
ext_m <- log2(pmin(pmax(ext$beta[splF$panel, ], eps), 1 - eps) / (1 - pmin(pmax(ext$beta[splF$panel, ], eps), 1 - eps)))
X_ext <- as.data.frame(t(ext_m)); colnames(X_ext) <- splF$panel
y_ext <- factor(ext$pheno$group, levels = c("Control", "RA"))

alg_colors_all <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"),
                            c("rf", "logreg", "svm", "knn", "ann", "xgboost"))
alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")

make_panel_roc <- function(fits, qual_algs, Xs, ys, panel_title) {
  curve_dt <- rbindlist(lapply(qual_algs, function(nm) {
    p <- predict_prob(fits[[nm]], Xs)
    r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
    a <- as.numeric(auc(r))
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities,
               curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
  }))
  setorder(curve_dt, nm, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(qual_algs, nm), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(alg_colors_all[qual_algs], curve_levels); col_map[diag_label] <- "#7f4f24"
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

## ---- 2. female combined-panel filtered figure ----------------------------------
if (length(qual_f) == 0) {
  log("female combined panel: ZERO algorithms clear both thresholds after cell-type adjustment -- no filtered figure produced (nothing to plot), stated explicitly, not silently skipped.")
} else {
  p1 <- make_panel_roc(fits_f, qual_f, splF$X_train, splF$y_train, "Qualifying algorithms (train>0.70 & internal test>0.70): training")
  p2 <- make_panel_roc(fits_f, qual_f, splF$X_itest, splF$y_itest, "Qualifying algorithms: internal test")
  p3 <- make_panel_roc(fits_f, qual_f, X_ext, y_ext, "Qualifying algorithms: external test (GSE111942)")
  combined_f <- p1 + p2 + p3
  ggsave(file.path(DIR$fig, "diagnostic_panel_roc_female_QUALIFYING.png"), combined_f,
         width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log("saved female combined-panel filtered ROC figure")
}

## ---- 3. male combined-panel filtered figure (no external test) ----------------
p1m <- make_panel_roc(fits_m, qual_m, splM$X_train, splM$y_train, "Qualifying algorithms (train>0.70 & internal test>0.70): training")
p2m <- make_panel_roc(fits_m, qual_m, splM$X_itest, splM$y_itest, "Qualifying algorithms: internal test")
combined_m <- p1m + p2m
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_male_QUALIFYING.png"), combined_m,
       width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log("saved male combined-panel filtered ROC figure")

## ---- 4. male per-probe: the two qualifying CpGs (PICALM, SEMA4F, ANN) ---------
gene_map_m <- setNames(c("C19orf54","PICALM","POP4","HDLBP","C5orf44","ZFAT","SEMA4F","EML2","ELOVL6"), splM$panel)
qualifying_cpgs <- c("cg15643574", "cg06999776")  # PICALM, SEMA4F -- confirmed from diagnostic_perprobe_all_algorithms_male.csv
stopifnot(all(qualifying_cpgs %in% splM$panel))

ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary, search = "grid")
ann_fits <- setNames(vector("list", length(qualifying_cpgs)), qualifying_cpgs)
for (cpg_id in qualifying_cpgs) {
  df_train <- data.frame(x = splM$X_train[[cpg_id]])
  set.seed(PARAM$seed)
  ann_fits[[cpg_id]] <- suppressWarnings(train(x = df_train, y = splM$y_train, method = "nnet",
                          trControl = ctrl, tuneGrid = expand.grid(size = c(1, 3, 5), decay = 10^seq(-4, 0, length.out = 3)),
                          metric = "ROC", preProcess = c("center", "scale"), trace = FALSE))
}
gene_colors <- setNames(c("#2ca02c", "#d62728"), qualifying_cpgs)

make_perprobe_qual_panel <- function(Xs, ys, panel_title) {
  label_of <- character(0)
  curve_dt <- rbindlist(lapply(qualifying_cpgs, function(cpg_id) {
    p <- predict(ann_fits[[cpg_id]], data.frame(x = Xs[[cpg_id]]), type = "prob")[, "RA"]
    r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
    a <- as.numeric(auc(r))
    label_of[cpg_id] <<- sprintf("%s, ANN (area = %.2f)", gene_map_m[cpg_id], a)
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, cpg = cpg_id)
  }))
  setorder(curve_dt, cpg, fpr, tpr)
  curve_dt[, curve := label_of[cpg]]
  curve_levels <- unname(label_of[qualifying_cpgs])
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(gene_colors, curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 1.1) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
              aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 9),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 8), legend.key.height = unit(0.4, "cm"),
          panel.grid.minor = element_blank())
}
p1p <- make_perprobe_qual_panel(splM$X_train, splM$y_train, "Qualifying CpGs (train>0.70 & internal test>0.70): training")
p2p <- make_perprobe_qual_panel(splM$X_itest, splM$y_itest, "Qualifying CpGs: internal test (male, no external test available)")
combined_p <- p1p + p2p
ggsave(file.path(DIR$fig, "diagnostic_perprobe_roc_male_QUALIFYING.png"), combined_p,
       width = FIG$w / FIG$res * 1.3, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log("saved male per-probe filtered ROC figure (PICALM, SEMA4F)")

log("NOTE: female per-probe has ZERO CpGs clearing both thresholds -- no female per-probe filtered figure produced (nothing to plot), confirmed against diagnostic_perprobe_all_algorithms_female.csv, not assumed.")
log("DONE.")
