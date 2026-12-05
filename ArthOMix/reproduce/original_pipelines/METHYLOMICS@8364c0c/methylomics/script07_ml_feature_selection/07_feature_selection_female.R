#!/usr/bin/env Rscript
# =============================================================================
# 07_feature_selection_female.R — ensemble feature selection on the female
# module x DMR convergence set (script06_module_dmr_venn,
# black_module_x_dmr_common_probes_female.csv, 1,490 CpGs): three
# independent, methodologically distinct feature-selection algorithms are
# run in parallel on the same candidate set, and their outputs intersected
# to obtain a consensus panel.
#
# Design (parallel-then-intersect, not a sequential funnel): each of the
# three methods below selects features independently from the SAME
# 1,490-CpG candidate pool and the same outcome (RA vs Control); the
# consensus panel is the set-intersection of all three methods' selections.
# This exact design -- LASSO + Boruta + SVM-RFE run independently, combined
# by Venn-diagram intersection -- has direct precedent in the biomarker
# literature: Su et al. (2025) apply all three algorithms to a candidate
# gene set and take the Venn intersection to arrive at a final biomarker
# panel (see METHODS_ml_feature_selection.md for the full citation and
# discussion of alternative, sequential-funnel designs not used here).
#
# Methods, each with its own citation (see METHODS_ml_feature_selection.md):
#   1. LASSO logistic regression (Tibshirani, 1996; glmnet: Friedman,
#      Hastie & Tibshirani, 2010), repeated 10-fold cross-validation for
#      selection-frequency robustness (a plain frequency heuristic --
#      NOT the formal subsampling-based "stability selection" of
#      Meinshausen & Bühlmann (2010), which is a different, more specific
#      procedure not implemented here; that citation is deliberately not
#      used for this step).
#   2. Boruta (Kursa & Rudnicki, 2010): all-relevant feature selection via
#      random-forest importance compared against shuffled shadow features.
#   3. SVM-RFE (Guyon, Weston, Barnhill & Vapnik, 2002), via caret::rfe()
#      (Kuhn, 2008) with a linear-kernel SVM and repeated cross-validation.
#
# Input: covariate-adjusted residuals (age, smoking, cell-type; `group`
# excluded from the regression) restricted to the 1,490 candidate CpGs --
# built identically to script05_wgcna_sexstratified's Section 2 null model,
# not rebuilt from that script directly (its residuals were never saved to
# disk), so that this stage's input is on the same adjustment basis as the
# WGCNA network the candidate CpGs were originally drawn from.
#
# Class balance checked before modelling: female stratum, 238 Control / 253
# RA (52% RA) -- close enough to balanced that no class-weighting or
# resampling correction was applied.
#
# Run after script06_module_dmr_venn/06_venn_module_vs_dmr_female.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(glmnet); library(Boruta)
  library(caret); library(kernlab); library(doParallel)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "script07_ml_feature_selection")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
SEX_LVL <- "F"
SEX_LABEL <- "female"

## ---- 1. load phenotype + candidate CpG set ------------------------------------
log("loading beta_raw.rds, pheno_celltype.rds, and the candidate CpG set")
pheno <- readRDS(F$pheno_celltype_rds)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno[, group := factor(group, levels = c("Control", "RA"))]
pheno[, sex   := factor(sex, levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]
ph <- droplevels(pheno[sex == SEX_LVL])
log(sprintf("%s: n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

candidate_cpgs <- fread(file.path(ROOT, "script06_module_dmr_venn", "tables", "black_module_x_dmr_common_probes_female.csv"))$cpg
log(sprintf("%s: %d candidate CpGs (module x DMR convergence set)", SEX_LABEL, length(candidate_cpgs)))

beta <- readRDS(F$beta_rds)
stopifnot(all(candidate_cpgs %in% rownames(beta)))
beta <- beta[candidate_cpgs, ph$gsm]
stopifnot(identical(colnames(beta), ph$gsm))

## ---- 2. covariate-adjusted residuals (age + smoking + cell-type; group excl.) -
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
ct_means <- sapply(celltypes, function(ct) mean(ph[[ct]]))
ref_ct <- names(which.max(ct_means))
adj_ct <- setdiff(celltypes, ref_ct)
log(sprintf("%s: cell-type reference=%s; adjusting for %s", SEX_LABEL, ref_ct, paste(adj_ct, collapse = ", ")))

eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
null_form <- as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + ")))
mod0 <- model.matrix(null_form, data = ph)
fit0 <- limma::lmFit(M, mod0)
resid_mat <- M - fit0$coefficients %*% t(mod0)
X <- t(resid_mat)   # samples x CpGs
stopifnot(identical(rownames(X), ph$gsm))
y <- ph$group
log(sprintf("%s: built covariate-adjusted residual feature matrix, %d samples x %d CpGs", SEX_LABEL, nrow(X), ncol(X)))

## ---- 3. LASSO (repeated 10-fold CV, lambda.1se, selection frequency) ----------
N_LASSO_REPEATS <- 100
lasso_sel <- matrix(FALSE, nrow = N_LASSO_REPEATS, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
log(sprintf("%s: LASSO, %d repeats of 10-fold CV", SEX_LABEL, N_LASSO_REPEATS))
for (i in seq_len(N_LASSO_REPEATS)) {
  set.seed(PARAM$seed + i)
  cvfit <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10, type.measure = "class")
  cf <- coef(cvfit, s = "lambda.1se")
  nz <- rownames(cf)[which(cf[, 1] != 0)]
  nz <- setdiff(nz, "(Intercept)")
  lasso_sel[i, nz] <- TRUE
}
lasso_freq <- data.table(cpg = colnames(X), freq = colMeans(lasso_sel))
setorder(lasso_freq, -freq)
lasso_selected <- lasso_freq[freq >= 0.5, cpg]
log(sprintf("%s: LASSO selected %d/%d CpGs (selection frequency >=50%% across %d repeats)",
            SEX_LABEL, length(lasso_selected), ncol(X), N_LASSO_REPEATS))
fwrite(lasso_freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s.csv", SEX_LABEL)))

## ---- 4. Boruta (all-relevant selection, random-forest shadow-feature test) ----
BORUTA_MAXRUNS <- 500
log(sprintf("%s: Boruta, maxRuns=%d", SEX_LABEL, BORUTA_MAXRUNS))
set.seed(PARAM$seed)
boruta_fit <- Boruta(X, y, doTrace = 1, maxRuns = BORUTA_MAXRUNS)
boruta_fit <- TentativeRoughFix(boruta_fit)
boruta_stats <- data.table(cpg = names(boruta_fit$finalDecision), decision = as.character(boruta_fit$finalDecision))
boruta_selected <- boruta_stats[decision == "Confirmed", cpg]
log(sprintf("%s: Boruta confirmed %d/%d CpGs (%d rejected, after TentativeRoughFix)",
            SEX_LABEL, length(boruta_selected), ncol(X), sum(boruta_stats$decision == "Rejected")))
fwrite(boruta_stats, file.path(DIR$tab, sprintf("boruta_decisions_%s.csv", SEX_LABEL)))

## ---- 5. SVM-RFE (linear kernel, repeated cross-validation via caret::rfe) -----
# Corrected after a first run: verified against caret::rfe.default's source
# that rfe()'s own `metric` argument (picking the best subset SIZE, outer
# resampling) is a named formal and is NOT forwarded via `...` into the
# inner train() call (which tunes the SVM's C parameter, inner resampling)
# -- so metric cannot be set once and reliably reach both. The first attempt
# left `metric` unset, intending both to default to "Accuracy", but also
# passed `trControl = trainControl(classProbs = TRUE, summaryFunction =
# twoClassSummary)`; twoClassSummary computes ONLY ROC/Sens/Spec, not
# Accuracy, so train()'s inner call could not find its default "Accuracy"
# metric and silently fell back to "ROC" (caret's own runtime warning: `The
# metric "Accuracy" was not in the result set. ROC will be used instead.`),
# while the outer rfe() size selection still used its own "Accuracy"
# default -- an actual inner/outer metric mismatch, not the intended
# consistent-Accuracy design. Fixed by dropping classProbs/summaryFunction
# entirely: with plain `trainControl(method = "cv", number = 5)`, train()'s
# default summary (Accuracy + Kappa) is used for the inner C-tuning, and
# rfe()'s own "Accuracy" default is used for the outer size selection --
# consistently the same metric throughout, verified by absence of the
# fallback warning on rerun (see METHODS_ml_feature_selection.md).
# Subset-size selection rule: caret's default (caretFuncs$selectSize, i.e.
# pickSizeBest) picks the single best-performing size, which for this curve
# is the smallest size tested (5) since Accuracy declines monotonically
# from there -- a defensible but very strict choice. The top of the curve
# is flat/noisy (several sizes within ~1 SD of the peak), so a more lenient
# rule is used instead: pickSizeLenient below picks the LARGEST size still
# within `tol` percent of the best Accuracy, the mirror image of caret's own
# pickSizeTolerance (which picks the SMALLEST such size, for parsimony).
# This is a deliberate choice to favour a larger, more inclusive candidate
# panel over the single noise-sensitive best point, since the panel feeds
# downstream mQTL/eQTL screening (see METHODS_ml_feature_selection.md).
pickSizeLenient <- function(x, metric, maximize, tol = 5) {
  best <- if (maximize) max(x[[metric]]) else min(x[[metric]])
  within_tol <- if (maximize) 100 * (best - x[[metric]]) / abs(best) <= tol
                else          100 * (x[[metric]] - best) / abs(best) <= tol
  max(x$Variables[within_tol])
}
lenientFuncs <- caretFuncs
lenientFuncs$selectSize <- pickSizeLenient

sizes <- sort(unique(pmin(ncol(X), c(5, 10, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500, 750, 1000, ncol(X)))))
log(sprintf("%s: SVM-RFE, sizes tested: %s", SEX_LABEL, paste(sizes, collapse = ",")))
cl <- makePSOCKcluster(max(1, PARAM$cores - 1))
registerDoParallel(cl)
set.seed(PARAM$seed)
rfe_ctrl <- rfeControl(functions = lenientFuncs, method = "repeatedcv", number = 5, repeats = 3,
                        allowParallel = TRUE, verbose = FALSE)
rfe_fit <- rfe(X, y, sizes = sizes, rfeControl = rfe_ctrl, method = "svmLinear",
               trControl = trainControl(method = "cv", number = 5),
               preProcess = c("center", "scale"))
stopCluster(cl)
registerDoSEQ()
svmrfe_selected <- predictors(rfe_fit)
log(sprintf("%s: SVM-RFE selected %d/%d CpGs (largest subset within 5%% of peak cross-validated Accuracy)",
            SEX_LABEL, length(svmrfe_selected), ncol(X)))
fwrite(data.table(size = rfe_fit$results$Variables, Accuracy = rfe_fit$results$Accuracy,
                  AccuracySD = rfe_fit$results$AccuracySD, Kappa = rfe_fit$results$Kappa),
       file.path(DIR$tab, sprintf("svmrfe_size_performance_%s.csv", SEX_LABEL)))
fwrite(data.table(cpg = svmrfe_selected), file.path(DIR$tab, sprintf("svmrfe_selected_%s.csv", SEX_LABEL)))

## ---- 6. consensus (three-way intersection) ------------------------------------
consensus <- Reduce(intersect, list(lasso_selected, boruta_selected, svmrfe_selected))
log(sprintf("%s: LASSO=%d, Boruta=%d, SVM-RFE=%d, three-way consensus=%d",
            SEX_LABEL, length(lasso_selected), length(boruta_selected), length(svmrfe_selected), length(consensus)))
fwrite(data.table(cpg = consensus), file.path(DIR$tab, sprintf("consensus_features_%s.csv", SEX_LABEL)))

summary_dt <- data.table(
  method = c("LASSO", "Boruta", "SVM-RFE", "Consensus (all three)"),
  n_selected = c(length(lasso_selected), length(boruta_selected), length(svmrfe_selected), length(consensus))
)
fwrite(summary_dt, file.path(DIR$tab, sprintf("feature_selection_summary_%s.csv", SEX_LABEL)))
print(summary_dt)

## ---- 7. three-way Venn diagram --------------------------------------------
# Built by 07c_diagnostic_panels_and_venn.R (eulerr::venn(), a cleaner classic
# layout than the earlier VennDiagram::draw.triple.venn attempt, which
# floated the smallest set's label away from its own tiny/nested circle for
# this stratum's very skewed, largely-empty-pairwise topology); not
# duplicated here.

## ---- 8. diagnostic figures ------------------------------------------------
# SVM-RFE's own accuracy/error curve is rebuilt from svmrfe_size_performance_*.csv
# by 07c_diagnostic_panels_and_venn.R (svmrfe_accuracy_*.png, svmrfe_error_*.png);
# not duplicated here.

# Boruta's default plot() draws one boxplot per attribute (1,490 here plus
# 3 shadow references) -- unreadable at this feature count. Instead, the
# top TOP_N confirmed/tentative attributes by median importance (plus the
# 3 shadow attributes for reference) are extracted from boruta_fit$ImpHistory
# and plotted as a reduced boxplot, consistent with standard practice for
# high-dimensional Boruta visualisation.
TOP_N_BORUTA_PLOT <- 40
imp_hist <- boruta_fit$ImpHistory
imp_hist[is.infinite(imp_hist)] <- NA
med_imp <- apply(imp_hist, 2, median, na.rm = TRUE)
shadow_cols <- grep("^shadow", colnames(imp_hist), value = TRUE)
real_cols <- setdiff(colnames(imp_hist), shadow_cols)
top_attrs <- names(sort(med_imp[real_cols], decreasing = TRUE))[1:min(TOP_N_BORUTA_PLOT, length(real_cols))]
plot_cols <- c(top_attrs, shadow_cols)
png(file.path(DIR$fig, sprintf("boruta_importance_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
par(mar = c(8, 4, 1, 1))
box_colors <- ifelse(plot_cols %in% shadow_cols, "grey70",
                      ifelse(boruta_stats[match(plot_cols, cpg), decision] == "Confirmed", "steelblue", "salmon"))
box_colors[is.na(box_colors)] <- "grey70"
boxplot(imp_hist[, plot_cols], las = 2, cex.axis = 0.5, col = box_colors,
        xlab = "", ylab = "Importance (Z-score)",
        main = "")
legend("topright", legend = c("Confirmed", "Rejected", "Shadow (min/mean/max)"),
       fill = c("steelblue", "salmon", "grey70"), cex = 0.8, bty = "n")
dev.off()

log("DONE.")
