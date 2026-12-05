#!/usr/bin/env Rscript
# =============================================================================
# 07b_feature_selection_male.R — male equivalent of 07_feature_selection_female.R:
# ensemble feature selection (LASSO, Boruta, SVM-RFE, run independently and
# intersected) on the male module x DMR convergence set
# (script06_module_dmr_venn, cyan_module_x_dmr_common_probes_male.csv, 557
# CpGs). See 07_feature_selection_female.R and METHODS_ml_feature_selection.md
# for full method rationale, citations, and the caret::rfe metric-forwarding
# note (Section 5 below).
#
# Class balance checked before modelling: male stratum, 95 Control / 101 RA
# (52% RA) -- close enough to balanced that no class-weighting or resampling
# correction was applied.
#
# Run after script06_module_dmr_venn/06b_venn_module_vs_dmr_male.R.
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
SEX_LVL <- "M"
SEX_LABEL <- "male"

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

candidate_cpgs <- fread(file.path(ROOT, "script06_module_dmr_venn", "tables", "cyan_module_x_dmr_common_probes_male.csv"))$cpg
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
# See 07_feature_selection_female.R Section 5 for the full account of a real
# bug caught on that script's first run and fixed here from the start:
# passing trControl = trainControl(classProbs = TRUE, summaryFunction =
# twoClassSummary) silently made train()'s inner C-tuning fall back to ROC
# (twoClassSummary does not compute Accuracy), while the outer rfe() size
# selection still defaulted to Accuracy -- a genuine metric mismatch, not
# the intended consistent design. Plain trainControl(method="cv", number=5)
# keeps both the inner tuning and outer size selection on caret's default
# Accuracy/Kappa summary throughout.
# Subset-size selection: see 07_feature_selection_female.R Section 5 for the
# full rationale. caret's default selectSize (pickSizeBest) would pick the
# single best-performing size, which for this curve is also the smallest
# size tested (5) -- Accuracy declines from there. pickSizeLenient instead
# picks the LARGEST size still within `tol` percent of peak Accuracy (the
# mirror image of caret's own pickSizeTolerance, which picks the smallest
# such size for parsimony), deliberately favouring a larger, more inclusive
# panel for downstream mQTL/eQTL screening.
pickSizeLenient <- function(x, metric, maximize, tol = 5) {
  best <- if (maximize) max(x[[metric]]) else min(x[[metric]])
  within_tol <- if (maximize) 100 * (best - x[[metric]]) / abs(best) <= tol
                else          100 * (x[[metric]] - best) / abs(best) <= tol
  max(x$Variables[within_tol])
}
lenientFuncs <- caretFuncs
lenientFuncs$selectSize <- pickSizeLenient

sizes <- sort(unique(pmin(ncol(X), c(5, 10, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500, ncol(X)))))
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
