#!/usr/bin/env Rscript
# 03_nested_cv.R -- leakage-free nested cross-validation of the whole
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages(library(pROC))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
KFOLD <- 10; REPEATS <- 5
beta <- readRDS(F$beta_rds); pheno <- load_pheno_fs()

glm_score <- function(Xtr, ytr, Xte, P) {
  mu <- colMeans(Xtr[, P, drop = FALSE]); sg <- apply(Xtr[, P, drop = FALSE], 2, sd); sg[sg == 0 | is.na(sg)] <- 1
  Ztr <- scale(Xtr[, P, drop = FALSE], center = mu, scale = sg); Zte <- scale(Xte[, P, drop = FALSE], center = mu, scale = sg)
  fit <- suppressWarnings(glm(ytr ~ ., data = data.frame(ytr, Ztr, check.names = FALSE), family = binomial))
  as.numeric(predict(fit, newdata = data.frame(Zte, check.names = FALSE), type = "response"))
}
auc_of <- function(obs, prob) roc(obs, prob, levels = c("Control", "RA"), direction = "<", quiet = TRUE)

run_nested <- function(SEX_LVL, SEX_LABEL, split_file, sfx) {
  vf <- file.path(DIR$tab, sprintf("ensemble_votes_%s%s.csv", SEX_LABEL, sfx))
  if (!file.exists(vf)) return(NULL)
  log(sprintf("=== nested CV %s%s ===", SEX_LABEL, sfx))
  votes <- fread(vf); panel <- votes[n_votes >= 2, cpg]
  obj <- readRDS(file.path(DIR$proc, sprintf("fs_objects_%s%s.rds", SEX_LABEL, sfx)))
  ph <- droplevels(pheno[sex == SEX_LVL][readRDS(split_file)[fold == "train"], on = "gsm"])
  X0 <- build_feature_matrix(beta, ph, obj$cpgs); y <- ph$group
  preds <- list(); rep_auc <- numeric(0); sel_freq <- character(0); nfits <- 0L; panel_sizes <- integer(0)
  for (rp in seq_len(REPEATS)) {
    set.seed(1000 + rp); folds <- createFolds(y, k = KFOLD, returnTrain = FALSE); rp_pred <- data.table()
    for (fi in seq_along(folds)) {
      te <- folds[[fi]]; tr <- setdiff(seq_along(y), te)
      sel <- select_infold(X0[tr, , drop = FALSE], y[tr], seed = 1000 * rp + fi); nfits <- nfits + 1L
      sel_freq <- c(sel_freq, sel$majority); panel_sizes <- c(panel_sizes, length(sel$panel))
      p <- glm_score(X0[tr, , drop = FALSE], y[tr], X0[te, , drop = FALSE], sel$panel)
      rp_pred <- rbind(rp_pred, data.table(gsm = rownames(X0)[te], prob = p, obs = y[te]))
    }
    rep_auc <- c(rep_auc, as.numeric(auc(auc_of(rp_pred$obs, rp_pred$prob)))); preds[[rp]] <- rp_pred
    log(sprintf("%s%s: repeat %d/%d AUC %.3f", SEX_LABEL, sfx, rp, REPEATS, tail(rep_auc, 1)))
  }
  agg <- rbindlist(preds)[, .(prob = mean(prob), obs = obs[1]), by = gsm]
  ro <- auc_of(agg$obs, agg$prob); ci <- as.numeric(ci.auc(ro))
  ## apparent and flat CV for the fixed final panel
  P <- panel[panel %in% colnames(X0)]
  app <- if (length(P) >= 1) as.numeric(auc(auc_of(y, glm_score(X0, y, X0, P)))) else NA_real_
  flat <- NA_real_
  if (length(P) >= 1) {
    fp <- data.table()
    for (rp in seq_len(REPEATS)) { set.seed(1000 + rp); folds <- createFolds(y, k = KFOLD, returnTrain = FALSE)
      for (fi in seq_along(folds)) { te <- folds[[fi]]; tr <- setdiff(seq_along(y), te)
        fp <- rbind(fp, data.table(gsm = rownames(X0)[te], prob = glm_score(X0[tr, , drop = FALSE], y[tr], X0[te, , drop = FALSE], P), obs = y[te])) } }
    flat <- as.numeric(auc(auc_of(fp[, .(prob = mean(prob), obs = obs[1]), by = gsm]$obs, fp[, .(prob = mean(prob), obs = obs[1]), by = gsm]$prob)))
  }
  stab <- data.table(cpg = panel)[, reselect_pct := round(100 * vapply(panel, function(c) sum(sel_freq == c), numeric(1)) / nfits, 1)][order(-reselect_pct)]
  stab <- merge(stab, votes[, .(cpg, gene, n_votes)], by = "cpg", all.x = TRUE)[order(-reselect_pct)]
  fwrite(stab, file.path(DIR$tab, sprintf("nested_cv_stability_%s%s.csv", SEX_LABEL, sfx)))
  fwrite(agg, file.path(DIR$tab, sprintf("nested_cv_predictions_%s%s.csv", SEX_LABEL, sfx)))
  png(file.path(DIR$fig, sprintf("nested_cv_roc_%s%s.png", SEX_LABEL, sfx)), FIG$w, FIG$h, res = FIG$res)
  plot(ro, col = "#C0392B", lwd = 2.5, legacy.axes = TRUE, xlab = "1 - specificity", ylab = "Sensitivity")
  legend("bottomright", bty = "n", legend = sprintf("nested CV AUC %.3f (95%% CI %.3f-%.3f)\napparent AUC %.3f; optimism %+.3f", as.numeric(auc(ro)), ci[1], ci[3], app, app - as.numeric(auc(ro))))
  dev.off()
  data.table(sex = SEX_LABEL, variant = ifelse(sfx == "", "primary", "noMHC"), n_train = nrow(X0), n_input_cpgs = ncol(X0),
             resampling = sprintf("%d-fold x %d repeats", KFOLD, REPEATS), nested_AUC = round(as.numeric(auc(ro)), 3), CI_lo = round(ci[1], 3), CI_hi = round(ci[3], 3),
             per_repeat_mean = round(mean(rep_auc), 3), per_repeat_sd = round(sd(rep_auc), 3), median_panel_size_infold = median(panel_sizes),
             final_panel_size = length(P), apparent_AUC = round(app, 3), flat_CV_AUC = round(flat, 3), optimism_apparent_minus_nested = round(app - as.numeric(auc(ro)), 3))
}
res <- rbindlist(list(run_nested("F", "female", F$split_female_rds, ""), run_nested("M", "male", F$split_male_rds, ""),
                      run_nested("F", "female", F$split_female_rds, "_noMHC"), run_nested("M", "male", F$split_male_rds, "_noMHC")))
fwrite(res, file.path(DIR$tab, "nested_cv_summary.csv")); print(res); log("DONE")
