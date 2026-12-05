#!/usr/bin/env Rscript
# diagnostic_eval_helpers.R -- shared six-algorithm fit + train/internal-test/
suppressMessages({
  library(caret); library(pROC); library(randomForest); library(glmnet)
  library(kernlab); library(nnet); library(xgboost)
})

fit_panel_algorithms <- function(X_train, y_train, seed = PARAM$seed) {
  ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                        classProbs = TRUE, summaryFunction = twoClassSummary,
                        savePredictions = "final", search = "grid")
  single_feature <- ncol(X_train) == 1
  grids <- if (single_feature) list(
    rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = 1)),
    logreg  = list(method = "glm",       tuneGrid = NULL),
    svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 3))),
    knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 4))),
    ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5), decay = 10^seq(-4, 0, length.out = 3)))
  ) else list(
    rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = seq(1, min(ncol(X_train), 5)))),
    logreg  = list(method = "glmnet",    tuneGrid = expand.grid(alpha = seq(0, 1, 0.2), lambda = 10^seq(-4, 0, length.out = 10))),
    svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 2))),
    knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 2))),
    ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5, 7), decay = 10^seq(-4, 0, length.out = 5)))
  )
  xgb_grid_template <- if (single_feature)
    expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3), colsample_bytree = 1, min_child_weight = 1, subsample = 1)
  else
    expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3), colsample_bytree = c(0.7, 1), min_child_weight = 1, subsample = 1)
  xgb_nrounds <- if (single_feature) 100 else 150
  xgb_early_stop <- if (single_feature) 15 else 20

  fits <- list()
  for (nm in names(grids)) {
    set.seed(seed)
    fits[[nm]] <- suppressWarnings(train(x = X_train, y = y_train, method = grids[[nm]]$method,
                         trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC",
                         preProcess = if (nm %in% c("svm", "knn", "ann") && !single_feature) c("center", "scale") else NULL))
  }
  y_train_bin <- ifelse(y_train == "RA", 1, 0)
  dtrain <- xgboost::xgb.DMatrix(data = as.matrix(X_train), label = y_train_bin)
  g <- xgb_grid_template; g$best_nrounds <- NA_integer_; g$cv_auc <- NA_real_
  for (i in seq_len(nrow(g))) {
    set.seed(seed)
    cvres <- xgboost::xgb.cv(data = dtrain, nrounds = xgb_nrounds, nfold = 10, verbose = 0, early_stopping_rounds = xgb_early_stop,
      params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = g$max_depth[i], eta = g$eta[i],
                    colsample_bytree = g$colsample_bytree[i], min_child_weight = g$min_child_weight[i], subsample = g$subsample[i]))
    g$best_nrounds[i] <- cvres$early_stop$best_iteration
    g$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
  }
  gbest <- g[which.max(g$cv_auc), ]
  set.seed(seed)
  xgb_final <- xgboost::xgb.train(data = dtrain, nrounds = gbest$best_nrounds, verbose = 0,
    params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = gbest$max_depth, eta = gbest$eta,
                  colsample_bytree = gbest$colsample_bytree, min_child_weight = gbest$min_child_weight, subsample = gbest$subsample))
  fits[["xgboost"]] <- list(native_xgb = TRUE, model = xgb_final)
  fits
}

predict_prob_panel <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  else predict(fit, newX, type = "prob")[, "RA"]
}

auc_ci_delong <- function(probs, truth) {
  r <- tryCatch(roc(truth, probs, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
  if (is.null(r)) return(list(auc = NA_real_, lo = NA_real_, hi = NA_real_))
  ci_ <- ci.auc(r, method = "delong")
  list(auc = as.numeric(auc(r)), lo = ci_[1], hi = ci_[3])
}

cluster_boot_ci <- function(probs, truth, fam_vec, family_ids, B = 2000) {
  boot_auc <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    fam_samp <- sample(family_ids, length(family_ids), replace = TRUE)
    idx <- unlist(lapply(fam_samp, function(f) which(fam_vec == f)))
    yb <- truth[idx]; pb <- probs[idx]
    if (length(unique(yb)) < 2) next
    r <- tryCatch(roc(yb, pb, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (!is.null(r)) boot_auc[b] <- as.numeric(auc(r))
  }
  boot_auc <- boot_auc[!is.na(boot_auc)]
  c(lo = unname(quantile(boot_auc, 0.025)), hi = unname(quantile(boot_auc, 0.975)))
}

load_internal_male_cpgset <- function(cpg_set) {
  b <- readRDS(F$beta_rds)
  pheno_ct <- as.data.table(readRDS(F$pheno_celltype_rds))
  keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno_ct <- pheno_ct[keep_smoke]
  pheno_ct[, group := factor(group, levels = c("Control", "RA"))]
  ph <- droplevels(pheno_ct[sex == "M"])
  present <- intersect(cpg_set, rownames(b))
  eps <- 1e-6
  beta_c <- pmin(pmax(b[present, ph$gsm, drop = FALSE], eps), 1 - eps)
  M <- log2(beta_c / (1 - beta_c))
  M_adj <- M
  for (i in seq_len(nrow(M))) {
    fit <- lm(M[i, ] ~ ph$Neutro + ph$Eosino)
    cf <- coef(fit)
    M_adj[i, ] <- M[i, ] - cf["ph$Neutro"] * ph$Neutro - cf["ph$Eosino"] * ph$Eosino
  }
  split_dt <- readRDS(F$split_male_rds)
  stopifnot(all(ph$gsm %in% split_dt$gsm), all(split_dt$gsm %in% ph$gsm))
  fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
  train_idx <- which(fold == "train")
  list(M_adj = M_adj, present = present, ph = ph, train_idx = train_idx)
}

load_internal_female_cpgset <- function(cpg_set) {
  b <- readRDS(F$beta_rds)
  pheno_ct <- as.data.table(readRDS(F$pheno_celltype_rds))
  keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno_ct <- pheno_ct[keep_smoke]
  pheno_ct[, group := factor(group, levels = c("Control", "RA"))]
  ph <- droplevels(pheno_ct[sex == "F"])
  present <- intersect(cpg_set, rownames(b))
  eps <- 1e-6
  beta_c <- pmin(pmax(b[present, ph$gsm, drop = FALSE], eps), 1 - eps)
  M <- log2(beta_c / (1 - beta_c))
  M_adj <- M
  for (i in seq_len(nrow(M))) {
    fit <- lm(M[i, ] ~ ph$Neutro + ph$Eosino)
    cf <- coef(fit)
    M_adj[i, ] <- M[i, ] - cf["ph$Neutro"] * ph$Neutro - cf["ph$Eosino"] * ph$Eosino
  }
  split_dt <- readRDS(F$split_female_rds)
  stopifnot(all(ph$gsm %in% split_dt$gsm), all(split_dt$gsm %in% ph$gsm))
  fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
  train_idx <- which(fold == "train")
  list(M_adj = M_adj, present = present, ph = ph, train_idx = train_idx)
}

eval_panel_train_itest_ext <- function(fits, X_train, y_train, X_itest, y_itest, X_ext, y_ext, fam_ext) {
  family_ids <- unique(fam_ext)
  rbindlist(lapply(names(fits), function(nm) {
    p_train <- predict_prob_panel(fits[[nm]], X_train); p_itest <- predict_prob_panel(fits[[nm]], X_itest); p_ext <- predict_prob_panel(fits[[nm]], X_ext)
    a_train <- auc_ci_delong(p_train, y_train); a_itest <- auc_ci_delong(p_itest, y_itest); a_ext <- auc_ci_delong(p_ext, y_ext)
    bc <- cluster_boot_ci(p_ext, y_ext, fam_ext, family_ids)
    data.table(algorithm = nm,
               train_auc = a_train$auc, train_lo = a_train$lo, train_hi = a_train$hi,
               internal_test_auc = a_itest$auc, internal_test_lo = a_itest$lo, internal_test_hi = a_itest$hi,
               external_test_auc = a_ext$auc, external_delong_lo = a_ext$lo, external_delong_hi = a_ext$hi,
               external_boot_lo = bc["lo"], external_boot_hi = bc["hi"])
  }))
}
