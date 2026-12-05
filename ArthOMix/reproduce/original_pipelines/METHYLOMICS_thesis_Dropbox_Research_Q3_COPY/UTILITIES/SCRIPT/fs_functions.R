# fs_functions.R -- shared feature-selection functions (LASSO, Random Forest,
suppressMessages({ library(data.table); library(limma); library(glmnet); library(randomForest); library(e1071); library(caret) })

CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")

# phenotype table with the pipeline's factor coding and the smoking filter
load_pheno_fs <- function() {
  ph <- readRDS(F$pheno_celltype_rds)
  ph <- ph[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
  ph[, group := factor(group, levels = c("Control", "RA"))]
  ph[, sex := factor(sex, levels = c("F", "M"))]
  ph[, smoking := factor(smoking)]
  ph
}

build_feature_matrix <- function(beta, ph, cpgs, extra = NULL) {
  cpgs <- cpgs[cpgs %in% rownames(beta)]
  b <- beta[cpgs, ph$gsm, drop = FALSE]
  eps <- 1e-6; b <- pmin(pmax(b, eps), 1 - eps)
  M <- log2(b / (1 - b))
  ref_ct <- names(which.max(sapply(CELLTYPES, function(ct) mean(ph[[ct]]))))
  adj_ct <- setdiff(CELLTYPES, ref_ct)
  mod0 <- model.matrix(as.formula(paste("~ age + smoking +", paste(c(extra, adj_ct), collapse = " + "))), data = ph)
  fit0 <- limma::lmFit(M, mod0)
  X <- t(M - fit0$coefficients %*% t(mod0))
  stopifnot(identical(rownames(X), ph$gsm))
  X
}

# ---- LASSO: repeated 10-fold CV, selection frequency at lambda.min ----------
sel_lasso <- function(X, y, repeats = 100, freq_cut = 0.5, seed = 42, s = "lambda.min") {
  sel <- matrix(FALSE, repeats, ncol(X), dimnames = list(NULL, colnames(X)))
  for (i in seq_len(repeats)) {
    set.seed(seed + i)
    cv <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10, type.measure = "deviance")
    co <- coef(cv, s = s)[-1, 1]; sel[i, names(co)[co != 0]] <- TRUE
  }
  freq <- data.table(cpg = colnames(X), freq = colMeans(sel))[order(-freq)]
  list(selected = freq[freq >= freq_cut, cpg], freq = freq)
}

# ---- Elastic net (alpha < 1): same repeated-CV selection-frequency rule as --
sel_enet <- function(X, y, repeats = 100, freq_cut = 0.5, seed = 42, s = "lambda.min", alpha = 0.5) {
  sel <- matrix(FALSE, repeats, ncol(X), dimnames = list(NULL, colnames(X)))
  for (i in seq_len(repeats)) {
    set.seed(seed + i)
    cv <- cv.glmnet(X, y, family = "binomial", alpha = alpha, nfolds = 10, type.measure = "deviance")
    co <- coef(cv, s = s)[-1, 1]; sel[i, names(co)[co != 0]] <- TRUE
  }
  freq <- data.table(cpg = colnames(X), freq = colMeans(sel))[order(-freq)]
  list(selected = freq[freq >= freq_cut, cpg], freq = freq, alpha = alpha)
}

# ---- Random Forest: tuned mtry (10-fold CV, ROC), Gini > mean ----------------
rf_mtry_grid <- function(p) sort(unique(pmin(p, c(1, 2, floor(sqrt(p)), floor(p / 3), floor(p / 2), p))))
sel_rf <- function(X, y, ntree = 1000, seed = 42, tune = TRUE) {
  grid <- rf_mtry_grid(ncol(X)); grid <- grid[grid >= 1]
  best_mtry <- max(1, floor(sqrt(ncol(X))))
  if (tune && length(grid) > 1) {
    set.seed(seed)
    fit <- caret::train(x = X, y = y, method = "rf", metric = "ROC", ntree = ntree,
                        trControl = trainControl(method = "cv", number = 10, classProbs = TRUE, summaryFunction = twoClassSummary),
                        tuneGrid = expand.grid(mtry = grid))
    best_mtry <- fit$bestTune$mtry
  }
  set.seed(seed)
  rf <- randomForest(X, y, importance = TRUE, ntree = ntree, mtry = best_mtry)
  gini <- sort(rf$importance[, "MeanDecreaseGini"], decreasing = TRUE)
  imp <- data.table(cpg = names(gini), MeanDecreaseGini = as.numeric(gini),
                    MeanDecreaseAccuracy = rf$importance[names(gini), "MeanDecreaseAccuracy"])
  list(selected = names(gini)[gini > mean(gini)], importance = imp, mtry = best_mtry, mtry_grid = grid,
       gini_cut = mean(gini), oob = rf$err.rate[nrow(rf$err.rate), "OOB"], rf = rf)
}

# ---- SVM-RFE: linear SVM, recursive elimination by squared weight ------------
svm_rfe_rank <- function(X, y, cost = 1) {
  feats <- colnames(X); ranking <- character(0)
  while (length(feats) > 1) {
    m <- svm(X[, feats, drop = FALSE], y, kernel = "linear", scale = TRUE, cost = cost)
    w2 <- ((t(m$coefs) %*% m$SV)[1, ])^2
    d <- names(sort(w2))[1]; ranking <- c(d, ranking); feats <- setdiff(feats, d)
  }
  c(feats, ranking)   # most important first
}
svm_rfe_curve <- function(X, y, rank, cost = 1, cross = 10, seed = 42) {
  err <- sapply(seq_along(rank), function(k) {
    set.seed(seed)
    1 - svm(X[, rank[1:k], drop = FALSE], y, kernel = "linear", scale = TRUE, cost = cost, cross = cross)$tot.accuracy / 100
  })
  list(k = seq_along(rank), err = err, best = which.min(err), besterr = min(err))
}
SVM_COST_GRID <- c(0.01, 0.1, 0.25, 0.5, 1, 2, 4, 8, 16)
tune_svm_cost <- function(X, y, grid = SVM_COST_GRID, seed = 42) {
  set.seed(seed)
  tc <- tune(svm, train.x = X, train.y = y, kernel = "linear", scale = TRUE, ranges = list(cost = grid),
             tunecontrol = tune.control(sampling = "cross", cross = 10))
  tc$best.parameters$cost
}
sel_svmrfe <- function(X, y, seed = 42, tune = TRUE, cross = 10) {
  cost <- if (tune) tune_svm_cost(X, y, seed = seed) else 1
  rank <- svm_rfe_rank(X, y, cost = cost)
  curve <- svm_rfe_curve(X, y, rank, cost = cost, cross = cross, seed = seed)
  list(selected = rank[seq_len(curve$best)], rank = rank, curve = curve, cost = cost)
}

# ---- RFE: caret::rfe recursive feature elimination (RF-wrapped, ROC) ---------
sel_rfe <- function(X, y, sizes = NULL, seed = 42, repeats = 1) {
  if (is.null(sizes)) {
    sizes <- if (ncol(X) <= 30) seq_len(ncol(X))
             else sort(unique(pmin(ncol(X), round(exp(seq(base::log(1), base::log(ncol(X)), length.out = 15))))))
  }
  ctrl <- rfeControl(functions = caretFuncs, method = "repeatedcv", number = 10, repeats = repeats, verbose = FALSE)
  set.seed(seed)
  rf_rfe <- suppressWarnings(rfe(x = X, y = y, sizes = sizes, rfeControl = ctrl, method = "rf", metric = "ROC",
                                  trControl = trainControl(method = "cv", number = 5, classProbs = TRUE, summaryFunction = twoClassSummary)))
  list(selected = predictors(rf_rfe), profile = as.data.table(rf_rfe$results), optsize = rf_rfe$optsize, rfe = rf_rfe)
}

# ---- Boruta: all-relevant wrapper feature selection (shadow-feature RF) ------
sel_boruta <- function(X, y, seed = 42, maxRuns = 200, ntree = 500) {
  set.seed(seed)
  bo <- Boruta::Boruta(x = X, y = y, maxRuns = maxRuns, ntree = ntree)
  dec <- bo$finalDecision
  list(selected = names(dec)[dec == "Confirmed"], tentative = names(dec)[dec == "Tentative"],
       decision = data.table(cpg = names(dec), decision = as.character(dec)), boruta = bo)
}

# ---- votes: majority (>=2 of 3) panel, strict consensus, union ---------------
vote_table <- function(lasso, rf, svm) {
  all <- unique(c(lasso, rf, svm))
  v <- data.table(cpg = all, in_LASSO = all %in% lasso, in_RF = all %in% rf, in_SVMRFE = all %in% svm)
  v[, n_votes := in_LASSO + in_RF + in_SVMRFE]
  v[order(-n_votes, cpg)]
}

# ---- votes (4-way): majority (>=3 of 4), strict consensus (4/4), union -------
vote_table4 <- function(lasso, rf, svm, boruta) {
  all <- unique(c(lasso, rf, svm, boruta))
  v <- data.table(cpg = all, in_LASSO = all %in% lasso, in_RF = all %in% rf, in_SVMRFE = all %in% svm, in_Boruta = all %in% boruta)
  v[, n_votes := in_LASSO + in_RF + in_SVMRFE + in_Boruta]
  v[order(-n_votes, cpg)]
}

# ---- fast in-fold selector for nested CV (no repeats, no tuning) --------------
select_infold <- function(X, y, seed = 42) {
  set.seed(seed)
  lasso <- character(0)
  cv <- tryCatch(cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 5), error = function(e) NULL)
  if (!is.null(cv)) { co <- coef(cv, s = "lambda.min")[-1, 1]; lasso <- colnames(X)[co != 0] }
  rf <- randomForest(X, y, ntree = 500); gini <- rf$importance[, "MeanDecreaseGini"]; rfs <- names(gini)[gini > mean(gini)]
  svs <- tryCatch({ r <- svm_rfe_rank(X, y); r[seq_len(svm_rfe_curve(X, y, r, cross = 5)$best)] }, error = function(e) character(0))
  v <- vote_table(lasso, rfs, svs)
  majority <- v[n_votes >= 2, cpg]; cons <- v[n_votes == 3, cpg]
  panel <- if (length(majority) >= 2) majority else if (nrow(v) >= 1) v$cpg else colnames(X)
  list(panel = panel, majority = majority, consensus = cons)
}

# ---- votes (LASSO/Boruta/RFE): majority (>=2 of 3), same rule as vote_table --
vote_table_lbr <- function(lasso, boruta, rfe) {
  all <- unique(c(lasso, boruta, rfe))
  v <- data.table(cpg = all, in_LASSO = all %in% lasso, in_Boruta = all %in% boruta, in_RFE = all %in% rfe)
  v[, n_votes := in_LASSO + in_Boruta + in_RFE]
  v[order(-n_votes, cpg)]
}

# ---- fast in-fold LASSO/Boruta/RFE selector for nested CV (LBR ensemble) -----
select_infold_lbr <- function(X, y, seed = 42) {
  set.seed(seed)
  lasso <- character(0)
  cv <- tryCatch(cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 5), error = function(e) NULL)
  if (!is.null(cv)) { co <- coef(cv, s = "lambda.min")[-1, 1]; lasso <- colnames(X)[co != 0] }
  bo <- tryCatch(sel_boruta(X, y, seed = seed, maxRuns = 50, ntree = 200)$selected, error = function(e) character(0))
  rfe_sizes <- sort(unique(pmin(ncol(X), c(2, 4, 6, 8, 10, 15, 20))))
  rfs <- tryCatch({
    ctrl <- rfeControl(functions = rfFuncs, method = "cv", number = 5, verbose = FALSE)
    set.seed(seed)
    predictors(rfe(x = X, y = y, sizes = rfe_sizes, rfeControl = ctrl))
  }, error = function(e) character(0))
  v <- vote_table_lbr(lasso, bo, rfs)
  majority <- v[n_votes >= 2, cpg]; cons <- v[n_votes == 3, cpg]
  panel <- if (length(majority) >= 2) majority else if (nrow(v) >= 1) v$cpg else colnames(X)
  list(panel = panel, majority = majority, consensus = cons)
}
