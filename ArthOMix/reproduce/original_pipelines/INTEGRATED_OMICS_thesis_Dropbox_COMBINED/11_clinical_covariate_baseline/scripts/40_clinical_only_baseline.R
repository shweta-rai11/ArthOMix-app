#!/usr/bin/env Rscript
# 40_clinical_only_baseline.R -- clinical-covariate-only prediction of 6-month EULAR response
# in the paired response cohort (79 patients with PBMC RNA-seq), as the reference against which
# the omics models are read. Predictors: age, RF, anti-CCP, current smoking, drug (+ sex when pooled).
# Ridge logistic regression (glmnet, alpha = 0; lambda by inner 5-fold CV), stratified 5-fold x 10
# repeats, out-of-fold probabilities averaged over repeats, DeLong 95% CI, 1000-permutation p
# (response shuffled within drug, or within sex x drug when pooled; whole CV procedure repeated).
suppressMessages({ library(glmnet); library(pROC) })
set.seed(1)
N_REP <- 10; K <- 5; N_PERM <- as.integer(Sys.getenv("N_PERM", "1000"))
d <- read.csv("results/tables/Table1_patient_sample_matching.csv", stringsAsFactors = FALSE)
d <- d[d$RNA_available_PBMC %in% c(TRUE, "TRUE", "True"), ]
stopifnot(nrow(d) == 79, all(d$response %in% c("good", "moderate", "no")))
d$y <- as.integer(d$response != "no")
d$rf_pos <- as.integer(d$rf == "Positive"); d$ccp_pos <- as.integer(d$anti_ccp == "Positive")
d$smoke_now <- as.integer(d$smoking == "yes"); d$etn <- as.integer(d$treatment == "Etanercept")
d$male <- as.integer(d$sex == "m")
strat_folds <- function(y, k) { f <- integer(length(y)); for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(seq_len(k), length(i))) }; f }
cv_scores <- function(X, y) {
  out <- matrix(NA_real_, length(y), N_REP)
  for (r in seq_len(N_REP)) { f <- strat_folds(y, K)
    for (k in seq_len(K)) { tr <- f != k
      mu <- colMeans(X[tr, , drop = FALSE]); s <- apply(X[tr, , drop = FALSE], 2, sd); s[s == 0] <- 1
      Xs <- sweep(sweep(X, 2, mu), 2, s, "/")
      fit <- tryCatch(cv.glmnet(Xs[tr, ], y[tr], family = "binomial", alpha = 0, foldid = strat_folds(y[tr], 5), standardize = FALSE), error = function(e) NULL)
      out[!tr, r] <- if (is.null(fit)) mean(y[tr]) else as.numeric(predict(fit, Xs[!tr, , drop = FALSE], s = "lambda.min", type = "response")) } }
  rowMeans(out) }
auc <- function(y, s) as.numeric(pROC::auc(pROC::roc(y, s, quiet = TRUE, direction = "<")))
run <- function(label, idx, vars, perm_strata) {
  X <- as.matrix(d[idx, vars]); y <- d$y[idx]; st <- perm_strata[idx]
  s <- cv_scores(X, y); r <- pROC::roc(y, s, quiet = TRUE, direction = "<"); ci <- as.numeric(pROC::ci.auc(r))
  null <- replicate(N_PERM, { yp <- ave(y, st, FUN = function(v) sample(v)); auc(yp, cv_scores(X, yp)) })
  data.frame(stratum = label, n = length(y), n_resp = sum(y), predictors = paste(vars, collapse = "+"),
             auroc = ci[2], ci_lo = ci[1], ci_hi = ci[3], null_mean = mean(null), perm_p = (1 + sum(null >= ci[2])) / (1 + N_PERM), n_perm = N_PERM)
}
base <- c("age", "rf_pos", "ccp_pos", "smoke_now", "etn")
res <- rbind(run("female", d$sex == "f", base, d$treatment),
             run("male",   d$sex == "m", base, d$treatment),
             run("all",    rep(TRUE, nrow(d)), c(base, "male"), paste(d$sex, d$treatment)))
write.csv(res, "analyses/20_clinical_baseline/results/tables/Table96_clinical_only_baseline_auroc.csv", row.names = FALSE)
print(res)
writeLines(capture.output(sessionInfo()), "analyses/20_clinical_baseline/results/40_sessionInfo.txt")
