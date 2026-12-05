#!/usr/bin/env Rscript
# 52_panel_eval.R  <p1..p8>  <female|male|pooled>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: 52_panel_eval.R <p1..p8> <female|male|pooled>")
PIPE_ID <- args[1]; STRATUM <- args[2]
Sys.setenv(OMP_NUM_THREADS = "1")
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(caret); library(parallel) })
source(file.path(ROOT, "UTILITIES", "SCRIPT", "panel_eval_helpers.R"))
data.table::setDTthreads(1)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
stopifnot(PIPE_ID %in% names(PIPE_STRATA), STRATUM %in% PIPE_STRATA[[PIPE_ID]])
TAG <- paste(PIPE_ID, STRATUM, sep = "_")
set.seed(PARAM$seed)

DIR$tab <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE")
KFOLD <- 10; REPEATS <- 5; eps <- 1e-6
alg_names <- c("rf", "logreg", "svm", "knn", "ann", "xgboost")
NCORES <- as.integer(Sys.getenv("DIAG_CORES", "5"))

## ---- 1. panel and internal stratum -----------------------------------------------------
in_child <- function(expr) { r <- parallel::mccollect(parallel::mcparallel(expr))[[1]]; if (inherits(r, "try-error") || is.null(r)) stop("child failed: ", as.character(r)); r }
panel <- get_panel(PIPE_ID, STRATUM)
li <- in_child(load_internal_stratum(panel, STRATUM, PIPE_SOURCE[[PIPE_ID]]))
if (length(li$present) < length(panel)) log(sprintf("WARNING: %d panel CpG(s) absent internally: %s", length(panel) - length(li$present), paste(setdiff(panel, li$present), collapse = ", ")))
panel <- li$present
X <- as.data.frame(t(li$M_adj)); colnames(X) <- panel
ph <- li$ph; y <- ph$group; train_idx <- li$train_idx; test_idx <- setdiff(seq_len(nrow(X)), train_idx)
log(sprintf("%s: %d panel CpGs, n=%d (%d RA), train %d / hold-out %d", TAG, length(panel), nrow(X), sum(y == "RA"), length(train_idx), length(test_idx)))
sex_int <- if (STRATUM == "pooled") as.character(ph$sex) else rep(c(female = "F", male = "M")[[STRATUM]], nrow(X))

## ---- 2. training fold: fit, apparent AUC, internal test -----------------------------------
fits_tr <- fit_panel_algorithms(X[train_idx, , drop = FALSE], y[train_idx], seed = PARAM$seed)
mk_pred <- function(idx, nm, fits) data.table(algorithm = nm, gsm = ph$gsm[idx], prob = predict_prob_panel(fits[[nm]], X[idx, , drop = FALSE]), obs = as.character(y[idx]), sex = sex_int[idx])
train_pred    <- rbindlist(lapply(alg_names, mk_pred, idx = train_idx, fits = fits_tr))
internal_pred <- rbindlist(lapply(alg_names, mk_pred, idx = test_idx,  fits = fits_tr))
log("training-fold fits done")

## ---- 3. full-stratum fits -> external cohorts -----------------------------------------------------
fits_all <- fit_panel_algorithms(X, y)
ext <- in_child(external_sets(STRATUM, panel))
for (ch in names(ext)) if (length(ext[[ch]]$missing)) log(sprintf("WARNING: %d/%d panel CpGs absent from %s (set to 0, as elsewhere in this stage): %s", length(ext[[ch]]$missing), length(panel), ch, paste(ext[[ch]]$missing, collapse = ", ")))
ext_X <- lapply(ext, function(e) { Xe <- as.data.frame(t(e$M)); Xe[is.na(Xe)] <- 0; Xe[, panel, drop = FALSE] })
external_pred <- rbindlist(lapply(names(ext), function(ch) rbindlist(lapply(alg_names, function(nm) {
  e <- ext[[ch]]
  data.table(algorithm = nm, cohort = ch, sample = seq_along(e$y), prob = predict_prob_panel(fits_all[[nm]], ext_X[[ch]]), obs = e$y,
             fam = if (is.null(e$fam)) NA_character_ else e$fam, sex = e$sex)
}))))
log("external predictions done")

## ---- 4. nested CV (the slow step) ------------------------------------------------------------------
one_repeat <- function(rp) {
  set.seed(1000 + rp)
  folds <- createFolds(y, k = KFOLD, returnTrain = FALSE)
  out <- setNames(vector("list", length(alg_names)), alg_names)
  for (fi in seq_along(folds)) {
    te <- folds[[fi]]; tr <- setdiff(seq_along(y), te)
    fits_fold <- fit_panel_algorithms(X[tr, , drop = FALSE], y[tr], seed = 1000 * rp + fi)
    for (nm in alg_names) out[[nm]] <- rbind(out[[nm]], data.table(rep = rp, gsm = ph$gsm[te], prob = predict_prob_panel(fits_fold[[nm]], X[te, , drop = FALSE]), obs = as.character(y[te])))
    log(sprintf("%s: repeat %d/%d, outer fold %d/%d done", TAG, rp, REPEATS, fi, KFOLD))
  }
  out
}
reps <- mclapply(seq_len(REPEATS), one_repeat, mc.cores = min(NCORES, REPEATS), mc.set.seed = FALSE)
if (any(vapply(reps, function(r) inherits(r, "try-error") || is.null(r), logical(1)))) stop("a nested-CV repeat failed")
oof <- setNames(lapply(alg_names, function(nm) rbindlist(lapply(reps, `[[`, nm))), alg_names)
nested_pred <- rbindlist(lapply(alg_names, function(nm) {
  agg <- oof[[nm]][, .(prob = mean(prob), obs = obs[1]), by = gsm]
  agg[, sex := sex_int[match(gsm, ph$gsm)]]
  cbind(algorithm = nm, agg)
}))

## ---- 5. AUC table: algorithm x evaluation set ----------------------------------------------------------
lv <- c("Control", "RA")
auc_row <- function(d, algorithm, evaluation, fam = NULL) {
  a <- auc_ci_delong(d$prob, factor(d$obs, levels = lv))
  bc <- if (!is.null(fam) && !all(is.na(fam))) cluster_boot_ci(d$prob, factor(d$obs, levels = lv), fam, unique(fam)) else c(lo = NA_real_, hi = NA_real_)
  data.table(algorithm = algorithm, evaluation = evaluation, n = nrow(d), n_RA = sum(d$obs == "RA"), auc = a$auc, lo = a$lo, hi = a$hi, boot_lo = bc[["lo"]], boot_hi = bc[["hi"]])
}
set.seed(PARAM$seed)
tab <- rbindlist(c(
  lapply(alg_names, function(nm) auc_row(train_pred[algorithm == nm], nm, "Training (apparent)")),
  lapply(alg_names, function(nm) auc_row(nested_pred[algorithm == nm], nm, "Nested CV")),
  lapply(alg_names, function(nm) auc_row(internal_pred[algorithm == nm], nm, "Internal test")),
  unlist(lapply(names(ext), function(ch) lapply(alg_names, function(nm) { d <- external_pred[algorithm == nm & cohort == ch]; auc_row(d, nm, ch, if (ch == "E-MTAB-6988") d$fam) })), recursive = FALSE)
))
tab[, `:=`(pipeline = PIPE_ID, stratum = STRATUM)]

app_full <- rbindlist(lapply(alg_names, function(nm) { a <- auc_ci_delong(predict_prob_panel(fits_all[[nm]], X), y); data.table(algorithm = nm, apparent_full = a$auc) }))
tab <- merge(tab, app_full, by = "algorithm", all.x = TRUE)

if (STRATUM == "pooled") {
  by_sex <- rbindlist(lapply(c("F", "M"), function(s) rbindlist(c(
    lapply(alg_names, function(nm) { d <- nested_pred[algorithm == nm & sex == s]; if (nrow(d)) auc_row(d, nm, "Nested CV")[, sex := s] }),
    lapply(alg_names, function(nm) { d <- internal_pred[algorithm == nm & sex == s]; if (nrow(d)) auc_row(d, nm, "Internal test")[, sex := s] }),
    unlist(lapply(names(ext), function(ch) lapply(alg_names, function(nm) { d <- external_pred[algorithm == nm & cohort == ch & sex == s]; if (nrow(d) > 5 && length(unique(d$obs)) == 2) auc_row(d, nm, ch)[, sex := s] })), recursive = FALSE)
  ))))
  fwrite(by_sex, file.path(DIR$tab, sprintf("diag_auc_%s_by_sex.csv", TAG)))
}

## ---- 6. per-CpG fixed-direction AUC -----------------------------------------------------------------------
cpg_auc <- rbindlist(lapply(panel, function(cg) {
  x_tr <- X[train_idx, cg]; y_tr <- as.character(y[train_idx])
  dir <- sign(mean(x_tr[y_tr == "RA"]) - mean(x_tr[y_tr == "Control"])); if (dir == 0) dir <- 1
  r <- data.table(cpg = cg, direction = ifelse(dir > 0, "higher in RA", "lower in RA"),
                  Training = univariate_auc(x_tr, y_tr, dir),
                  `Internal test` = univariate_auc(X[test_idx, cg], as.character(y[test_idx]), dir))
  for (ch in names(ext)) r[[ch]] <- univariate_auc(ext[[ch]]$M[cg, ], ext[[ch]]$y, dir)
  r
}), fill = TRUE)
cpg_auc[, `:=`(pipeline = PIPE_ID, stratum = STRATUM)]

## ---- 7. reproducibility checks against the saved earlier-script outputs ---------------------------------------------
chk <- function(what, new, old) log(sprintf("CHECK %s: max |new - saved| = %.4f (n = %d)", what, max(abs(new - old), na.rm = TRUE), length(new)))
pref <- c(p1 = "_moduledmr", p2 = "", p8 = "_celldmc")[PIPE_ID]
if (!is.na(pref)) {
  sm <- file.path(DIR$tab, sprintf("nested_cv_diagnostic_%s%s_summary.csv", STRATUM, pref))
  we <- file.path(DIR$tab, sprintf("nested_cv_diagnostic_%s%s_with_external.csv", STRATUM, pref))
  if (file.exists(sm)) { o <- fread(sm); m <- merge(tab[evaluation == "Nested CV", .(algorithm, auc)], o[, .(algorithm, old = nested_auc)], by = "algorithm"); chk("nested-CV AUC", m$auc, m$old) }
  if (file.exists(we)) {
    o <- fread(we)
    if (!"cohort" %in% names(o)) o[, cohort := if (STRATUM == "male") "E-MTAB-6988" else "GSE111942"]
    m <- merge(tab[evaluation %in% c("GSE111942", "E-MTAB-6988"), .(algorithm, cohort = evaluation, auc)], o[, .(algorithm, cohort, old = external_auc)], by = c("algorithm", "cohort"))
    for (ch in unique(m$cohort)) chk(paste("external AUC", ch), m[cohort == ch, auc], m[cohort == ch, old])
  }
}
if (PIPE_ID == "p2") {
  o <- fread(file.path(DIR$tab, sprintf("diagnostic_panel_auc_%s.csv", STRATUM)))
  m <- merge(tab[evaluation == "Internal test", .(algorithm, auc)], o[, .(algorithm, old = internal_test_auc)], by = "algorithm"); chk("internal-test AUC (04/05)", m$auc, m$old)
}

saveRDS(list(pipeline = PIPE_ID, stratum = STRATUM, panel = panel, nested = nested_pred, train = train_pred, internal = internal_pred, external = external_pred,
             auc_table = tab, cpg_auc = cpg_auc, n_train = length(train_idx), n_test = length(test_idx), ext_missing = lapply(ext, `[[`, "missing")),
        file.path(DIR$proc, sprintf("diag_pred_%s.rds", TAG)))
fwrite(tab, file.path(DIR$tab, sprintf("diag_auc_%s.csv", TAG)))
fwrite(cpg_auc, file.path(DIR$tab, sprintf("diag_cpg_auc_%s.csv", TAG)))
print(dcast(tab, algorithm ~ evaluation, value.var = "auc")[, .SD, .SDcols = c("algorithm", intersect(c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988"), tab$evaluation))])
log("DONE")
