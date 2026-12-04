## Module 1 (Transcriptomics) - Diagnostic Model: training-set class counts beside
## the training n, the probable-separation flag (AUC >= 0.99 with fewer than 20
## samples in the smaller class), and the tightened overfitting note
## (validation 2026-12-03, bug-fix guide section 1.7).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "transcriptomics", "10_Diagnostic_Model", "mod_diagnostic.R"))

diag_sep_fixture <- function(n_per_group = 15, n_genes = 8, shift = 5, seed = 122) {
  set.seed(seed)
  n <- n_per_group * 2
  y <- factor(rep(c("HC", "RA"), each = n_per_group), levels = c("HC", "RA"))
  expr <- matrix(rnorm(n_genes * n, mean = 8, sd = 1), n_genes, n, dimnames = list(paste0("G", 1:n_genes), paste0("S", 1:n)))
  expr[1, y == "RA"] <- expr[1, y == "RA"] + shift
  expr[2, y == "RA"] <- expr[2, y == "RA"] + shift * 0.8
  list(expr = expr, y = y)
}
diag_sep_params <- list(rf_mtry_mode = "manual", rf_mtry_manual = 3, rf_ntree = 100,
                        svm_cost_mode = "manual", svm_cost_manual = 1, test_frac = 0.3)

test_that("diag_probable_separation() is TRUE for AUC 1 with a smaller class of 12 and FALSE for AUC 0.85 with 100", {
  expect_true(diag_probable_separation(1, 12))
  expect_false(diag_probable_separation(0.85, 100))
  expect_true(diag_probable_separation(c(0.80, 0.99, NA), 19))
  expect_false(diag_probable_separation(1, 20))
  expect_false(diag_probable_separation(0.989, 12))
  expect_false(diag_probable_separation(c(NA_real_, NaN), 12))
  expect_false(diag_probable_separation(1, NULL))
})

test_that("diag_fit_sex() returns training-set class counts that sum to the training n (not the full-cohort counts)", {
  fx <- diag_sep_fixture(n_per_group = 15)
  fit <- diag_fit_sex(fx$expr, fx$y, params = diag_sep_params)
  expect_equal(fit$n_train_ref + fit$n_train_comp, fit$n_samples)
  expect_equal(fit$n_test_ref + fit$n_test_comp, fit$n_test)
  expect_equal(fit$n_train_ref + fit$n_test_ref, 15L)
  expect_lt(fit$n_train_comp, 15L)

  ## what the module adds after the fit: full-cohort counts (kept for backward compatibility) and group labels
  fit$n_ref <- 15L; fit$n_comp <- 15L; fit$ref_group <- "HC"; fit$comp_group <- "RA"
  txt <- diag_result_summary_text(fit)
  expect_true(grepl("training set", txt, ignore.case = TRUE))
  m <- regmatches(txt, regexec("([0-9]+) samples \\(([0-9]+) RA vs ([0-9]+) HC\\)", txt))[[1]]
  expect_length(m, 4)
  expect_equal(as.integer(m[3]) + as.integer(m[4]), as.integer(m[2]))
  expect_equal(as.integer(m[2]), fit$n_samples)
  expect_false(grepl("(15 vs 15)", txt, fixed = TRUE))
})

test_that("a perfectly separated small stratum is flagged probable_separation with a visible warning; a larger noisy one is not", {
  fx <- diag_sep_fixture(n_per_group = 12, shift = 8)
  fit <- diag_fit_sex(fx$expr, fx$y, params = diag_sep_params)
  expect_equal(fit$min_group_n, 12L)
  expect_true(isTRUE(fit$small_stratum))
  expect_true(isTRUE(fit$probable_separation))
  expect_gte(fit$separation_max_auc, 0.99)
  warn <- diag_separation_warning_text(fit)
  expect_true(grepl("very likely separation/overfitting, not evidence of a perfect classifier", warn, fixed = TRUE))
  expect_true(grepl("24 samples", warn, fixed = TRUE))

  fx_big <- diag_sep_fixture(n_per_group = 25, shift = 8)
  fit_big <- diag_fit_sex(fx_big$expr, fx_big$y, params = diag_sep_params)
  expect_false(isTRUE(fit_big$probable_separation))
  expect_null(diag_separation_warning_text(fit_big))
})

test_that("diag_attach_headline() also raises the flag when only the nested-CV AUC reaches 0.99 in a small stratum", {
  fit <- list(leakage_safe = FALSE, min_group_n = 12L, probable_separation = FALSE)
  nested <- list(pooled = list(available = TRUE, auc = 0.995, ci_lo = 0.9, ci_hi = 1, n = 24), per_fold = data.frame(), outer_k = 5)
  expect_true(isTRUE(diag_attach_headline(fit, nested)$probable_separation))
  fit_big <- list(leakage_safe = FALSE, min_group_n = 100L, probable_separation = FALSE)
  expect_false(isTRUE(diag_attach_headline(fit_big, nested)$probable_separation))
})

test_that("diag_overfit_note() warns at a 0.10 (substantial) and 0.05 (moderate) drop and never calls a small test set consistent", {
  sub <- diag_overfit_note(train_auc = 0.95, cv_auc = 0.84, test_auc = NA_real_, n_test = 50)
  expect_equal(sub$level, "substantial")
  expect_true(grepl("substantial drop", sub$text, ignore.case = TRUE))

  ## the old rule (train >= 0.95 and gap >= 0.25) said nothing here
  old_silent <- diag_overfit_note(train_auc = 0.90, cv_auc = 0.75, test_auc = 0.88, n_test = 60)
  expect_equal(old_silent$level, "substantial")

  mod <- diag_overfit_note(train_auc = 0.90, cv_auc = 0.84, test_auc = 0.89, n_test = 60)
  expect_equal(mod$level, "moderate")
  expect_true(grepl("moderate", mod$text, ignore.case = TRUE))

  ## the drop to the internal test split counts too
  by_test <- diag_overfit_note(train_auc = 0.92, cv_auc = 0.91, test_auc = 0.80, n_test = 60)
  expect_equal(by_test$level, "substantial")

  small <- diag_overfit_note(train_auc = 0.90, cv_auc = 0.89, test_auc = 0.90, n_test = 12)
  expect_equal(small$level, "small_test")
  expect_true(grepl("12", small$text, fixed = TRUE))
  expect_false(grepl("is consistent|are consistent|no evidence of overfitting", small$text, ignore.case = TRUE))

  ok <- diag_overfit_note(train_auc = 0.90, cv_auc = 0.89, test_auc = 0.90, n_test = 40)
  expect_equal(ok$level, "none")
  expect_null(ok$text)
})
