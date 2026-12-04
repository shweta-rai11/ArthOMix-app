## Module 2 (Methylomics) - B-012: the train-vs-test AUC note uses the test
## AUC confidence interval and test-set size, and never reports "no strong
## evidence of overfitting" on a test set too small to judge.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "13_Diagnostic_Classifier", "mod_methyl_diagnostic.R"))

test_that("a test AUC whose CI includes 0.5 is reported as not distinguishable from chance (0.754 train, 0.604 test, CI 0.40-0.80)", {
  note <- dxm_overfitting_note(0.754, NA_real_, 0.604, test_ci_lo = 0.40, test_ci_hi = 0.80, n_test = 24)
  expect_false(grepl("broadly consistent", note))
  expect_false(grepl("no strong evidence", note))
  expect_true(grepl("not distinguishable from chance", note))
  expect_true(grepl("not supported", note))
})

test_that("the same pair without a CI is still not called consistent (a 0.15 drop is substantial)", {
  note <- dxm_overfitting_note(0.754, NA_real_, 0.604)
  expect_false(grepl("broadly consistent", note))
  expect_false(grepl("no strong evidence", note))
  expect_true(grepl("substantial", note))
  expect_true(grepl("overfitting", note))
})

test_that("gap thresholds: >= 0.10 substantial, >= 0.05 moderate, otherwise similar", {
  big <- dxm_overfitting_note(0.95, 0.93, 0.84, test_ci_lo = 0.78, test_ci_hi = 0.90, n_test = 120)
  expect_true(grepl("substantial", big))
  mod <- dxm_overfitting_note(0.90, 0.89, 0.84, test_ci_lo = 0.78, test_ci_hi = 0.90, n_test = 120)
  expect_true(grepl("moderate", mod))
  expect_false(grepl("no strong evidence", mod))
  sim <- dxm_overfitting_note(0.86, 0.85, 0.84, test_ci_lo = 0.78, test_ci_hi = 0.90, n_test = 120)
  expect_true(grepl("no strong evidence of overfitting", sim))
})

test_that("'no strong evidence' is never stated for a small test set or a wide CI", {
  small_n <- dxm_overfitting_note(0.86, 0.85, 0.84, test_ci_lo = 0.76, test_ci_hi = 0.92, n_test = 25)
  expect_false(grepl("no strong evidence", small_n))
  expect_true(grepl("too small to judge", small_n))
  wide_ci <- dxm_overfitting_note(0.86, 0.85, 0.84, test_ci_lo = 0.70, test_ci_hi = 0.95, n_test = 60)
  expect_false(grepl("no strong evidence", wide_ci))
  expect_true(grepl("too small to judge", wide_ci))
})

test_that("existing three-argument callers keep working", {
  expect_true(grepl("overfitting", dxm_overfitting_note(train_auc = 0.99, cv_auc = 0.95, test_auc = 0.6)))
  expect_equal(dxm_overfitting_note(NA_real_, 0.8, 0.8), "Not enough completed evaluations yet to assess overfitting.")
  expect_true(grepl("internal validation", dxm_overfitting_note(0.9, 0.9, 0.7, test_label = "internal validation")))
})
