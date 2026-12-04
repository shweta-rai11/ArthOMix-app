## Module 2 (Methylomics) - Biomarker Card single-CpG ROC: the in-sample curve
## takes its direction from the same data (pROC direction = "auto"), so it is
## >= 0.5 by construction. The result and every label must say so.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "annotation.R"))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))
source_from_app_root(file.path("R", "methylomics", "15_Biomarker_Analysis", "mod_methyl_biomarkercard.R"))

test_that("bc_single_cpg_roc() flags its AUC as in-sample with a data-chosen direction", {
  set.seed(4)
  y <- rep(c("Case", "Control"), each = 20)
  aucs <- vapply(1:30, function(i) {
    res <- bc_single_cpg_roc(runif(40), y, "Case", "Control")
    expect_true(res$ok)
    expect_true(isTRUE(res$in_sample))
    expect_true(isTRUE(res$direction_from_data))
    res$auc
  }, numeric(1))
  ## This is the property the label has to disclose: pure noise never scores below 0.5 here.
  expect_true(all(aucs >= 0.5))
})

test_that("the in-sample ROC title and note state that it is in-sample and that the direction came from the same data", {
  expect_true(grepl("in-sample", BC_INSAMPLE_ROC_TITLE, ignore.case = TRUE))
  expect_true(grepl("direction chosen from the same data", BC_INSAMPLE_ROC_TITLE))
  expect_true(grepl("0.5", BC_INSAMPLE_ROC_NOTE, fixed = TRUE))
  expect_true(grepl("by construction", BC_INSAMPLE_ROC_NOTE))
  expect_false(grepl("(training)", BC_INSAMPLE_ROC_TITLE, fixed = TRUE))
})

test_that("the Biomarker-performance and Signature-comparison sections print the in-sample note next to the single-CpG AUC", {
  set.seed(9)
  y <- rep(c("Case", "Control"), each = 15)
  sgd <- bc_single_cpg_roc(c(rnorm(15, 0.6, 0.05), rnorm(15, 0.4, 0.05)), y, "Case", "Control")
  sgcv <- list(ok = FALSE, reason = "not run")
  html_perf <- as.character(bc_section_biomarker_performance(list(), sgd, sgcv))
  expect_true(grepl("direction chosen from the same data", html_perf, fixed = TRUE))
  p <- bc_plot_roc(sgd$roc_obj, BC_INSAMPLE_ROC_TITLE, sgd$auc, sgd$ci_lo, sgd$ci_hi, caption = BC_INSAMPLE_ROC_NOTE)
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$title, BC_INSAMPLE_ROC_TITLE)
  expect_equal(p$labels$caption, BC_INSAMPLE_ROC_NOTE)
})
