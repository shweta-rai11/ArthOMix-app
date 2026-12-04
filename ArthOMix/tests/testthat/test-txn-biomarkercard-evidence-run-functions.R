## Module 1 (Transcriptomics) - Biomarker Card: Expression Evidence must say which
## DE run it shows (B-005), default to the pooled run, label the in-sample
## single-gene ROC honestly, and not count small-sample / probable-separation
## panels as supporting evidence (validation 2026-12-03).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))
source_from_app_root(file.path("R", "transcriptomics", "17_Biomarker_Card", "mod_biomarkercard.R"))

bc_run <- function(contrast, n, method = "limma") {
  list(contrast = contrast, method = method, n_samples = n,
       table = data.frame(gene = c("G1", "G2"), logFC = c(1.2, -0.3), adj.P.Val = c(0.001, 0.4),
                          direction = c("Up", "Not significant"), stringsAsFactors = FALSE))
}

test_that("tbc_default_dge_run_id() prefers the latest pooled run and falls back to the most recent run", {
  runs <- list(run1 = bc_run("RA vs HC (group)", 232),
               run2 = bc_run("RA vs HC (group) (sex = F)", 180),
               run3 = bc_run("RA vs HC (group) (sex = M)", 52))
  expect_identical(tbc_default_dge_run_id(runs), "run1")
  expect_identical(tbc_default_dge_run_id(runs[c("run2", "run3")]), "run3")
  expect_null(tbc_default_dge_run_id(list()))

  expect_true(tbc_dge_run_is_pooled("RA vs HC (group)"))
  expect_true(tbc_dge_run_is_pooled("RA vs HC (group) adjusted for sex"))
  expect_false(tbc_dge_run_is_pooled("RA vs HC (group) (sex = F)"))
  expect_false(tbc_dge_run_is_pooled("RA vs HC (group) (group x sex interaction)"))
  runs2 <- c(runs, list(run4 = bc_run("RA vs HC (group) adjusted for sex", 232)))
  expect_identical(tbc_default_dge_run_id(runs2), "run4")
})

test_that("Expression Evidence states the contrast, method and n of the DE run it shows", {
  runs <- list(run1 = bc_run("RA vs HC (group)", 232), run2 = bc_run("RA vs HC (group) (sex = M)", 52))
  meta <- tbc_dge_run_meta(runs, "run2")
  txt <- tbc_expression_run_text(meta)
  expect_true(grepl("RA vs HC (group) (sex = M)", txt, fixed = TRUE))
  expect_true(grepl("limma", txt, fixed = TRUE))
  expect_true(grepl("n = 52", txt, fixed = TRUE))

  d <- list(gene = "G1", selected_run_table = runs$run1$table, selected_run_meta = tbc_dge_run_meta(runs, "run1"))
  html <- paste(as.character(tbc_section_expression_evidence(d)), collapse = " ")
  expect_true(grepl("RA vs HC (group)", html, fixed = TRUE))
  expect_true(grepl("n = 232", html, fixed = TRUE))
  expect_true(grepl("pooled", html, ignore.case = TRUE))
})

test_that("the in-sample single-gene ROC title and caption say the direction is chosen from the same data", {
  expect_true(grepl("in-sample", TBC_INSAMPLE_ROC_TITLE, ignore.case = TRUE))
  expect_true(grepl("direction chosen from the same data", TBC_INSAMPLE_ROC_TITLE, fixed = TRUE))
  expect_true(grepl("0.5 by construction", TBC_INSAMPLE_ROC_CAPTION, fixed = TRUE))
  ## the computation itself is unchanged: pure noise still gives AUC >= 0.5 in-sample
  set.seed(5)
  y <- rep(c("Case", "Control"), each = 15)
  aucs <- vapply(1:20, function(i) tbc_single_gene_roc(rnorm(30), y, "Case", "Control")$auc, numeric(1))
  expect_true(all(aucs >= 0.5))
})

test_that("a panel flagged probable_separation or small_stratum is not counted as supporting evidence", {
  strong <- list(male = list(in_panel = TRUE, panel_size = 5, lr_cv_auc = 0.98, enet_cv_auc = 1, rf_cv_auc = 1, svm_cv_auc = 1,
                             lr_auc = 1, enet_auc = 1, rf_auc = 1, svm_auc = 1))
  expect_true(tbc_panel_has_useful_cv_auc(strong))

  sep <- strong; sep$male$probable_separation <- TRUE; sep$male$small_stratum <- TRUE; sep$male$min_group_n <- 12L
  expect_false(tbc_panel_has_useful_cv_auc(sep))
  small_only <- strong; small_only$male$small_stratum <- TRUE
  expect_false(tbc_panel_has_useful_cv_auc(small_only))

  ## an unflagged stratum alongside a flagged one still counts
  mixed <- c(sep, list(female = strong$male))
  expect_true(tbc_panel_has_useful_cv_auc(mixed))

  tbl <- tbc_multi_gene_perf_table(sep)
  expect_true(any(grepl("flagged: small sample", unlist(tbl), fixed = TRUE)))
  expect_true(all(is.na(attr(tbl, "best_cv_auc"))))
  expect_false(any(grepl("flagged", unlist(tbc_multi_gene_perf_table(strong)), fixed = TRUE)))

  d <- list(live = list(ok = FALSE), dge_hits = data.frame(direction = "Up", adj.P.Val = 0.001), diagnostic_match = sep)
  weak_single <- list(ok = TRUE, auc = 0.55)
  expect_equal(tbc_evidence_classification(d, ext = NULL, sgd = weak_single, sgcv = weak_single)$tier, "Candidate biomarker")
  d$diagnostic_match <- strong
  expect_equal(tbc_evidence_classification(d, ext = NULL, sgd = weak_single, sgcv = weak_single)$tier, "Supported candidate")
})

test_that("tbc_diagnostic_lookup() carries the published small-sample flags through to the card", {
  results <- list(diagnostic = list(male = list(genes = c("G1", "G2"), n_input = 2, n_samples = 19, enet_cv_auc = 1,
                                                 small_stratum = TRUE, min_group_n = 12L, probable_separation = TRUE)))
  hit <- tbc_diagnostic_lookup("G1", results)
  expect_true(isTRUE(hit$male$probable_separation))
  expect_true(isTRUE(hit$male$small_stratum))
  expect_equal(hit$male$min_group_n, 12L)
})
