## Integration test for the Feature Selection holdout -> Diagnostic Model leakage-safe wiring
## (Transcriptomics). This is the app's most sophisticated anti-leakage mechanism and, per the
## 2026-09-23 Phase 1 testing audit, was previously exercised nowhere end-to-end:
##   mod_featureselection.R: fs_holdout_enabled/fs_holdout_frac reserve a hold-out sample set BEFORE
##     LASSO/RF/SVM-RFE selection, and publish it as results$featureselection[[sex]]$holdout_sample_ids.
##   mod_diagnostic.R: project_panel_genes() reads that field when panel_source == "project" and
##     threads it into diag_fit_sex(..., holdout_ids = ...), which forces diag_split_train_test()'s
##     train/test split to align exactly with Feature Selection's hold-out, returning leakage_safe = TRUE
##     only when that alignment succeeds.
##
## Both modules are run for real via shiny::testServer() against one shared `results` reactiveValues
## object, exactly the two-testServer-calls-sharing-one-results-object pattern used in
## test-multi-pipeline-handoffs.R. Nothing here is hand-fabricated: the holdout_sample_ids consumed by
## Diagnostic are the real ones Feature Selection published, and leakage_safe / the test-split sample
## IDs are read off the real diag_result_pooled() fit.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "transcriptomics", "09_Feature_Selection", "mod_featureselection.R"))
source_from_app_root(file.path("R", "transcriptomics", "10_Diagnostic_Model", "mod_diagnostic.R"))

## One shared 12-gene x 30-sample fixture (15 HC / 15 RA), 4 genes with a moderate planted RA shift
## (each informative gene separates the groups only partially, so LASSO, Random Forest and SVM-RFE all
## keep several of them and the consensus panel has >= 2 genes - the Diagnostic Model's minimum for a
## live project panel; a single perfectly separating gene would collapse SVM-RFE's panel to one gene). Feature Selection reads
## it via its own CSV upload path (data_source = "expr", which requires >=20 matched samples); the
## Diagnostic Model's `dataset` reactiveValues carries the exact same matrix/data.frame objects
## directly, so both modules see the identical sample-ID universe and can be wired together.
fsdx_fixture <- function(n_per_group = 15, seed = 4242) {
  set.seed(seed)
  n <- n_per_group * 2
  genes <- paste0("GENE", 1:12)
  samples <- paste0("S", seq_len(n))
  grp <- rep(c("HC", "RA"), each = n_per_group)
  expr <- matrix(rnorm(12 * n, mean = 8, sd = 1), 12, n, dimnames = list(genes, samples))
  expr[1:4, grp == "RA"] <- expr[1:4, grp == "RA"] + 2
  meta <- data.frame(sample = samples, group = grp, no_sex_signal = "unknown", stringsAsFactors = FALSE)

  dir <- tempfile("fsdx_fixture_")
  dir.create(dir)
  expr_path <- file.path(dir, "expr.csv")
  meta_path <- file.path(dir, "meta.csv")
  write.csv(data.frame(gene = rownames(expr), expr, check.names = FALSE), expr_path, row.names = FALSE)
  write.csv(meta, meta_path, row.names = FALSE)
  list(expr = expr, meta = meta, genes = genes, expr_path = expr_path, meta_path = meta_path)
}

## Runs Feature Selection's Pooled path (no sex column needed) for real, with the hold-out split
## either enabled or disabled, and returns the shared `results` reactiveValues it published into.
fsdx_run_featureselection <- function(fx, holdout_enabled, holdout_frac = 0.3, holdout_seed = 1234) {
  fs_dataset <- shiny::reactiveValues(expr = NULL, meta = NULL, source = "fs fixture", source_type = "preloaded")
  results <- shiny::reactiveValues()
  shiny::testServer(mod_featureselection_server, args = list(id = "fs", dataset = fs_dataset, results = results), {
    session$setInputs(data_source = "expr")
    session$setInputs(expr_file = fx_mkfile(fx$expr_path))
    session$setInputs(meta_file = fx_mkfile(fx$meta_path))
    session$setInputs(map_id = "sample", map_group = "group", map_sex = "no_sex_signal")
    session$setInputs(gene_source = "custom", gene_list = paste(fx$genes, collapse = ","))
    session$setInputs(ref_group = "HC", comp_group = "RA")
    session$setInputs(class_weight_mode = "equal",
                       rf_mtry_mode = "manual", rf_mtry_manual = 3, rf_ntree = 100,
                       svm_cost_mode = "manual", svm_cost_manual = 1)
    session$setInputs(fs_holdout_enabled = holdout_enabled, fs_holdout_frac = holdout_frac, fs_holdout_seed = holdout_seed)
    session$setInputs(run_pooled_btn = 1)
    invisible(fs_result_pooled())
  })
  results
}

test_that("Feature Selection's live holdout_sample_ids are recoverable and non-empty when the split is enabled", {
  fx <- fsdx_fixture()
  results <- fsdx_run_featureselection(fx, holdout_enabled = TRUE)
  pooled <- shiny::isolate(results$featureselection$pooled)
  expect_false(is.null(pooled))
  expect_gte(length(pooled$consensus_genes), 2)
  expect_gte(length(pooled$holdout_sample_ids), 4)
  expect_true(all(pooled$holdout_sample_ids %in% fx$meta$sample))
})

test_that("Diagnostic Model consuming a live project panel with a real FS holdout gets leakage_safe = TRUE, and its actual test-split sample IDs exactly equal the published holdout_sample_ids", {
  fx <- fsdx_fixture()
  results <- fsdx_run_featureselection(fx, holdout_enabled = TRUE)
  fs_holdout_ids <- shiny::isolate(results$featureselection$pooled$holdout_sample_ids)
  expect_gte(length(fs_holdout_ids), 4)

  diag_dataset <- shiny::reactiveValues(expr = fx$expr, meta = fx$meta, source = "diag fixture",
                                          source_type = "preloaded", is_bundled_reference = FALSE)
  shiny::testServer(mod_diagnostic_server, args = list(id = "diag", dataset = diag_dataset, results = results), {
    session$setInputs(panel_source = "project", ext_panel_choice = "pooled")
    session$setInputs(ref_group = "HC", comp_group = "RA", test_frac_pct = 30, class_weight_mode = "equal",
                       lr_cv_folds = 3, enet_cv_folds = 3, enet_alpha_grid = "0.5", enet_lambda_choice = "lambda.min",
                       enet_nlambda = 30, enet_type_measure = "auc",
                       rf_cv_folds = 3, rf_ntree = 100, rf_mtry_mode = "manual", rf_mtry_manual = 2,
                       rf_nodesize = 1, rf_maxnodes_unlimited = TRUE,
                       svm_cv_folds = 3, svm_kernel = "linear", svm_cost_mode = "manual", svm_cost_manual = 1,
                       svm_gamma_mode = "auto", svm_tolerance = 0.001)

    ## sanity: project_panel_genes() picks up the real live FS panel and hands its holdout_sample_ids
    ## straight through, unmodified
    cand <- project_panel_genes("pooled")
    expect_true(isTRUE(cand$is_live))
    expect_setequal(cand$holdout_sample_ids, fs_holdout_ids)

    session$setInputs(run_pooled_btn = 1)
    fit <- diag_result_pooled()

    ## the headline anti-leakage flag this whole mechanism exists to set
    expect_true(isTRUE(fit$leakage_safe))
    expect_false(is.null(results$diagnostic$pooled))
    expect_true(isTRUE(results$diagnostic$pooled$leakage_safe))

    ## the model's actual internal test split (read off the real fitted models' named prediction
    ## vectors, which carry the held-out samples' own IDs as names - not re-derived or fabricated)
    ## must be exactly the sample set Feature Selection published as its hold-out.
    rf_test_ids <- names(fit$rf$test$pred)
    svm_test_ids <- names(fit$svm$test$pred)
    expect_false(is.null(rf_test_ids))
    expect_false(is.null(svm_test_ids))
    expect_setequal(rf_test_ids, fs_holdout_ids)
    expect_setequal(svm_test_ids, fs_holdout_ids)
    expect_equal(fit$n_test, length(fs_holdout_ids))
  })
})

test_that("When the FS holdout is disabled, the live project panel carries no holdout_sample_ids and Diagnostic falls back to an ordinary (non leakage-safe) split", {
  fx <- fsdx_fixture()
  results <- fsdx_run_featureselection(fx, holdout_enabled = FALSE)
  pooled <- shiny::isolate(results$featureselection$pooled)
  expect_false(is.null(pooled))
  expect_gte(length(pooled$consensus_genes), 2)
  expect_length(pooled$holdout_sample_ids, 0)

  diag_dataset <- shiny::reactiveValues(expr = fx$expr, meta = fx$meta, source = "diag fixture",
                                          source_type = "preloaded", is_bundled_reference = FALSE)
  shiny::testServer(mod_diagnostic_server, args = list(id = "diag", dataset = diag_dataset, results = results), {
    session$setInputs(panel_source = "project", ext_panel_choice = "pooled")
    session$setInputs(ref_group = "HC", comp_group = "RA", test_frac_pct = 30, class_weight_mode = "equal",
                       lr_cv_folds = 3, enet_cv_folds = 3, enet_alpha_grid = "0.5", enet_lambda_choice = "lambda.min",
                       enet_nlambda = 30, enet_type_measure = "auc",
                       rf_cv_folds = 3, rf_ntree = 100, rf_mtry_mode = "manual", rf_mtry_manual = 2,
                       rf_nodesize = 1, rf_maxnodes_unlimited = TRUE,
                       svm_cv_folds = 3, svm_kernel = "linear", svm_cost_mode = "manual", svm_cost_manual = 1,
                       svm_gamma_mode = "auto", svm_tolerance = 0.001)

    cand <- project_panel_genes("pooled")
    expect_true(isTRUE(cand$is_live))
    expect_length(cand$holdout_sample_ids, 0)

    session$setInputs(run_pooled_btn = 1)
    fit <- diag_result_pooled()
    expect_false(isTRUE(fit$leakage_safe))
  })
})

test_that("When panel_source is not \"project\" (an own pasted gene list), Diagnostic never sees FS's holdout_sample_ids even though a real FS holdout exists, so leakage_safe stays FALSE via this path", {
  fx <- fsdx_fixture()
  results <- fsdx_run_featureselection(fx, holdout_enabled = TRUE)
  fs_holdout_ids <- shiny::isolate(results$featureselection$pooled$holdout_sample_ids)
  expect_gte(length(fs_holdout_ids), 4)

  diag_dataset <- shiny::reactiveValues(expr = fx$expr, meta = fx$meta, source = "diag fixture",
                                          source_type = "preloaded", is_bundled_reference = FALSE)
  shiny::testServer(mod_diagnostic_server, args = list(id = "diag", dataset = diag_dataset, results = results), {
    session$setInputs(panel_source = "own", gene_list = paste(fx$genes, collapse = "\n"))
    session$setInputs(ref_group = "HC", comp_group = "RA", test_frac_pct = 30, class_weight_mode = "equal",
                       lr_cv_folds = 3, enet_cv_folds = 3, enet_alpha_grid = "0.5", enet_lambda_choice = "lambda.min",
                       enet_nlambda = 30, enet_type_measure = "auc",
                       rf_cv_folds = 3, rf_ntree = 100, rf_mtry_mode = "manual", rf_mtry_manual = 2,
                       rf_nodesize = 1, rf_maxnodes_unlimited = TRUE,
                       svm_cv_folds = 3, svm_kernel = "linear", svm_cost_mode = "manual", svm_cost_manual = 1,
                       svm_gamma_mode = "auto", svm_tolerance = 0.001)

    cand <- own_panel_genes("pooled")
    expect_length(cand$holdout_sample_ids, 0)

    session$setInputs(run_pooled_btn = 1)
    fit <- diag_result_pooled()
    expect_false(isTRUE(fit$leakage_safe))
    ## the real FS holdout still exists in `results` (proving this isn't just "FS never ran") -
    ## it's simply not consulted on the "own panel" path.
    expect_gte(length(shiny::isolate(results$featureselection$pooled$holdout_sample_ids)), 4)
    expect_setequal(shiny::isolate(results$featureselection$pooled$holdout_sample_ids), fs_holdout_ids)
  })
})
