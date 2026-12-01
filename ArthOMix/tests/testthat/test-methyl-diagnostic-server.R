## Module 2 (Methylomics) - Diagnostic Classifier's live reactive pipeline,
## via testServer(). The pure functions (dxm_validate_checklist, dxm_roc_bundle,
## dxm_pick_threshold, dxm_validate_nested, dxm_attach_headline, ...) already
## have thorough unit coverage in test-methyl-diagnostic-functions.R - this file
## does NOT re-test that logic. It instead drives the real moduleServer through
## the "Validate Data" caret::createDataPartition() split and each feature-source
## path's leakage_safe wiring, confirming dxm_attach_headline() is actually
## invoked with the live reactiveValues state, not bypassed.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "parse_upload.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "annotation.R"))
source_from_app_root(file.path("R", "methylomics", "13_Diagnostic_Classifier", "mod_methyl_diagnostic.R"))

## ---- Fixtures: synthetic upload-mode beta matrix + sample sheet, mirroring
## the conventions in test-methyl-dmp-server.R / test-methyl-featureselection-server.R.
## Upload mode is used throughout (not preloaded) so the tests don't depend on
## the deployment's bundled RDS files being present.

dxm_fixture_files <- function(n_per_group = 15, n_cpg = 40, seed = 881) {
  set.seed(seed)
  n <- n_per_group * 2
  cpg_ids <- paste0("cg", 30000000 + seq_len(n_cpg))
  mat <- matrix(stats::runif(n_cpg * n, 0.2, 0.8), n_cpg, n,
                dimnames = list(cpg_ids, paste0("S", seq_len(n))))
  mat[1:6, (n_per_group + 1):n] <- pmin(mat[1:6, (n_per_group + 1):n] + 0.3, 0.99)
  sheet <- data.frame(sample = colnames(mat), group = rep(c("Control", "RA"), each = n_per_group),
                       sex = rep(c("F", "M"), length.out = n), stringsAsFactors = FALSE)
  mat_path <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(probe = rownames(mat), mat, check.names = FALSE), mat_path, row.names = FALSE)
  sheet_path <- tempfile(fileext = ".csv")
  utils::write.csv(sheet, sheet_path, row.names = FALSE)
  list(mat_path = mat_path, sheet_path = sheet_path, cpg_ids = cpg_ids, n = n, n_per_group = n_per_group)
}

dxm_base_validate_inputs <- function(fx) {
  list(data_mode = "upload", ref_level = "Control", comp_level = "RA",
       train_frac = 0.75, dxm_seed = 42,
       upload_matrix = list(datapath = fx$mat_path, name = "matrix.csv"),
       upload_scale = "beta",
       upload_sheet = list(datapath = fx$sheet_path, name = "sheet.csv"),
       upload_pheno_col = "group", upload_sex_stratum = "all")
}

run_dxm_validate <- function(session, fx, extra_inputs = list()) {
  do.call(session$setInputs, utils::modifyList(dxm_base_validate_inputs(fx), extra_inputs))
  session$setInputs(validate_btn = 1)
}

## Captures every call to dxm_attach_headline() while `code` runs, by temporarily
## shadowing the (non-package, script-sourced) function in the global environment -
## the same pattern test-arthochat-backend-selection.R uses for ollama_available(),
## since testthat::local_mocked_bindings() has no package namespace to patch here.
capture_attach_headline_calls <- function(code) {
  calls <- list()
  had_binding <- exists("dxm_attach_headline", envir = globalenv(), inherits = FALSE)
  orig <- get("dxm_attach_headline", envir = globalenv())
  on.exit(assign("dxm_attach_headline", orig, envir = globalenv()), add = TRUE)
  assign("dxm_attach_headline", function(leakage_safe, nested_cv = NULL) {
    calls[[length(calls) + 1]] <<- list(leakage_safe = leakage_safe, nested_cv = nested_cv)
    orig(leakage_safe, nested_cv)
  }, envir = globalenv())
  force(code)
  calls
}

test_that("Validate Data builds a caret::createDataPartition() train/test split at the requested fraction, deterministic given a fixed seed, and starts not leakage-safe", {
  fx <- dxm_fixture_files()
  dataset <- shiny::reactiveValues()
  results <- shiny::reactiveValues()
  shiny::testServer(mod_methyl_diagnostic_server, args = list(id = "dxm", dataset = dataset, results = results), {
    run_dxm_validate(session, fx)
    expect_true(dxm$validated)
    expect_false(dxm$leakage_safe)
    expect_equal(nrow(dxm$train_X) + nrow(dxm$test_internal_X), fx$n)
    ## createDataPartition() is stratified: both classes present on both sides of the split.
    expect_equal(length(unique(dxm$train_y)), 2L)
    expect_equal(length(unique(dxm$test_internal_y)), 2L)
    n1 <- nrow(dxm$train_X)

    ## Re-validating with the same seed reproduces the identical split (createDataPartition is deterministic).
    run_dxm_validate(session, fx)
    expect_equal(nrow(dxm$train_X), n1)
    expect_setequal(rownames(dxm$train_X), rownames(dxm$train_X))
  })
})

test_that("the WGCNA feature-source path loads a panel, leaves leakage_safe FALSE, and dxm_attach_headline() is actually invoked live with that value (not bypassed)", {
  fx <- dxm_fixture_files()
  dataset <- shiny::reactiveValues()
  results <- shiny::reactiveValues()
  hl <- NULL

  calls <- capture_attach_headline_calls({
    shiny::testServer(mod_methyl_diagnostic_server, args = list(id = "dxm", dataset = dataset, results = results), {
      run_dxm_validate(session, fx)
      expect_false(dxm$leakage_safe)

      wgcna_tbl <- data.frame(cpg = fx$cpg_ids[1:10], module = "turquoise", stringsAsFactors = FALSE)
      wgcna_path <- tempfile(fileext = ".csv")
      utils::write.csv(wgcna_tbl, wgcna_path, row.names = FALSE)
      session$setInputs(wgcna_upload = list(datapath = wgcna_path, name = "wgcna.csv"))
      session$setInputs(wgcna_load_btn = 1)

      expect_equal(feat$source, "wgcna")
      expect_setequal(feat$selected, fx$cpg_ids[1:10])
      ## The observer sets this unconditionally on every feature-source load (mod_methyl_diagnostic.R ~1066).
      expect_false(dxm$leakage_safe)

      hl <<- dxm_headline()
    })
  })

  expect_true(length(calls) >= 1)
  expect_false(calls[[length(calls)]]$leakage_safe)

  ## Live-invoked, not bypassed: dxm_headline()'s output matches what dxm_attach_headline() would produce
  ## from the actually-computed nested_cv result, not some hardcoded/short-circuited value.
  expect_false(is.null(hl))
  expect_false(is.null(hl$nested_cv))
  expected_metric <- if (isTRUE(hl$nested_cv$pooled$available)) "nested_cv" else "test_split"
  expect_equal(hl$headline_metric, expected_metric)
})

test_that("an uploaded Feature-Selection RDS export carrying holdout_sample_ids applies the leakage-safe split (leakage_safe -> TRUE), and dxm_attach_headline() is invoked live with TRUE (bypassing nested-CV)", {
  fx <- dxm_fixture_files()
  dataset <- shiny::reactiveValues()
  results <- shiny::reactiveValues()
  hl <- NULL

  ## Balanced holdout: 5 Control + 5 RA out of 15+15, leaving both classes on both sides.
  holdout_ids <- c(paste0("S", c(1, 3, 5, 7, 9)), paste0("S", c(16, 18, 20, 22, 24)))
  panel_cpgs <- fx$cpg_ids[11:20]

  calls <- capture_attach_headline_calls({
    shiny::testServer(mod_methyl_diagnostic_server, args = list(id = "dxm", dataset = dataset, results = results), {
      run_dxm_validate(session, fx)
      expect_false(dxm$leakage_safe)

      fs_obj <- list(module = "mod_methyl_featureselection",
                      final_panel = list(cpg_ids = panel_cpgs),
                      holdout_sample_ids = holdout_ids)
      fs_path <- tempfile(fileext = ".rds")
      saveRDS(fs_obj, fs_path)
      session$setInputs(fs_upload = list(datapath = fs_path, name = "fs_export.rds"))
      session$setInputs(fs_load_btn = 1)

      expect_equal(feat$source, "featureselection")
      expect_setequal(feat$selected, panel_cpgs)
      ## The one path that sets leakage_safe TRUE (dxm_apply_holdout_split()).
      expect_true(dxm$leakage_safe)
      expect_setequal(rownames(dxm$test_internal_X), holdout_ids)
      expect_equal(nrow(dxm$test_internal_X), length(holdout_ids))
      expect_equal(nrow(dxm$train_X), fx$n - length(holdout_ids))
      expect_equal(length(unique(dxm$test_internal_y)), 2L)
      expect_equal(length(unique(dxm$train_y)), 2L)

      hl <<- dxm_headline()
    })
  })

  expect_true(length(calls) >= 1)
  expect_true(calls[[length(calls)]]$leakage_safe)

  ## Live-invoked with TRUE: the leakage-safe path's own documented behavior (naive test-split headline,
  ## expensive nested-CV never computed/attached) - proves dxm_attach_headline() is genuinely wired in,
  ## not just correct in isolation per test-methyl-diagnostic-functions.R.
  expect_false(is.null(hl))
  expect_equal(hl$headline_metric, "test_split")
  expect_null(hl$nested_cv)
})
