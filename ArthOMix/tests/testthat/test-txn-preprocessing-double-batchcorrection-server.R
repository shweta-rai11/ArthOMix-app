## Module 1 (Transcriptomics) - Preprocessing: a dataset that is already
## batch-corrected (the bundled merged cohort, or anything activated from the
## Batch Correction tab after a correction) must not be corrected a second time
## unless the user ticks the explicit confirmation (validation 2026-12-03).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "01_Data", "mod_dataset.R"))
source_from_app_root(file.path("R", "transcriptomics", "03_Preprocessing_Batch_Correction", "mod_preprocessing_explore.R"))
source_from_app_root(file.path("R", "transcriptomics", "03_Preprocessing_Batch_Correction", "mod_preprocessing.R"))

test_that("pp_dataset_is_batch_corrected() reads the explicit flag and falls back to the bundled-reference flag", {
  expect_true(pp_dataset_is_batch_corrected(list(batch_corrected = TRUE, is_bundled_reference = FALSE)))
  expect_false(pp_dataset_is_batch_corrected(list(batch_corrected = FALSE, is_bundled_reference = TRUE)))
  expect_true(pp_dataset_is_batch_corrected(list(is_bundled_reference = TRUE)))
  expect_false(pp_dataset_is_batch_corrected(list(is_bundled_reference = FALSE)))
  expect_false(pp_dataset_is_batch_corrected(list()))
})

test_that("pp_double_correction_message() blocks only an unconfirmed second correction", {
  expect_null(pp_double_correction_message(input_corrected = FALSE, skip = FALSE, confirmed = FALSE))
  expect_null(pp_double_correction_message(input_corrected = TRUE, skip = TRUE, confirmed = FALSE))
  expect_null(pp_double_correction_message(input_corrected = TRUE, skip = FALSE, confirmed = TRUE))
  msg <- pp_double_correction_message(input_corrected = TRUE, skip = FALSE, confirmed = FALSE)
  expect_true(grepl("already batch-corrected", msg, fixed = TRUE))
  expect_true(grepl("Skip batch correction", msg, fixed = TRUE))
})

test_that("the study-wise meta-analysis note reflects whether the merged input was already batch-corrected", {
  expect_true(grepl("^No batch correction is applied", pp_meta_batch_note(FALSE)))
  flagged <- pp_meta_batch_note(TRUE)
  expect_false(grepl("No batch correction applied", flagged, fixed = TRUE))
  expect_true(grepl("already batch-corrected", flagged, fixed = TRUE))
})

pp_double_run <- function(dataset, skip_combat = FALSE, confirm = NULL, activate = FALSE) {
  out <- list()
  shiny::testServer(mod_preprocessing_server, args = list(id = "pp", dataset = dataset, results = shiny::reactiveValues()), {
    session$setInputs(preloaded_selected = "__current__", preloaded_log2 = "skip")
    session$setInputs(preloaded_run = 1)
    session$setInputs(merge_mode = "own")
    session$setInputs(merge_btn = 1)
    out$merged_flag <<- isTRUE(merged()$batch_corrected)
    session$setInputs(color_by = "group", batch_col = "batch", norm_method = "skip", skip_combat = skip_combat,
                      protect_cols = "group", correction_method = "combat", mad_k = 3, min_pct = 0, variance_pct = 0)
    if (!is.null(confirm)) session$setInputs(recorrect_confirm = confirm)
    session$setInputs(run_btn = 1)
    out$result <<- tryCatch(result(), error = function(e) e)
    if (activate && !inherits(out$result, "error")) {
      session$setInputs(activate_btn = 1)
      out$active_flag <<- dataset$batch_corrected
    }
  })
  out
}

test_that("an already-corrected input is blocked from a second correction, allowed with 'skip', and allowed after explicit confirmation", {
  fx <- fx_batch_signal_data(seed = 31)
  mk <- function() shiny::reactiveValues(expr = fx$expr, meta = fx$meta, source = "Uploaded dataset: fx.csv",
                                          source_type = "uploaded", is_bundled_reference = FALSE, batch_corrected = TRUE)
  blocked <- pp_double_run(mk())
  expect_true(blocked$merged_flag)
  expect_s3_class(blocked$result, "error")
  expect_true(grepl("already batch-corrected", conditionMessage(blocked$result), fixed = TRUE))

  skipped <- pp_double_run(mk(), skip_combat = TRUE)
  expect_false(inherits(skipped$result, "error"))
  expect_true(isTRUE(skipped$result$batch_corrected))

  confirmed <- pp_double_run(mk(), confirm = TRUE)
  expect_false(inherits(confirmed$result, "error"))
  expect_true(isTRUE(confirmed$result$input_batch_corrected))
})

test_that("activating a corrected run sets dataset$batch_corrected; a normalise-only run on uncorrected input does not", {
  fx <- fx_batch_signal_data(seed = 32)
  mk <- function() shiny::reactiveValues(expr = fx$expr, meta = fx$meta, source = "Uploaded dataset: fx.csv",
                                          source_type = "uploaded", is_bundled_reference = FALSE)
  corrected <- pp_double_run(mk(), activate = TRUE)
  expect_false(corrected$merged_flag)
  expect_false(inherits(corrected$result, "error"))
  expect_true(isTRUE(corrected$active_flag))

  plain <- pp_double_run(mk(), skip_combat = TRUE, activate = TRUE)
  expect_false(isTRUE(plain$active_flag))
})

test_that("the bundled merged cohort is flagged already batch-corrected and cannot be re-corrected without confirmation", {
  d0 <- load_default_dataset()
  dataset <- shiny::reactiveValues(expr = d0$expr, meta = d0$meta, source = d0$source, source_type = "preloaded")
  shiny::testServer(mod_preprocessing_server, args = list(id = "pp", dataset = dataset, results = shiny::reactiveValues()), {
    session$setInputs(preloaded_selected = "__default_merged__", preloaded_log2 = "auto")
    session$setInputs(preloaded_run = 1)
    session$setInputs(merge_mode = "own")
    session$setInputs(merge_btn = 1)
    expect_true(isTRUE(merged()$batch_corrected))
    session$setInputs(color_by = "group", batch_col = "dataset", norm_method = "skip",
                       skip_combat = FALSE, mad_k = 3, min_pct = 0, variance_pct = 0)
    session$setInputs(run_btn = 1)
    err <- tryCatch(result(), error = function(e) e)
    expect_s3_class(err, "error")
    expect_true(grepl("already batch-corrected", conditionMessage(err), fixed = TRUE))
  })
})
