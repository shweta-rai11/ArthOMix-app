## Module 3 (Multiomics) - B-019 interim fix: the preloaded analysis cells
## hold only the features selected using ALL patients' outcomes, so every
## dataset built from them must carry preselected = TRUE and every
## performance/association output must be shown under the warning box.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "multiomics", "functions", "multiomics_plots.R"))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))
source_from_app_root(file.path("R", "multiomics", "functions", "multiomics_helpers.R"))
source_from_app_root(file.path("R", "multiomics", "functions", "multiomics_integration_helpers.R"))
source_from_app_root(file.path("R", "multiomics", "04_SNF_Clustering", "snf_clustering_helpers.R"))
source_from_app_root(file.path("R", "multiomics", "01_Data_Workspace", "multiomics_dataset_helpers.R"))
source_from_app_root(file.path("R", "multiomics", "01_Data_Workspace", "mod_multi_mofa_engine.R"))
source_from_app_root(file.path("R", "multiomics", "01_Data_Workspace", "mod_multi_mofa.R"))
source_from_app_root(file.path("R", "multiomics", "01_Data_Workspace", "mod_multi_dataset.R"))
source_from_app_root(file.path("R", "multiomics", "03_DIABLO_SNF_Integration", "mod_multi_integration.R"))
source_from_app_root(file.path("R", "multiomics", "05_Biomarker_Discovery", "multiomics_biomarker_plots.R"))

b019_upload_fixture <- function(n = 20, seed = 1900) {
  set.seed(seed)
  ids <- paste0("S", seq_len(n))
  list(
    expr = matrix(rnorm(n * 10), n, 10, dimnames = list(ids, paste0("g", 1:10))),
    meth = matrix(rnorm(n * 10), n, 10, dimnames = list(ids, paste0("cg", 1:10))),
    meta = data.frame(outcome = rep(c("HC", "RA"), each = n / 2), row.names = ids, stringsAsFactors = FALSE)
  )
}

test_that("mi_preloaded_cell_dataset() returns preselected = TRUE (with a note) for every preloaded cell that loads", {
  keys <- vapply(MULTI_CELLS, function(c) c$key, character(1))
  loaded <- lapply(stats::setNames(keys, keys), mi_preloaded_cell_dataset)
  ok <- vapply(loaded, function(d) isTRUE(d$ok), logical(1))
  skip_if(!any(ok), "no preloaded Multi-Omics cell is available in this deployment")
  for (k in keys[ok]) {
    d <- loaded[[k]]
    expect_true(isTRUE(d$preselected), info = k)
    expect_true(is.character(d$preselection_note) && nzchar(d$preselection_note), info = k)
    expect_identical(d$cell_key, k)
    expect_true(mi_is_preselected(d), info = k)
    expect_true(isTRUE(mi_preselection_info(d)$preselected), info = k)
  }
})

test_that("an unknown cell does not claim to be a dataset, and upload-style datasets are NOT preselected", {
  expect_false(isTRUE(mi_preloaded_cell_dataset("no_such_cell")$ok))
  fx <- b019_upload_fixture()
  upload <- list(ok = TRUE, layers = list(Transcriptomics = fx$expr, Methylomics = fx$meth), sample_meta = fx$meta)
  expect_false(mi_is_preselected(upload))
  expect_null(mi_preselection_info(upload))
  expect_false(mi_is_preselected(NULL))
  md <- list(active = TRUE, source = "upload", layers = upload$layers, sample_meta = fx$meta, layer_meta = list())
  expect_false(isTRUE(sfc_active_dataset(md)$preselected))
  md$preselected <- TRUE; md$preselected_cell <- "female_Adalimumab"
  act <- sfc_active_dataset(md)
  expect_true(isTRUE(act$preselected))
  expect_identical(act$cell_key, "female_Adalimumab")
})

test_that("mi_preselection_warning_ui() renders the required sentence, and nothing for outcome-blind data", {
  expect_null(mi_preselection_warning_ui(NULL))
  html <- as.character(mi_preselection_warning_ui(list(preselected = TRUE, note = MI_PRESELECTION_NOTE, nested = NULL)))
  expect_true(grepl("selected using all patients' response labels", html, fixed = TRUE))
  expect_true(grepl("NOT estimates of predictive accuracy", html, fixed = TRUE))
  nested <- list(cell_label = "Female - Adalimumab (response)", table = "Table 29", auroc = 0.404, ci_lo = 0.215, ci_hi = 0.592, n = 27L)
  html2 <- as.character(mi_preselection_warning_ui(list(preselected = TRUE, note = MI_PRESELECTION_NOTE, nested = nested)))
  expect_true(grepl("AUROC 0.404", html2, fixed = TRUE))
  expect_true(grepl("not distinguishable from chance", html2, fixed = TRUE))
})

test_that("mi_metric_label() keeps the label on outcome-blind data and says 'outcome-selected panel (optimistic)' otherwise", {
  lbl <- "AUROC (pooled out-of-fold predictions, per-fold refits; DeLong 95% CI)"
  expect_identical(mi_metric_label(lbl, FALSE, "AUROC"), lbl)
  out <- mi_metric_label(lbl, TRUE, "AUROC")
  expect_true(grepl("on an outcome-selected panel (optimistic)", out, fixed = TRUE))
  expect_false(grepl("out-of-fold", out, fixed = TRUE))
})

test_that("mi_nested_reference() returns the stored nested row for the same cell (Table 29 by sex + drug, Table 34 by sex)", {
  t29 <- multi_read_registry_table("DIABLO performance - drug x sex (response)")
  t34 <- multi_read_registry_table("DIABLO performance - response (drug-pooled)")
  skip_if(!isTRUE(t29$ok) || !isTRUE(t34$ok), "nested DIABLO performance tables not available in this deployment")
  for (cell in MULTI_CELLS) {
    ref <- mi_nested_reference(cell$key)
    expect_false(is.null(ref), info = cell$key)
    src <- if (is.na(cell$drug)) t34$df[t34$df$sex == cell$sex, ] else t29$df[t29$df$sex == cell$sex & t29$df$drug == cell$drug, ]
    expect_equal(nrow(src), 1L, info = cell$key)
    expect_equal(ref$auroc, src$auroc, info = cell$key)
    expect_equal(ref$ci_lo, src$ci_lo, info = cell$key)
    expect_equal(ref$ci_hi, src$ci_hi, info = cell$key)
    expect_identical(ref$table, if (is.na(cell$drug)) "Table 34" else "Table 29")
  }
  expect_null(mi_nested_reference("no_such_cell"))
  expect_null(mi_nested_reference(NULL))
})

test_that("Dataset Workspace: loading a preloaded cell sets multi_dataset$preselected, and the pipeline-switch reset clears it", {
  skip_if(!isTRUE(mi_preloaded_cell_dataset("female_Adalimumab")$ok), "preloaded cell not available in this deployment")
  multi_dataset <- shiny::reactiveValues(active = FALSE, source = NULL, layers = list(), layer_meta = list(), sample_meta = NULL)
  multi_results <- shiny::reactiveValues()
  shiny::testServer(mod_multi_dataset_server, args = list(id = "ds", multi_dataset = multi_dataset, multi_results = multi_results), {
    session$setInputs(dataset_source = "preloaded")
    expect_false(mi_is_preselected(multi_dataset))
    session$setInputs(preloaded_pick = "ra_antitnf")
    session$setInputs(preloaded_cell = "female_Adalimumab")
    session$setInputs(load_preloaded_btn = 1)
    expect_true(isTRUE(multi_dataset$preselected))
    expect_identical(multi_dataset$preselected_cell, "female_Adalimumab")
    expect_true(mi_is_preselected(multi_dataset))
    session$setInputs(dataset_source = "upload")
    expect_false(isTRUE(multi_dataset$preselected))
    expect_null(multi_dataset$preselected_cell)
    expect_false(mi_is_preselected(multi_dataset))
  })
})

test_that("Integration: the preloaded source carries the warning; an uploaded Active dataset does not", {
  skip_if(!isTRUE(mi_preloaded_cell_dataset("female_Adalimumab")$ok), "preloaded cell not available in this deployment")
  fx <- b019_upload_fixture()
  multi_dataset <- shiny::reactiveValues(
    active = TRUE, source = "upload", layers = list(Transcriptomics = fx$expr, Methylomics = fx$meth),
    layer_meta = list(), sample_meta = fx$meta, preselected = FALSE
  )
  shiny::testServer(mod_multi_integration_server, args = list(id = "mi", multi_dataset = multi_dataset), {
    session$setInputs(data_source = "active")
    expect_false(isTRUE(mi_dataset()$preselected))
    expect_null(mi_presel())
    expect_false(grepl("In-sample result", as.character(output$source_note$html), fixed = TRUE))

    session$setInputs(data_source = "preloaded", preloaded_cell = "female_Adalimumab")
    expect_true(isTRUE(mi_dataset()$preselected))
    info <- mi_presel()
    expect_true(isTRUE(info$preselected))
    expect_identical(info$cell_key, "female_Adalimumab")
    expect_true(grepl("In-sample result", as.character(output$source_note$html), fixed = TRUE))
  })
})

test_that("Integration: an Active dataset that came from a preloaded cell is still flagged", {
  fx <- b019_upload_fixture()
  multi_dataset <- shiny::reactiveValues(
    active = TRUE, source = "preloaded", layers = list(Transcriptomics = fx$expr, Methylomics = fx$meth),
    layer_meta = list(), sample_meta = fx$meta, preselected = TRUE, preselected_cell = "female_Adalimumab",
    preselection_note = MI_PRESELECTION_NOTE
  )
  shiny::testServer(mod_multi_integration_server, args = list(id = "mi", multi_dataset = multi_dataset), {
    session$setInputs(data_source = "active")
    expect_true(isTRUE(mi_presel()$preselected))
    expect_identical(mi_presel()$cell_key, "female_Adalimumab")
  })
})

test_that("mb_roc_plot() labels a CV ROC computed on a preselected panel as optimistic", {
  skip_if_not_installed("pROC")
  set.seed(1901)
  y <- rep(c(0, 1), each = 15); s <- y + rnorm(30)
  roc <- pROC::roc(y, s, quiet = TRUE, direction = "<")
  cv <- list(roc = roc, auc = as.numeric(pROC::auc(roc)), folds = 5, n_used = 30, n_total = 30, pos_class = "R", neg_class = "NR")
  lab <- function(p) { b <- ggplot2::ggplot_build(p); unlist(lapply(b$data, function(d) if ("label" %in% names(d)) as.character(d$label))) }
  expect_false(any(grepl("outcome-selected panel", lab(mb_roc_plot(cv)), fixed = TRUE)))
  cv$preselected <- TRUE
  expect_true(any(grepl("outcome-selected panel (optimistic)", lab(mb_roc_plot(cv)), fixed = TRUE)))
})
