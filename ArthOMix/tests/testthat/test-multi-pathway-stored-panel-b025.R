## Validation 2026-12-03, B-025: Multi-Omics Pathways could not run from the preloaded candidate
## panel in a new session ("Candidate data: Not ready"), and Run failed silently. The panel was
## built only from this session's live DIABLO/SNF results. It is now seeded from the stored
## DIABLO panel of the chosen cohort, labelled as exploratory, and Run always says why it
## cannot proceed. The gometh array type also follows the data (the preloaded cohort is EPIC).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))
for (f in arthomix_multiomics_source_files(app_dir)[-(1:2)]) source_from_app_root(f)

test_that("a new session gets candidates from the stored panel of the default cohort", {
  cohort <- unname(MP_PRELOADED_COHORTS[1])
  bi <- mp_build_preloaded_input(shiny::reactiveValues(), shiny::reactiveValues(layers = list()), NULL, NULL, cohort, character(0))
  expect_true(bi$ok)
  expect_true(bi$from_stored_panel)
  expect_gt(nrow(bi$df), 10)
  expect_true(all(bi$df$evidence_source %in% c("DIABLO (stored panel)", "Custom")))
  expect_match(bi$source_detail, "Exploratory")
  expect_match(bi$source_detail, "exploratory_not_significant")
})

test_that("a sex filter restricts the stored panel to that sex", {
  cohort <- unname(MP_PRELOADED_COHORTS[1])
  all <- mp_stored_panel_pool(cohort)
  fem <- mp_stored_panel_pool(cohort, "female")
  expect_true(fem$ok)
  expect_lt(nrow(fem$df), nrow(all$df))
})

test_that("live session results take precedence over the stored panel", {
  real <- mcc_candidate_pool
  assign("mcc_candidate_pool", function(...) list(ok = TRUE, df = data.frame(
    feature = "TNF", omics = "Transcriptomics", diablo = TRUE, joint = TRUE, snf = FALSE, custom = FALSE,
    selection_frequency = 1, stability_category = "Stable", id_type = "Gene symbol")), envir = globalenv())
  on.exit(assign("mcc_candidate_pool", real, envir = globalenv()), add = TRUE)
  bi <- mp_build_preloaded_input(shiny::reactiveValues(), shiny::reactiveValues(layers = list()), NULL, NULL,
                                 unname(MP_PRELOADED_COHORTS[1]), character(0))
  expect_false(isTRUE(bi$from_stored_panel))
  expect_identical(bi$df$feature, "TNF")
})

test_that("array type for gometh follows the data", {
  expect_identical(mp_guess_array_type("preloaded"), "EPIC")
  expect_identical(mp_guess_array_type("active", 850000L), "EPIC")
  expect_identical(mp_guess_array_type("active", 450000L), "450K")
})

test_that("Run on the default preloaded cohort in a new session produces a result, not silence", {
  skip_if_not_installed("clusterProfiler"); skip_if_not_installed("org.Hs.eg.db")
  shiny::testServer(mod_multi_pathway_server, args = list(id = "mp", multi_dataset = shiny::reactiveValues(active = FALSE, layers = list()),
                                                          multi_results = shiny::reactiveValues()), {
    session$setInputs(data_source = "preloaded", cohort = unname(MP_PRELOADED_COHORTS[1]), source = "All candidates",
                      sex = "", expr_layer = "(none)", meth_layer = "(none)", database = "GO_BP", method = "ORA",
                      pval_cut = 1, fdr_cut = 0.25, min_size = 5, max_size = 500, probe_bias = FALSE,
                      background = "entire_database", species = "human")
    expect_match(fx_html_text(output$readiness_ui), "Stored DIABLO panel")
    session$setInputs(run_btn = 1)
    expect_true(has_run())
    expect_false(is.null(result()))
  })
})
