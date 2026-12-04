## Validation 2026-12-03, B-002: the first click on several Run buttons showed nothing.
## eventReactive(..., ignoreInit = TRUE) discards its first evaluation; when nothing reads
## the result before the click, that first evaluation IS the click. observeEvent(<that
## eventReactive>(), ignoreInit = TRUE) also dropped the first result, so it was never
## published to other modules. Each test below clicks exactly once, with no priming click.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "02_Overview", "mod_overview.R"))
source_from_app_root(file.path("R", "transcriptomics", "10_Diagnostic_Model", "mod_diagnostic.R"))
source_from_app_root(file.path("R", "transcriptomics", "12_Cross_Tissue_Validation", "mod_crosstissue.R"))

test_that("Overview: the first QC click computes the result and publishes it to other modules", {
  fm <- fx_expr_meta(n_genes = 200, n_samples = 20, seed = 50)
  dataset <- shiny::reactiveValues(expr = fm$expr, meta = fm$meta, source = "test cohort",
                                   source_type = "uploaded", is_bundled_reference = FALSE, geo_ids = character(0))
  results <- shiny::reactiveValues()
  shiny::testServer(mod_overview_server, args = list(id = "ov", dataset = dataset, results = results), {
    session$setInputs(qc_source = "active", mad_k = 3)
    session$setInputs(run_qc_btn = 1)
    session$flushReact()
    ov <- shiny::isolate(results$overview)
    expect_false(is.null(ov))
    expect_equal(ov$n_samples, 20L)
  })
})

ct_fixture <- function() {
  set.seed(321)
  n_per_cell <- 4; n <- n_per_cell * 4
  genes <- paste0("G", 1:120); samples <- paste0("VS", 1:n)
  counts <- matrix(rpois(120 * n, lambda = 200), 120, n, dimnames = list(genes, samples))
  meta_df <- data.frame(sample = samples, sex = rep(c("F", "M"), each = n_per_cell * 2),
                        group = rep(rep(c("HC", "RA"), each = n_per_cell), 2),
                        tissue = "Synovial tissue", stringsAsFactors = FALSE)
  expr_path <- tempfile(fileext = ".csv"); meta_path <- tempfile(fileext = ".csv")
  write.csv(data.frame(gene = genes, counts, check.names = FALSE), expr_path, row.names = FALSE)
  write.csv(meta_df, meta_path, row.names = FALSE)

  set.seed(11)
  tr_samples <- paste0("BS", 1:20)
  tr <- shiny::reactiveValues(
    expr = matrix(rnorm(120 * 20, 8, 1.5), 120, 20, dimnames = list(genes, tr_samples)),
    meta = data.frame(sample = tr_samples, group = rep(c("HC", "RA"), length.out = 20),
                      sex = rep(c("F", "M"), length.out = 20), tissue = "Whole Blood", stringsAsFactors = FALSE),
    source = "test blood training cohort", source_type = "uploaded", is_bundled_reference = FALSE, geo_ids = character(0))
  list(dataset = tr, expr_path = expr_path, meta_path = meta_path, panel = paste(genes[1:5], collapse = "\n"))
}

test_that("Cross-Tissue: nothing runs before a click, and the first click gives a result", {
  fx <- ct_fixture()
  results <- shiny::reactiveValues()
  shiny::testServer(mod_crosstissue_server, args = list(id = "ct", dataset = fx$dataset, results = results), {
    session$setInputs(val_source = "upload")
    session$setInputs(val_expr_file = fx_mkfile(fx$expr_path))
    session$setInputs(val_meta_file = fx_mkfile(fx$meta_path))
    session$setInputs(val_map_id = "sample", val_map_sex = "sex", val_map_group = "group")
    session$setInputs(val_ref_group = "HC", val_comp_group = "RA")
    session$setInputs(panel_source = "own", gene_list = fx$panel)

    ## Counters start at 0: reading the result before any click must not start a run.
    before <- tryCatch(ct_result_pooled(), error = function(e) e)
    expect_s3_class(before, "shiny.silent.error")
    expect_null(shiny::isolate(results$crosstissue$pooled))

    session$setInputs(run_pooled_btn_disc = 1)
    r <- tryCatch(ct_result_pooled(), error = function(e) e)
    expect_false(inherits(r, "error"))
    expect_true(all(c("lr", "enet", "rf", "svm", "discovery") %in% names(r)))
  })
})
