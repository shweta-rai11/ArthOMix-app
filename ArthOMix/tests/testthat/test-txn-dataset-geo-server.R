## Module 1 (Transcriptomics) - Dataset tab, "Fetch from NCBI GEO" path.
##
## mod_dataset.R's geo_fetch_result() calls GEOquery::getGEO(acc, GSEMatrix =

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))
source_from_app_root(file.path("R", "dataset_import_audit.R"))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "01_Data", "mod_dataset.R"))

geo_fixture_eset <- fx_geo_eset()

test_that("fetching a valid accession (mocked, single platform) populates the platform mapping UI with the right guessed columns", {
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = geo_fixture_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)

    em <- geo_expr_meta()
    expect_false(inherits(em, "error"))
    expect_equal(dim(em$expr), c(30L, 10L))

    expect_null(output$geo_platform_ui)

    html <- output$geo_column_mapping
    expect_equal(fx_selected_value(html, session$ns("geo_map_group")), "disease state:ch1")
    expect_equal(fx_selected_value(html, session$ns("geo_map_sex")), "Sex:ch1")
  })
})

test_that("loading a mocked GEO fetch activates the dataset with source_type = 'geo' and the fetched accession as geo_ids", {
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = geo_fixture_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "gse99999")
    session$setInputs(geo_fetch_btn = 1)
    session$setInputs(geo_map_group = "disease state:ch1", geo_map_sex = "Sex:ch1", geo_map_batch = "(none)",
                       geo_declared_data_type = "normalized")
    session$setInputs(geo_load_btn = 1)

    expect_equal(ncol(dataset$expr), 10L)
    expect_equal(dataset$source_type, "geo")
    expect_false(dataset$is_bundled_reference)
    expect_equal(dataset$geo_ids, "GSE99999")
    expect_true(grepl("^NCBI GEO: GSE99999", dataset$source))
    ## Parity with upload: the declared type actually reaches dataset$declared_data_type
    ## instead of being silently dropped (was hard-coded NA before this fix).
    expect_equal(dataset$declared_data_type, "normalized")
  })
})

test_that("declared_data_type on a GEO load reflects the current form selection, not a stale value from a previous dataset", {
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = geo_fixture_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues(declared_data_type = "raw")
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    session$setInputs(geo_map_group = "disease state:ch1", geo_map_sex = "Sex:ch1", geo_map_batch = "(none)",
                       geo_declared_data_type = "logtransformed")
    session$setInputs(geo_load_btn = 1)
    expect_equal(dataset$declared_data_type, "logtransformed")
  })
})

test_that("GEO fetch runs through the same expression-type validator as upload: count-like data declared 'normalized' is rejected", {
  counts_eset <- geo_fixture_eset
  set.seed(2)
  counts_mat <- matrix(sample(0:5000, nrow(counts_eset) * ncol(counts_eset), replace = TRUE),
                        nrow(counts_eset), ncol(counts_eset),
                        dimnames = dimnames(Biobase::exprs(counts_eset)))
  Biobase::exprs(counts_eset) <- counts_mat
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = counts_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    session$setInputs(geo_map_group = "disease state:ch1", geo_map_sex = "Sex:ch1", geo_map_batch = "(none)",
                       geo_declared_data_type = "normalized")
    session$setInputs(geo_load_btn = 1)

    expect_null(dataset$expr)
    expect_true(grepl("looks like raw, un-normalized sequencing counts", fx_html_text(output$load_message)))
  })
})

test_that("a multi-platform series (mocked) shows a platform picker, and switching platforms switches the parsed expr/meta", {
  eset_b <- geo_fixture_eset
  Biobase::exprs(eset_b) <- Biobase::exprs(eset_b) + 100
  Biobase::annotation(eset_b) <- "GPL_FIXTURE_B"
  testthat::local_mocked_bindings(
    getGEO = function(...) list(GPL_FIXTURE = geo_fixture_eset, GPL_FIXTURE_B = eset_b),
    .package = "GEOquery"
  )

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    expect_false(is.null(output$geo_platform_ui))

    session$setInputs(geo_platform_choice = "GPL_FIXTURE")
    em_a <- geo_expr_meta()
    session$setInputs(geo_platform_choice = "GPL_FIXTURE_B")
    em_b <- geo_expr_meta()
    expect_false(isTRUE(all.equal(as.numeric(em_a$expr[1, 1]), as.numeric(em_b$expr[1, 1]))))
  })
})

test_that("geo_fetch_status shows no error banner for a multi-platform series before a platform is picked", {
  eset_b <- geo_fixture_eset
  Biobase::annotation(eset_b) <- "GPL_FIXTURE_B"
  testthat::local_mocked_bindings(
    getGEO = function(...) list(GPL_FIXTURE = geo_fixture_eset, GPL_FIXTURE_B = eset_b),
    .package = "GEOquery"
  )

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    expect_false(is.null(output$geo_platform_ui))
    status_result <- tryCatch(output$geo_fetch_status, error = function(e) e)
    if (inherits(status_result, "error")) {
      expect_true(inherits(status_result, "shiny.silent.error"))
    } else {
      expect_false(grepl("triangle-exclamation|Could not fetch", fx_html_text(status_result)))
    }
  })
})

test_that("fewer than 4 overlapping samples between a (mocked) fetched GEO series and its own pData is rejected", {
  degenerate_eset <- geo_fixture_eset[, 1:3]
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = degenerate_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues(expr = "sentinel_expr")
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    session$setInputs(geo_map_group = "disease state:ch1", geo_map_sex = "(none)", geo_map_batch = "(none)")
    session$setInputs(geo_load_btn = 1)
    expect_identical(dataset$expr, "sentinel_expr")
    expect_true(grepl("Fewer than 4 sample IDs", fx_html_text(output$load_message)))
  })
})

test_that("an invalid GEO accession format is rejected before any network call is attempted", {
  called <- FALSE
  testthat::local_mocked_bindings(
    getGEO = function(...) { called <<- TRUE; stop("should not be called") },
    .package = "GEOquery"
  )
  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "not-a-real-accession")
    session$setInputs(geo_fetch_btn = 1)
    expect_true(grepl("Enter a valid GEO Series accession", fx_html_text(output$geo_fetch_status)))
  })
  expect_false(called)
})

test_that("a series with an empty expression matrix (RNA-seq raw-counts-only deposit) is rejected with a guiding error, not loaded as empty", {
  empty_eset <- geo_fixture_eset[0, ]
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = empty_eset), .package = "GEOquery")
  ## geo_fetch_supplementary_matrix() itself hits the real GEO network to look for a
  ## supplementary counts file - stub it so this test is about the empty-matrix branch, not
  ## whatever "GSE99999" (a real, unrelated accession) happens to publish today.
  real_supp <- geo_fetch_supplementary_matrix
  geo_fetch_supplementary_matrix <<- function(...) {
    simpleError("This GEO series has no expression matrix in its series matrix file, and no single combined supplementary counts file was found.")
  }
  on.exit(geo_fetch_supplementary_matrix <<- real_supp, add = TRUE)

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    expect_true(grepl("no expression matrix", fx_html_text(output$geo_fetch_status)))
  })
})

test_that("the import audit renders before Load, reporting samples/fields/group-breakdown from the fixture", {
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = geo_fixture_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE99999")
    session$setInputs(geo_fetch_btn = 1)
    ## geo_map_group/geo_map_sex are what geo_column_mapping's renderUI would have set as
    ## defaults (the fixture's guessed "disease state:ch1"/"Sex:ch1" columns); testServer
    ## doesn't run the client-side selectInput defaulting, so they're set explicitly here.
    session$setInputs(geo_map_group = "disease state:ch1", geo_map_sex = "Sex:ch1", geo_map_batch = "(none)")

    audit <- geo_import_audit()
    expect_equal(audit$status, "ready")
    expect_equal(audit$reasons, character(0))

    row_val <- function(label) Find(function(r) identical(r[1], label), audit$rows)[2]
    expect_equal(row_val("GEO accession"), "GSE99999")
    expect_equal(row_val("Organism"), "Not reported")
    expect_equal(row_val("Samples retrieved"), "10")
    expect_equal(row_val("Disease/group field detected"), "Yes")
    expect_equal(row_val("Sex field detected"), "Yes")
    expect_equal(row_val("Female"), "5")
    expect_equal(row_val("Male"), "5")
    expect_equal(row_val("Missing sex"), "0")
    expect_equal(row_val("Duplicates"), "Not detected")
    expect_equal(row_val("Analysis-ready"), "Yes")
    expect_equal(as.list(audit$group_counts), list(HC = 5L, RA = 5L))

    ## The card is actually wired to the UI output the "Load this dataset" button sits under.
    html <- fx_html_text(output$geo_import_audit_ui)
    expect_true(grepl("Import audit", html, fixed = TRUE))
    expect_true(grepl("analysis-ready", html, ignore.case = TRUE))
  })
})

test_that("the import audit reports a blocking warning when fewer than 4 samples match", {
  small_eset <- fx_geo_eset(n_samples = 2)
  testthat::local_mocked_bindings(getGEO = function(...) list(GPL_FIXTURE = small_eset), .package = "GEOquery")

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE88888")
    session$setInputs(geo_fetch_btn = 1)
    session$setInputs(geo_map_group = "disease state:ch1", geo_map_sex = "Sex:ch1", geo_map_batch = "(none)")

    audit <- geo_import_audit()
    expect_equal(audit$status, "blocked")
    row_val <- function(label) Find(function(r) identical(r[1], label), audit$rows)[2]
    expect_equal(row_val("Analysis-ready"), "Warning")
    expect_true(any(grepl("Fewer than 4 sample IDs match", audit$reasons)))
  })
})

test_that("live: fetching a real, small, stable GEO series succeeds end to end", {
  skip_if_not(
    identical(Sys.getenv("ARTHOMIX_RUN_LIVE_GEO_TESTS"), "1"),
    "Set ARTHOMIX_RUN_LIVE_GEO_TESTS=1 to run this network-dependent test."
  )
  skip_if_offline <- function() {
    ok <- tryCatch({
      con <- url("https://ftp.ncbi.nlm.nih.gov", open = "rb")
      close(con)
      TRUE
    }, error = function(e) FALSE)
    if (!ok) skip("No network access to NCBI right now.")
  }
  skip_if_offline()

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(geo_accession = "GSE15573")
    session$setInputs(geo_fetch_btn = 1)
    em <- geo_expr_meta()
    expect_false(inherits(em, "error"))
    expect_gt(nrow(em$expr), 0)
    expect_gt(ncol(em$expr), 0)
  })
})
