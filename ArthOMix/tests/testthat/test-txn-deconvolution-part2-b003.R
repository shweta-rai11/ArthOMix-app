## Validation 2026-12-03, B-003: Immune Deconvolution could not run on the live server.
## IOBR's CIBERSORT quantile-normalises array data with preprocessCore's threaded C code,
## which fails inside containers, and a CIBERSORT error also stopped MCP-counter.
## Also covers B-002 for this module: the first click on "Estimate cell composition"
## must give a result (no priming click).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "15_Immune_Deconvolution", "mod_deconvolution.R"))

deconv_test_dataset <- function(n_samples = 12) {
  d0 <- load_default_dataset()
  samples <- head(colnames(d0$expr), n_samples)
  meta <- d0$meta[match(samples, d0$meta$sample), , drop = FALSE]
  meta$group <- rep(c("HC", "RA"), length.out = n_samples)
  shiny::reactiveValues(
    expr = d0$expr[, samples, drop = FALSE], meta = meta,
    source = "test", declared_data_type = "logtransformed"
  )
}

test_that("CIBERSORT with R-side quantile normalisation gives the same fractions as IOBR's own (arrays = TRUE)", {
  skip_if_not_installed("IOBR")
  skip_if_not_installed("preprocessCore")
  d0 <- load_default_dataset()
  lin <- 2^as.matrix(d0$expr[, 1:6])

  new <- deconv_run_cibersort(lin, quantile_normalise = TRUE, perm = 0)
  expect_equal(new$sample, colnames(lin))

  ## The reference is IOBR's own threaded quantile normalisation: the code path the app avoids
  ## because it fails on Linux containers. Where it fails (GitHub Actions, the Space image), the
  ## app's path above still ran; only the comparison is skipped.
  set.seed(ARTHOMIX_TX_ML_SEED)
  ref <- tryCatch(suppressMessages(arthomix_quiet(IOBR::deconvo_tme(eset = lin, method = "cibersort", arrays = TRUE, perm = 0))),
                  error = function(e) e)
  if (inherits(ref, "error") && grepl("pthread_create", conditionMessage(ref)))
    skip("IOBR's threaded quantile normalisation cannot run on this machine (the failure the app avoids)")
  if (inherits(ref, "error")) stop(ref)
  ref <- as.data.frame(ref)

  frac_cols <- grep("_CIBERSORT$", colnames(ref), value = TRUE)
  frac_cols <- setdiff(frac_cols, c("P-value_CIBERSORT", "Correlation_CIBERSORT", "RMSE_CIBERSORT"))
  expect_gt(length(frac_cols), 10)
  expect_equal(new$sample, ref$ID)
  expect_equal(as.matrix(new[, frac_cols]), as.matrix(ref[, frac_cols]), tolerance = 1e-8)
})

test_that("deconv_run_cibersort never asks IOBR to quantile-normalise (the threaded path)", {
  seen_arrays <- NULL
  testthat::local_mocked_bindings(
    deconvo_tme = function(eset, method, arrays, perm) { seen_arrays <<- arrays; data.frame(ID = colnames(eset)) },
    .package = "IOBR"
  )
  m <- matrix(2^rnorm(40, 6), 10, 4, dimnames = list(paste0("G", 1:10), paste0("S", 1:4)))
  deconv_run_cibersort(m, quantile_normalise = TRUE, perm = 0)
  expect_false(seen_arrays)
})

test_that("a CIBERSORT failure leaves MCP-counter results available, and the first click runs", {
  testthat::local_mocked_bindings(
    deconvo_tme = function(...) stop("ERROR; return code from pthread_create() is 22"),
    .package = "IOBR"
  )
  shiny::testServer(mod_deconvolution_server,
                    args = list(id = "dc", dataset = deconv_test_dataset(), results = shiny::reactiveValues()), {
    session$setInputs(group_col = "group", cib_perm = 0, test_method = "auto")
    session$setInputs(run_btn = 1)   # first and only click
    res <- result()
    expect_null(res$cib)
    expect_match(res$cib_error, "pthread_create")
    expect_false(is.null(res$mcp))
    expect_gt(length(res$mcp$cell_cols), 5)
    expect_error(cib_result(), "CIBERSORT could not run", class = "validation")
    expect_s3_class(mcp_stats()$table, "data.frame")
    session$flushReact()
    expect_true(is.na(results$deconvolution$cibersort_n_significant))
    expect_true(is.numeric(results$deconvolution$mcpcounter_n_significant))
  })
})

test_that("when both methods fail the user sees both reasons", {
  testthat::local_mocked_bindings(
    deconvo_tme = function(...) stop("cibersort broke"),
    .package = "IOBR"
  )
  testthat::local_mocked_bindings(
    MCPcounter.estimate = function(...) stop("mcp broke"),
    .package = "MCPcounter"
  )
  shiny::testServer(mod_deconvolution_server,
                    args = list(id = "dc", dataset = deconv_test_dataset(), results = shiny::reactiveValues()), {
    session$setInputs(group_col = "group", cib_perm = 0)
    session$setInputs(run_btn = 1)
    err <- tryCatch(result(), error = function(e) e)
    expect_s3_class(err, "validation")
    expect_match(conditionMessage(err), "cibersort broke")
    expect_match(conditionMessage(err), "mcp broke")
  })
})
