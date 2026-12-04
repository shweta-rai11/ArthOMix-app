## Validation 2026-12-03, B-016: Cell-Type "Compare Methods" ran EpiDISH up to three times
## over the whole cohort inside the Shiny process (the site went down for ~9 minutes), and a
## failed comparison left the panel at "Not run yet" with no reason shown.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "04_Cell_Type_Deconvolution", "mod_methyl_celltype.R"))

simulated_blood <- function(n_samples = 8, seed = 4) {
  data(centDHSbloodDMC.m, package = "EpiDISH", envir = environment())
  ref <- centDHSbloodDMC.m
  set.seed(seed)
  w <- matrix(stats::rgamma(n_samples * ncol(ref), 2), n_samples, ncol(ref))
  w <- w / rowSums(w)
  beta <- ref %*% t(w) + matrix(stats::rnorm(nrow(ref) * n_samples, 0, 0.01), nrow(ref))
  beta <- pmin(pmax(beta, 0.001), 0.999)
  colnames(beta) <- paste0("S", seq_len(n_samples))
  ## Extra CpGs that are not in the reference: they must not be shipped to the worker.
  extra <- matrix(stats::runif(500 * n_samples), 500, n_samples,
                  dimnames = list(paste0("cgX", 1:500), colnames(beta)))
  list(beta = rbind(beta, extra), ref = ref)
}

test_that("compare args keep only the reference CpGs", {
  skip_if_not_installed("EpiDISH")
  d <- simulated_blood()
  a <- methyl_ct_compare_args(d$beta, d$ref, methods = c("CP", "RPC"), maxit = 50)
  expect_equal(nrow(a$beta_mat), nrow(d$ref))
  expect_false(any(grepl("^cgX", rownames(a$beta_mat))))
  expect_identical(a$maxit, 50)
})

test_that("the background worker gives the same comparison as running it inline", {
  skip_if_not_installed("EpiDISH")
  skip_if_not_installed("callr")
  d <- simulated_blood()
  args <- methyl_ct_compare_args(d$beta, d$ref, methods = c("CP", "RPC"), maxit = 50,
                                 nu.v = c(0.25, 0.5, 0.75), constraint = "inequality")
  inline <- do.call(methyl_ct_compare_methods, args)
  bg <- callr::r(methyl_ct_compare_bg_worker,
                 args = list(args = args, run_fn = methyl_ct_run_epidish, compare_fn = methyl_ct_compare_methods))
  expect_true(inline$ok)
  expect_true(bg$ok)
  expect_equal(bg$fractions_by_method, inline$fractions_by_method)
})

test_that("a failed Compare Methods click shows its reason, not 'Not run yet'", {
  methyl_dataset <- shiny::reactiveValues()
  shiny::testServer(mod_methyl_celltype_server, args = list(id = "ct", dataset = methyl_dataset), {
    session$setInputs(ct_cmpmethods_pick = c("CP", "RPC"))
    session$setInputs(ct_run_cmpmethods_btn = 1)
    err <- tryCatch(cmpm_result(), error = function(e) e)
    expect_s3_class(err, "validation")
    expect_match(conditionMessage(err), "Run Cell-Type Deconvolution first")
    expect_true(cmpm_has_run())
    expect_false(grepl("Not run yet", fx_html_text(output$ct_cmpmethods_result_gate)))
  })
})
