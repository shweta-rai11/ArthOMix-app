## Module 2 (Methylomics) - B-009: BMIQ output with missing values is a failed
## sample, a failed sample fails the run (no mixed normalised/raw matrix), a
## rise in missing values is refused for every method, and a worse KS distance
## is never reported as a pass.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "annotation.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "normalization.R"))

bmiq_fixture <- function(n_samples = 4, seed = 31) {
  set.seed(seed)
  probe_ids <- paste0("cg", sprintf("%08d", 1:40))
  anno <- data.frame(Type = rep(c("I", "II"), each = 20), row.names = probe_ids, stringsAsFactors = FALSE)
  mat <- matrix(stats::runif(40 * n_samples, 0.05, 0.95), 40, n_samples,
                dimnames = list(probe_ids, paste0("S", seq_len(n_samples))))
  list(mat = mat, anno_result = list(ok = TRUE, anno = anno))
}

test_that("methyl_norm_bmiq() returns ok = FALSE when BMIQ gives missing values for one sample", {
  testthat::skip_if_not_installed("wateRmelon")
  fx <- bmiq_fixture()
  call_i <- 0
  testthat::local_mocked_bindings(
    BMIQ = function(beta.v, design.v, ...) {
      call_i <<- call_i + 1
      nb <- beta.v
      if (call_i == 2) nb[design.v == 2] <- NA_real_
      list(nbeta = nb)
    },
    .package = "wateRmelon"
  )
  out <- methyl_norm_bmiq(fx$mat, fx$anno_result)
  expect_false(isTRUE(out$ok))
  expect_null(out$beta)
  expect_true(grepl("BMIQ failed for 1 of 4 sample", out$reason))
  expect_true(grepl("S2", out$reason, fixed = TRUE))
  expect_equal(out$failed_samples, "S2")
})

test_that("methyl_norm_bmiq() still returns ok = TRUE when every sample normalises cleanly, and treats a thrown error as a failure", {
  testthat::skip_if_not_installed("wateRmelon")
  fx <- bmiq_fixture()
  testthat::local_mocked_bindings(BMIQ = function(beta.v, design.v, ...) list(nbeta = beta.v), .package = "wateRmelon")
  ok <- methyl_norm_bmiq(fx$mat, fx$anno_result)
  expect_true(ok$ok)
  expect_equal(dim(ok$beta), dim(fx$mat))
  expect_false(anyNA(ok$beta))

  testthat::local_mocked_bindings(BMIQ = function(beta.v, design.v, ...) stop("EM did not converge"), .package = "wateRmelon")
  bad <- methyl_norm_bmiq(fx$mat, fx$anno_result)
  expect_false(isTRUE(bad$ok))
  expect_true(grepl("BMIQ failed for 4 of 4 sample", bad$reason))
})

test_that("a missing value already present in the input does not by itself mark a BMIQ sample as failed", {
  testthat::skip_if_not_installed("wateRmelon")
  fx <- bmiq_fixture()
  fx$mat[3, 1] <- NA_real_
  testthat::local_mocked_bindings(BMIQ = function(beta.v, design.v, ...) list(nbeta = beta.v), .package = "wateRmelon")
  out <- methyl_norm_bmiq(fx$mat, fx$anno_result)
  expect_true(out$ok)
})

test_that("methyl_norm_missing_guard() refuses a result whose missing fraction rose by more than 0.001", {
  before <- matrix(stats::runif(4000), 1000, 4)
  after_ok <- before; after_ok[1, 1] <- NA_real_
  expect_true(methyl_norm_missing_guard(before, after_ok)$ok)
  after_bad <- before; after_bad[, 1] <- NA_real_
  g <- methyl_norm_missing_guard(before, after_bad)
  expect_false(g$ok)
  expect_true(grepl("missing", g$reason))
  expect_true(grepl("25", g$reason))
})

test_that("methyl_norm_interpretation() is not 'pass' when the KS distance got worse, and says which metric worsened", {
  v <- list(ks_before = 0.20, ks_after = 0.35, mean_cor_before = 0.90, mean_cor_after = 0.95,
            missing_before = 0, missing_after = 0, signal_check = NULL)
  out <- methyl_norm_interpretation(v)
  expect_false(identical(out$status, "pass"))
  expect_equal(out$status, "warning")
  expect_true(grepl("Type I/II", out$text))
  expect_true(grepl("KS", out$text))
  expect_false(grepl("completed successfully", out$text))

  v_good <- list(ks_before = 0.35, ks_after = 0.20, mean_cor_before = 0.90, mean_cor_after = 0.95,
                 missing_before = 0, missing_after = 0, signal_check = NULL)
  expect_equal(methyl_norm_interpretation(v_good)$status, "pass")

  v_cor <- list(ks_before = 0.35, ks_after = 0.20, mean_cor_before = 0.95, mean_cor_after = 0.80,
                missing_before = 0, missing_after = 0, signal_check = NULL)
  out_cor <- methyl_norm_interpretation(v_cor)
  expect_equal(out_cor$status, "warning")
  expect_true(grepl("correlation", out_cor$text))
})
