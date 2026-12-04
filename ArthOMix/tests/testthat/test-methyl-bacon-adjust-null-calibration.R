## Module 2 (Methylomics) - B-015: bacon must receive z-scores (not moderated
## t-statistics) and is only used when the cohort is large enough and bacon
## itself estimates inflation > 1. Null-calibration checks for
## methyl_bacon_adjust() and the surrogate-variable cap in mod_methyl_sva_fit().

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "methylomics", "05_Differential_Methylation_Position", "mod_methyl_dmp.R"))

testthat::skip_if_not_installed("bacon")

test_that("methyl_bacon_adjust() returns the limma p-values unchanged for a 24-sample cohort (20 null seeds)", {
  for (seed in 1:20) {
    set.seed(seed)
    t <- stats::rt(20000, 20)
    p_limma <- 2 * stats::pt(-abs(t), df = 20)
    out <- methyl_bacon_adjust(t, df = 20, p_limma = p_limma, n_samples = 24)
    expect_false(out$used_bacon)
    expect_identical(out$p, p_limma)
    expect_true(is.character(out$reason) && nzchar(out$reason))
  }
})

test_that("methyl_bacon_adjust() on null statistics from a 100-sample cohort gives a median of 0 BH < 0.05 hits (10 seeds)", {
  hits <- vapply(1:10, function(seed) {
    set.seed(seed)
    t <- stats::rt(20000, 98)
    p_limma <- 2 * stats::pt(-abs(t), df = 98)
    out <- methyl_bacon_adjust(t, df = 98, p_limma = p_limma, n_samples = 100)
    expect_equal(length(out$p), length(t))
    expect_true(all(out$p >= 0 & out$p <= 1))
    expect_true(is.finite(out$inflation))
    sum(stats::p.adjust(out$p, method = "BH") < 0.05)
  }, numeric(1))
  expect_equal(stats::median(hits), 0)
})

test_that("treating heavy-tailed t-statistics as z-scores is what the helper avoids (20-df t converted with limma::zscoreT)", {
  naive <- vapply(1:10, function(seed) {
    set.seed(100 + seed); t <- stats::rt(20000, 20)
    sum(stats::p.adjust(2 * stats::pnorm(-abs(t)), method = "BH") < 0.05)   # the old behaviour: t used as z
  }, numeric(1))
  fixed <- vapply(1:10, function(seed) {
    set.seed(100 + seed); t <- stats::rt(20000, 20)
    ## Force the bacon branch to be eligible (n_samples large) while the statistics still have 20 df.
    out <- methyl_bacon_adjust(t, df = 20, p_limma = 2 * stats::pt(-abs(t), df = 20), n_samples = 100)
    ## The inflation estimate is made on z-scores, so it stays close to 1 (a raw 20-df t gives ~1.05+).
    expect_lt(abs(out$inflation - 1), 0.05)
    sum(stats::p.adjust(out$p, method = "BH") < 0.05)
  }, numeric(1))
  expect_gte(sum(naive > 0), 8)          # the old approach gives false discoveries in almost every null run
  expect_equal(stats::median(fixed), 0)  # the corrected one does not
  expect_lte(sum(fixed > 0), 2)
})

test_that("methyl_bacon_adjust() uses the bacon p-values when the cohort is large and inflation is above 1", {
  set.seed(5)
  t <- stats::rt(20000, 98) * 1.3
  p_limma <- 2 * stats::pt(-abs(t), df = 98)
  out <- methyl_bacon_adjust(t, df = 98, p_limma = p_limma, n_samples = 100)
  expect_true(out$used_bacon)
  expect_gt(out$inflation, 1.1)
  expect_false(identical(out$p, p_limma))
  ## Correcting for inflation makes the p-values larger on average.
  expect_gt(stats::median(out$p), stats::median(p_limma))
  expect_equal(sum(stats::p.adjust(out$p, method = "BH") < 0.05), 0)
})

test_that("methyl_bacon_adjust() falls back to limma p-values with a reason when bacon cannot run", {
  t <- c(1.2, -0.4, NA_real_)
  p_limma <- c(0.25, 0.7, NA_real_)
  out <- methyl_bacon_adjust(t, df = 30, p_limma = p_limma, n_samples = 100)
  expect_false(out$used_bacon)
  expect_identical(out$p, p_limma)
  expect_true(nzchar(out$reason))
})

test_that("mod_methyl_sva_fit() caps surrogate variables at floor((n - ncol(mod1)) / 10) and records the cap", {
  testthat::skip_if_not_installed("sva")
  set.seed(7)
  n <- 24
  grp <- factor(rep(c("HC", "RA"), each = 12), levels = c("HC", "RA"))
  m <- matrix(rnorm(600 * n), 600, n)
  ## Four independent hidden factors, each on its own probe block, so the uncapped estimate exceeds the cap of 2.
  for (k in 1:4) {
    f <- rnorm(n)
    rows <- ((k - 1) * 100 + 1):(k * 100)
    m[rows, ] <- m[rows, ] + outer(rnorm(100, 0, 3), f)
  }
  out <- mod_methyl_sva_fit(m, grp, cov_df = NULL, sv_topn = 600)
  expect_equal(out$n_sv_cap, 2L)
  expect_lte(out$n_sv, 2L)
  expect_equal(ncol(out$design), 2 + out$n_sv)
  expect_equal(qr(out$design)$rank, ncol(out$design))
  expect_true(is.logical(out$sv_capped))
  if (isTRUE(out$sv_capped)) {
    expect_gt(out$n_sv_estimated, out$n_sv_cap)
    expect_true(grepl("capped", out$sv_note))
  }

  ## Fewer than 12 samples with a 2-column model: the cap is 0, so no surrogate variable enters the design.
  n2 <- 10
  grp2 <- factor(rep(c("HC", "RA"), each = 5), levels = c("HC", "RA"))
  out2 <- mod_methyl_sva_fit(matrix(rnorm(300 * n2), 300, n2), grp2, cov_df = NULL, sv_topn = 300)
  expect_equal(out2$n_sv_cap, 0L)
  expect_equal(out2$n_sv, 0L)
  expect_equal(ncol(out2$design), 2L)
})
