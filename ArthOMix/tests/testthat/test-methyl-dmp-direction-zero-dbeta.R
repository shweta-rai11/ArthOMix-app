## Module 2 (Methylomics) - B-010: a delta-beta of exactly 0 is neither
## hyper- nor hypomethylated, in the summary counts and in the direction label.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "methylomics", "05_Differential_Methylation_Position", "mod_methyl_dmp.R"))

test_that("methyl_count_hyper_hypo() does not count dbeta = 0 as hyper or hypo, even at a 0 effect threshold", {
  dbeta <- c(-0.1, 0, 0.1)
  fdr <- c(0.01, 0.01, 0.01)
  out <- methyl_count_hyper_hypo(dbeta, fdr, fdr_max = 0.05, effect_min = 0)
  expect_equal(out$n_hyper, 1L)
  expect_equal(out$n_hypo, 1L)
  expect_equal(out$n_sig, 3L)

  out2 <- methyl_count_hyper_hypo(dbeta, fdr, fdr_max = 0.05, effect_min = 0.05)
  expect_equal(c(out2$n_hyper, out2$n_hypo, out2$n_sig), c(1L, 1L, 2L))

  ## Non-significant and NA rows are never counted.
  out3 <- methyl_count_hyper_hypo(c(-0.1, 0, 0.1, 0.2), c(0.5, 0.01, NA, 0.01), fdr_max = 0.05, effect_min = 0)
  expect_equal(c(out3$n_hyper, out3$n_hypo), c(1L, 0L))
})

test_that("methyl_direction_label() labels exactly 0 as 'none' and keeps NA as NA", {
  expect_equal(methyl_direction_label(c(-0.1, 0, 0.1, NA)), c("hypo", "none", "hyper", NA_character_))
})

test_that("mod_methyl_dmp_filter() direction filters still exclude a 'none' row", {
  df <- data.frame(cpg = c("a", "b", "c"), fdr = 0.01, dbeta = c(-0.1, 0, 0.1), stringsAsFactors = FALSE)
  df$direction <- methyl_direction_label(df$dbeta)
  expect_equal(mod_methyl_dmp_filter(df, "fdr", "dbeta", 0.05, 0, "hyper")$cpg, "c")
  expect_equal(mod_methyl_dmp_filter(df, "fdr", "dbeta", 0.05, 0, "hypo")$cpg, "a")
  expect_equal(nrow(mod_methyl_dmp_filter(df, "fdr", "dbeta", 0.05, 0, NULL)), 3L)
})
