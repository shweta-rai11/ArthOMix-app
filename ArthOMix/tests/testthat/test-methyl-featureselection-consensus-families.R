## Module 2 (Methylomics) - Feature Selection "Consensus": methods that
## selected nothing do not count, tree-based importance and RFE (caret
## rfFuncs) count as one method family, and a set is only called a consensus
## when at least two independent families contribute.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "methylomics", "10_ML_Feature_Selection", "mod_methyl_featureselection.R"))

test_that("methyl_fs_method_family() maps TreeBased and RFE to the same family and leaves the others separate", {
  fam <- methyl_fs_method_family(c("Univariate", "Regularization", "TreeBased", "RFE", "Stability", "SomethingElse"))
  expect_equal(fam[["TreeBased"]], fam[["RFE"]])
  expect_equal(length(unique(fam)), 5L)
  expect_equal(fam[["SomethingElse"]], "SomethingElse")
})

test_that("methyl_fs_consensus_summary() ignores empty methods and counts TreeBased + RFE as one family", {
  s <- methyl_fs_consensus_summary(list(Univariate = character(0), Regularization = character(0),
                                         TreeBased = c("cg1", "cg2"), RFE = c("cg2", "cg3")))
  expect_setequal(s$contributing, c("TreeBased", "RFE"))
  expect_setequal(s$empty, c("Univariate", "Regularization"))
  expect_equal(s$n_families, 1L)
  expect_false(s$is_consensus)
  expect_false(grepl("^Consensus", s$label))
  expect_true(grepl("Overlap of TreeBased and RFE", s$label))
  expect_true(is.character(s$warning) && grepl("one independent method family", s$warning))

  s2 <- methyl_fs_consensus_summary(list(Univariate = c("cg1"), TreeBased = c("cg1", "cg2"), RFE = c("cg2")))
  expect_equal(s2$n_families, 2L)
  expect_true(s2$is_consensus)
  expect_equal(s2$label, "Consensus")
  expect_null(s2$warning)

  s3 <- methyl_fs_consensus_summary(list(Univariate = character(0), Regularization = c("cg9")))
  expect_equal(s3$contributing, "Regularization")
  expect_false(s3$is_consensus)
  expect_true(grepl("Regularization", s3$label))

  s0 <- methyl_fs_consensus_summary(list(Univariate = character(0)))
  expect_equal(s0$n_families, 0L)
  expect_false(s0$is_consensus)
})

test_that("methyl_fs_consensus_table() adds a family count and methyl_fs_consensus_select() counts families, not methods", {
  id_lists <- list(Univariate = c("cg1"), TreeBased = c("cg1", "cg2"), RFE = c("cg2", "cg3"))
  ct <- methyl_fs_consensus_table(id_lists)
  tbl <- ct$table
  expect_true(all(c("n_methods", "n_families", "weighted_score") %in% colnames(tbl)))
  expect_equal(tbl$n_methods[tbl$cpg == "cg2"], 2L)
  expect_equal(tbl$n_families[tbl$cpg == "cg2"], 1L)
  expect_equal(tbl$n_families[tbl$cpg == "cg1"], 2L)
  ## cg2 is picked by two methods of one family: that is not agreement between two independent methods.
  expect_equal(methyl_fs_consensus_select(tbl, min_methods = 2), "cg1")
  ## Weighted score is on families too: cg1 has 2 of 2 families, cg2 has 1 of 2.
  expect_equal(tbl$weighted_score[tbl$cpg == "cg1"], 1)
  expect_equal(tbl$weighted_score[tbl$cpg == "cg2"], 0.5)
})

test_that("a consensus table without a family column still selects on n_methods (backward compatible)", {
  tbl <- data.frame(cpg = c("a", "b"), n_methods = c(2L, 1L), weighted_score = c(1, 0.5), stringsAsFactors = FALSE)
  expect_equal(methyl_fs_consensus_select(tbl, min_methods = 2), "a")
})
