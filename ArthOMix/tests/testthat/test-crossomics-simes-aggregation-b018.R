## Module 4 (Cross-omics) - B-018: gene-level methylation p-value by the
## Simes combination (valid under positive dependence between a gene's
## CpGs), n_cpg_sig, and the "at least one CpG significant" requirement.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))

b018_meth <- function(gene, p, dbeta, fdr = NA_real_) {
  n <- length(p)
  data.frame(gene = gene, cpg = paste0("cg", seq_len(n)), dbeta = dbeta, pvalue = p, fdr = fdr,
             chr = "chr1", pos = seq_len(n), region = "Promoter", region_fine = "TSS200", region_raw = "TSS200",
             island_context = "Island", stringsAsFactors = FALSE)
}

test_that("cx_simes_p() matches the definition and hand-worked values", {
  expect_equal(cx_simes_p(rep(0.2, 6)), 0.2)
  expect_equal(cx_simes_p(0.037), 0.037)
  ## p = 0.001, 0.5, 0.6, 0.7, 0.8 (n = 5): min(0.001*5/1, 0.5*5/2, 0.6*5/3, 0.7*5/4, 0.8*5/5) = 0.005
  expect_equal(cx_simes_p(c(0.6, 0.001, 0.8, 0.5, 0.7)), 0.005)
  ## p = 0.01, 0.02, 0.03 (n = 3): min(0.03, 0.03, 0.03) = 0.03
  expect_equal(cx_simes_p(c(0.03, 0.01, 0.02)), 0.03)
  expect_equal(cx_simes_p(c(0.9, 0.95)), 0.95)
  expect_true(is.na(cx_simes_p(c(NA_real_, NA_real_))))
  expect_equal(cx_simes_p(c(0.04, NA)), 0.04)
})

test_that("six CpGs all p = 0.2 with the same sign: gene p >= 0.2 (Stouffer gave ~0.0017) and the gene is not significant", {
  meth <- b018_meth("G6", p = rep(0.2, 6), dbeta = rep(0.05, 6), fdr = rep(0.4, 6))
  for (method in c("mean", "median", "promoter_only")) {
    agg <- cx_aggregate_methylation(meth, method = method, meth_thresh = 0.02, meth_fdr_thresh = 0.05)
    expect_true(agg$ok, info = method)
    expect_gte(agg$df$pvalue, 0.2)
    expect_equal(agg$df$pvalue, 0.2, info = method)
    expect_equal(agg$df$dbeta, 0.05, info = method)
    expect_equal(agg$df$n_cpg_sig, 0L, info = method)
    joined <- data.frame(gene = "G6", log2fc = 2, expr_fdr = 0.001, dbeta = agg$df$dbeta, meth_fdr = agg$df$fdr, n_cpg_sig = agg$df$n_cpg_sig)
    cls <- cx_classify(joined, 1, 0.05, 0.02, 0.05)
    expect_false(cls$sig_methylation, info = method)
    expect_identical(as.character(cls$category), "Not significant")
  }
})

test_that("a single-CpG gene keeps exactly that CpG's p-value, and the gene direction is the sign of the aggregated dbeta", {
  meth <- rbind(b018_meth("ONE", p = 0.0123, dbeta = -0.2, fdr = 0.03),
                b018_meth("MIX", p = c(0.001, 0.5, 0.6, 0.7, 0.8), dbeta = c(-0.3, 0.01, 0.01, 0.01, 0.01), fdr = c(0.01, 0.9, 0.9, 0.9, 0.9)))
  meth$cpg <- paste0("cg", seq_len(nrow(meth)))
  agg <- cx_aggregate_methylation(meth, method = "mean", meth_thresh = 0.02, meth_fdr_thresh = 0.05)
  one <- agg$df[agg$df$gene == "ONE", ]; mix <- agg$df[agg$df$gene == "MIX", ]
  expect_equal(one$pvalue, 0.0123)
  expect_equal(one$n_cpg_sig, 1L)
  expect_equal(mix$pvalue, 0.005)                       # Simes by hand: 0.001 * 5 / 1
  expect_equal(mix$dbeta, mean(c(-0.3, 0.01, 0.01, 0.01, 0.01)))
  expect_lt(mix$dbeta, 0)
  expect_equal(mix$n_cpg_sig, 1L)
  expect_equal(agg$df$fdr, stats::p.adjust(agg$df$pvalue, method = "BH"))
  cls <- cx_classify(data.frame(gene = agg$df$gene, log2fc = 2, expr_fdr = 0.001, dbeta = agg$df$dbeta, meth_fdr = agg$df$fdr, n_cpg_sig = agg$df$n_cpg_sig),
                     1, 0.05, 0.02, 0.05)
  expect_identical(cls$methylation_direction[cls$gene == "MIX"], "Hypo")
})

test_that("n_cpg_sig >= 1 is required for a significantly methylated gene when per-CpG FDR exists; it is NA and not enforced when it does not", {
  joined <- data.frame(gene = c("A", "B", "C"), log2fc = 2, expr_fdr = 0.001, dbeta = 0.3, meth_fdr = 0.001,
                       n_cpg_sig = c(0L, 2L, NA), stringsAsFactors = FALSE)
  cls <- cx_classify(joined, 1, 0.05, 0.02, 0.05)
  expect_identical(cls$sig_methylation, c(FALSE, TRUE, TRUE))
  expect_identical(as.character(cls$category), c("Not significant", "Hyper + Up", "Hyper + Up"))
  ## Multi-Omics-style caller: no n_cpg_sig column at all -> unchanged behaviour
  cls2 <- cx_classify(joined[, setdiff(colnames(joined), "n_cpg_sig")], 1, 0.05, 0.02, 0.05)
  expect_identical(cls2$sig_methylation, c(TRUE, TRUE, TRUE))

  no_fdr <- b018_meth("NF", p = c(0.001, 0.002), dbeta = c(0.2, 0.3), fdr = NA_real_)
  agg <- cx_aggregate_methylation(no_fdr, method = "mean")
  expect_true(is.na(agg$df$n_cpg_sig))
})

test_that("cx_classify(meth_effect_col=) thresholds and signs on the named column and errors when it is absent", {
  joined <- data.frame(gene = "A", log2fc = 2, expr_fdr = 0.001, delta_M = -0.8, meth_fdr = 0.001)
  cls <- cx_classify(joined, 1, 0.05, 0.5, 0.05, meth_effect_col = "delta_M")
  expect_true(cls$sig_methylation)
  expect_identical(as.character(cls$category), "Hypo + Up")
  expect_false("dbeta" %in% colnames(cls))
  expect_error(cx_classify(joined, 1, 0.05, 0.5, 0.05), "dbeta")
  expect_identical(as.character(cx_classify_evidence(cls, meth_effect_col = "delta_M")), "Moderate candidate")
})

test_that("the aggregation labels and note describe the Simes p-value, and a pre-filtered DMP table raises a visible warning", {
  expect_true(grepl("Simes", CX_AGGREGATION_METHODS[["mean"]], fixed = TRUE))
  expect_true(grepl("Simes", CX_AGGREGATION_METHODS[["median"]], fixed = TRUE))
  full <- b018_meth("G", p = c(0.001, 0.4, 0.9), dbeta = c(0.2, 0.1, 0.1), fdr = c(0.003, 0.6, 0.9))
  agg <- cx_aggregate_methylation(full, method = "mean")
  expect_true(grepl("Simes", agg$note, fixed = TRUE))
  expect_false(grepl("Stouffer", agg$note, fixed = TRUE))
  expect_false(agg$prefiltered)
  expect_null(agg$warning)

  filtered <- b018_meth("G", p = c(0.001, 0.01, 0.04), dbeta = c(0.2, 0.1, 0.1), fdr = c(0.003, 0.02, 0.04))
  agg2 <- cx_aggregate_methylation(filtered, method = "mean")
  expect_true(agg2$prefiltered)
  expect_true(grepl("pre-filtered", agg2$warning, fixed = TRUE))
  expect_true(cx_pvalues_look_prefiltered(c(0.001, 0.49)))
  expect_false(cx_pvalues_look_prefiltered(c(0.001, 0.5)))
  expect_false(cx_pvalues_look_prefiltered(c(NA_real_, NA_real_)))

  expr <- data.frame(gene = "G", log2fc = 1, pvalue = 0.01, fdr = 0.02)
  v_bad <- cx_validate_dataset(expr, filtered)
  v_ok <- cx_validate_dataset(expr, full)
  labels <- function(v) vapply(v$methylomics, function(chk) chk$label, character(1))
  expect_true(any(grepl("pre-filtered", labels(v_bad), fixed = TRUE)))
  expect_false(all(vapply(v_bad$methylomics, function(chk) isTRUE(chk$ok), logical(1))))
  expect_false(any(grepl("pre-filtered", labels(v_ok), fixed = TRUE)))

  prov <- cx_build_provenance(list(agg_method = "mean", meth_prefiltered = TRUE))
  expect_true(any(grepl("Simes", prov, fixed = TRUE)))
  expect_true(any(grepl("pre-filtered", prov, fixed = TRUE)))
})
