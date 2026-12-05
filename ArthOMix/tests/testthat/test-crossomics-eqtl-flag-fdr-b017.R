## Module 4 (Cross-omics) - B-017: eQTL_MR_significant must follow the
## displayed FDR (FDR < threshold) wherever an FDR exists; the stored flag is
## only a fallback for rows without an FDR. Plus a data test on the bundled
## eQTL/mQTL tables.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "functions", "biomarker_convergence", "crossomics_biomarkerconv_helpers.R"))
source_from_app_root(file.path("R", "crossomics", "04_Cross_Omics_MR", "crossomics_mrstage_helpers.R"))

b017_row <- function(gene, fdr, flag, in_panel = TRUE) {
  data.frame(gene = gene, in_eQTL_MR_panel = in_panel, in_mQTL_MR_panel = FALSE,
             eQTL_MR_FDR = fdr, eQTL_MR_significant = flag,
             DEG_adjP = 0.001, DMP_fdr_bacon = NA_real_, DMR_fdr = NA_real_, mQTL_MR_pval = NA_real_,
             stringsAsFactors = FALSE)
}

test_that("a row with FDR 0.0528 and a stored TRUE flag is NOT eQTL-MR significant", {
  df <- rbind(b017_row("FCGR2B", 0.0528075407871727, TRUE), b017_row("LAX1", 0.0499253650087988, TRUE),
              b017_row("STALE", 0.001, FALSE), b017_row("NOFDR_T", NA_real_, TRUE), b017_row("NOFDR_F", NA_real_, FALSE),
              b017_row("OUT", 0.001, TRUE, in_panel = FALSE))
  out <- cx_bc_relabel(df)
  sig <- stats::setNames(out$eQTL_MR_significant, out$gene)
  expect_identical(unname(sig["FCGR2B"]), FALSE)
  expect_identical(unname(sig["LAX1"]), TRUE)
  expect_identical(unname(sig["STALE"]), TRUE)      # FDR wins over a stale FALSE flag too
  expect_identical(unname(sig["NOFDR_T"]), TRUE)    # stored flag only where FDR is NA
  expect_identical(unname(sig["NOFDR_F"]), FALSE)
  expect_identical(unname(sig["OUT"]), FALSE)       # not in the eQTL-MR panel
  expect_equal(out$n_evidence_layers[out$gene == "FCGR2B"], 1)   # DEG only
  expect_equal(out$n_evidence_layers[out$gene == "LAX1"], 2)
})

test_that("without a stored flag the FDR decides; with neither flag nor any FDR, panel membership decides (unchanged)", {
  df <- rbind(b017_row("A", 0.0528, TRUE), b017_row("B", 0.01, TRUE), b017_row("C", NA_real_, TRUE))
  df$eQTL_MR_significant <- NULL
  out <- cx_bc_relabel(df)
  expect_identical(out$eQTL_MR_significant, c(FALSE, TRUE, FALSE))
  df$eQTL_MR_FDR <- NULL
  expect_identical(cx_bc_relabel(df)$eQTL_MR_significant, c(TRUE, TRUE, TRUE))
})

test_that("the MR-stage category tables no longer list a gene whose eQTL-MR FDR is 0.0528", {
  df <- rbind(b017_row("FCGR2B", 0.0528075407871727, TRUE), b017_row("LAX1", 0.0499253650087988, TRUE))
  cats <- cx_mr_classify_categories(cx_bc_relabel(df))
  expect_true("LAX1" %in% cats$deg_eqtl$gene)
  expect_false("FCGR2B" %in% cats$deg_eqtl$gene)
})

test_that("every bundled cross_omics eQTL/mQTL table: stored eQTL flag == (FDR < 0.05) wherever FDR is non-NA", {
  files <- vapply(c("female", "male", "combined"), cx_bc_precomputed_file, character(1))
  files <- files[file.exists(files)]
  skip_if(length(files) == 0, "bundled cross_omics eQTL/mQTL tables not available in this deployment")
  for (f in files) {
    df <- as.data.frame(data.table::fread(f, showProgress = FALSE))
    for (prefix in c("eQTL_MR", "mQTL_MR")) {
      flag_col <- paste0(prefix, "_significant"); fdr_col <- paste0(prefix, "_FDR")
      if (!all(c(flag_col, fdr_col) %in% colnames(df))) next
      ok <- !is.na(df[[fdr_col]])
      expect_identical(as.logical(df[[flag_col]])[ok], df[[fdr_col]][ok] < 0.05, info = paste(basename(f), prefix))
    }
    expect_true(all(c("eQTL_MR_significant", "eQTL_MR_FDR") %in% colnames(df)), info = basename(f))
  }
})

## The bundled tables carry the within-sex MR FDR the thesis counts (FDR_stratum: FCGR2B and RETSAT
## 0.0475, so 32 female MR genes as in Chapter 4); the earlier tables carried the pooled FDR (0.0528).
test_that("bundled tables through the app's own loader + relabel: flags follow FDR < 0.05; 32 female / 25 male MR genes", {
  skip_if(!isTRUE(CX_BC_DATA_AVAILABLE), "Biomarker Convergence source data not available in this deployment")
  for (sex in c("female", "male", "combined")) {
    res <- cx_bc_load_precomputed(sex)
    if (!isTRUE(res$ok)) next
    out <- cx_bc_relabel(res$df)
    ok <- !is.na(out$eQTL_MR_FDR)
    expect_false(any(out$eQTL_MR_significant[ok] & out$eQTL_MR_FDR[ok] >= 0.05), info = sex)
    if (sex == "female") {
      expect_equal(sum(out$eQTL_MR_significant), 32)
      expect_true(all(out$eQTL_MR_significant[out$gene %in% c("FCGR2B", "RETSAT")]))
    }
    if (sex == "male") expect_equal(sum(out$eQTL_MR_significant), 25)
  }
})
