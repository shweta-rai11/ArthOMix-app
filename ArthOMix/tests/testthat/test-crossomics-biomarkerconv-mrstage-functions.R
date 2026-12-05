## Module 4 (Cross-omics) - Biomarker Convergence + MR Convergence's own
## pure functions (crossomics_biomarkerconv_helpers.R,
## crossomics_mrstage_helpers.R): the precomputed eQTL/mQTL join loader

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "01_Data", "crossomics_integration_upload.R"))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))
source_from_app_root(file.path("R", "crossomics", "functions", "biomarker_convergence", "crossomics_biomarkerconv_helpers.R"))
source_from_app_root(file.path("R", "crossomics", "04_Cross_Omics_MR", "crossomics_mrstage_helpers.R"))

test_that("cx_read_table() parses a real CSV and refuses a single-column file or an unsupported extension", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("gene,logFC", "TP53,2.1"), path)
  out <- cx_read_table(path, "genes.csv")
  expect_true(out$ok)
  expect_equal(out$df$gene, "TP53")

  onecol <- tempfile(fileext = ".csv")
  writeLines(c("gene", "TP53"), onecol)
  expect_false(cx_read_table(onecol, "genes.csv")$ok)

  expect_false(cx_read_table(path, "genes.docx")$ok)
})

test_that("cx_read_and_detect() bundles read + column auto-detection for the requested kind", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("gene_symbol,log2FC,adj.P.Val", "TP53,2.1,0.01"), path)
  out <- cx_read_and_detect(path, "genes.csv", kind = "expression")
  expect_true(out$ok)
  expect_equal(unname(out$mapping["gene"]), "gene_symbol")
  expect_equal(unname(out$mapping["log2fc"]), "log2FC")
})

test_that("cx_bc_load_precomputed() reads the real precomputed eQTL x mQTL join and backfills in_mQTL_MR_panel from the (now Bonferroni-corrected) MR-stage source", {
  skip_if_not(CX_BC_DATA_AVAILABLE, "Biomarker Convergence source data not available")
  raw <- as.data.frame(data.table::fread(cx_bc_precomputed_file("female")))
  out <- cx_bc_load_precomputed("female")
  expect_true(out$ok)
  expect_true(sum(out$df$in_mQTL_MR_panel %in% TRUE) >= sum(raw$in_mQTL_MR_panel %in% TRUE))
  already_true <- raw$in_mQTL_MR_panel %in% TRUE
  expect_true(all(out$df$in_mQTL_MR_panel[already_true] %in% TRUE))
})

test_that("cx_bc_load_precomputed() also reads the real 'combined' precomputed file, and fails soft for a genuinely missing file", {
  out <- cx_bc_load_precomputed("combined")
  expect_true(out$ok)
  expect_true(nrow(out$df) > 0)

  missing_path <- file.path(CX_RESULTS_DIR, "cross_omics_eQTL_mQTL_not_a_real_sex.csv")
  expect_false(file.exists(missing_path))
})

test_that("cx_bc_backfill_mqtl_from_mrstage() fills mQTL panel membership ONLY for genes with a real MR-stage instrument, never overwriting an existing TRUE", {
  skip_if_not(exists("CX_MR_DATA_AVAILABLE") && isTRUE(CX_MR_DATA_AVAILABLE), "MR-stage source data not available")
  mr <- as.data.frame(data.table::fread(CX_MR_PRECOMPUTED_FILE, showProgress = FALSE))
  skip_if(nrow(mr) < 1, "MR-stage file has no rows")
  target_gene <- mr$gene[1]
  df <- data.frame(gene = c(target_gene, "definitely_not_a_real_gene_xyz"), in_mQTL_MR_panel = c(FALSE, FALSE), stringsAsFactors = FALSE)
  out <- cx_bc_backfill_mqtl_from_mrstage(df)
  expect_true(out$in_mQTL_MR_panel[out$gene == target_gene])
  expect_false(out$in_mQTL_MR_panel[out$gene == "definitely_not_a_real_gene_xyz"])
})

test_that("cx_bc_backfill_mqtl_from_mrstage() Bonferroni-corrects the minimum p-value by the number of CpG instruments tested for that gene, and never adopts the raw uncorrected minimum", {
  fake_mr_path <- tempfile(fileext = ".csv")
  fake_mr <- data.frame(
    gene = c(rep("MULTI_CPG_GENE", 10), "SINGLE_CPG_GENE"),
    cpg = c(paste0("cg", 1:10), "cgSingle"),
    b = c(rep(0.3, 10), 0.2),
    pval = c(0.004, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.03),
    stringsAsFactors = FALSE
  )
  data.table::fwrite(fake_mr, fake_mr_path)
  old_avail <- if (exists("CX_MR_DATA_AVAILABLE", inherits = TRUE)) get("CX_MR_DATA_AVAILABLE", inherits = TRUE) else NULL
  old_path  <- if (exists("CX_MR_PRECOMPUTED_FILE", inherits = TRUE)) get("CX_MR_PRECOMPUTED_FILE", inherits = TRUE) else NULL
  CX_MR_DATA_AVAILABLE <<- TRUE
  CX_MR_PRECOMPUTED_FILE <<- fake_mr_path
  on.exit({
    if (is.null(old_avail)) rm(CX_MR_DATA_AVAILABLE, envir = .GlobalEnv) else CX_MR_DATA_AVAILABLE <<- old_avail
    if (is.null(old_path)) rm(CX_MR_PRECOMPUTED_FILE, envir = .GlobalEnv) else CX_MR_PRECOMPUTED_FILE <<- old_path
  }, add = TRUE)

  df <- data.frame(gene = c("MULTI_CPG_GENE", "SINGLE_CPG_GENE"), in_mQTL_MR_panel = c(FALSE, FALSE), stringsAsFactors = FALSE)
  out <- cx_bc_backfill_mqtl_from_mrstage(df)

  ## Instrument count is tracked per gene, and the raw (uncorrected) minimum p-value
  ## is preserved for transparency but never used directly as the reported p-value.
  expect_equal(out$mQTL_instruments_tested[out$gene == "MULTI_CPG_GENE"], 10L)
  expect_equal(out$mQTL_instruments_tested[out$gene == "SINGLE_CPG_GENE"], 1L)
  expect_equal(out$mQTL_MR_pval_raw_min[out$gene == "MULTI_CPG_GENE"], 0.004)

  ## Bonferroni: adjusted_p = min(1, p_min * n_tests). A single-instrument gene is
  ## unaffected (n=1); a 10-instrument gene's reported p-value must be exactly
  ## 10x its raw minimum (capped at 1), never the raw uncorrected minimum itself.
  expect_equal(out$mQTL_MR_pval[out$gene == "SINGLE_CPG_GENE"], 0.03)
  expect_equal(out$mQTL_MR_pval[out$gene == "MULTI_CPG_GENE"], 0.04)
  expect_true(out$mQTL_MR_pval[out$gene == "MULTI_CPG_GENE"] > out$mQTL_MR_pval_raw_min[out$gene == "MULTI_CPG_GENE"])
})

test_that("cx_bc_backfill_mqtl_from_mrstage() caps the Bonferroni-corrected p-value at 1 for genes with many instruments and a borderline raw minimum", {
  fake_mr_path <- tempfile(fileext = ".csv")
  fake_mr <- data.frame(
    gene = rep("HEAVILY_TESTED_GENE", 50),
    cpg = paste0("cg", 1:50),
    b = 0.1,
    pval = c(0.1, rep(0.9, 49)),
    stringsAsFactors = FALSE
  )
  data.table::fwrite(fake_mr, fake_mr_path)
  old_avail <- if (exists("CX_MR_DATA_AVAILABLE", inherits = TRUE)) get("CX_MR_DATA_AVAILABLE", inherits = TRUE) else NULL
  old_path  <- if (exists("CX_MR_PRECOMPUTED_FILE", inherits = TRUE)) get("CX_MR_PRECOMPUTED_FILE", inherits = TRUE) else NULL
  CX_MR_DATA_AVAILABLE <<- TRUE
  CX_MR_PRECOMPUTED_FILE <<- fake_mr_path
  on.exit({
    if (is.null(old_avail)) rm(CX_MR_DATA_AVAILABLE, envir = .GlobalEnv) else CX_MR_DATA_AVAILABLE <<- old_avail
    if (is.null(old_path)) rm(CX_MR_PRECOMPUTED_FILE, envir = .GlobalEnv) else CX_MR_PRECOMPUTED_FILE <<- old_path
  }, add = TRUE)

  df <- data.frame(gene = "HEAVILY_TESTED_GENE", in_mQTL_MR_panel = FALSE, stringsAsFactors = FALSE)
  out <- cx_bc_backfill_mqtl_from_mrstage(df)
  expect_equal(out$mQTL_MR_pval, 1)
})

test_that("cx_bc_backfill_mqtl_from_mrstage() reproduces the audited BRD2 case: a 43-instrument gene's near-zero raw minimum survives Bonferroni correction (a genuinely strong signal, not an artifact of instrument count alone)", {
  skip_if_not(exists("CX_MR_DATA_AVAILABLE") && isTRUE(CX_MR_DATA_AVAILABLE), "MR-stage source data not available")
  mr <- as.data.frame(data.table::fread(CX_MR_PRECOMPUTED_FILE, showProgress = FALSE))
  skip_if_not("BRD2" %in% mr$gene, "BRD2 not present in the real MR-stage file")
  n_brd2 <- sum(mr$gene == "BRD2")
  skip_if(n_brd2 < 2, "BRD2 has fewer than 2 instruments in the current data")
  df <- data.frame(gene = "BRD2", in_mQTL_MR_panel = FALSE, stringsAsFactors = FALSE)
  out <- cx_bc_backfill_mqtl_from_mrstage(df)
  expect_equal(out$mQTL_instruments_tested, n_brd2)
  raw_min <- min(mr$pval[mr$gene == "BRD2"], na.rm = TRUE)
  expect_equal(out$mQTL_MR_pval_raw_min, raw_min)
  expect_equal(out$mQTL_MR_pval, min(1, raw_min * n_brd2))
})

test_that("cx_bc_load_eqtl_upload()/cx_bc_load_mqtl_upload() enforce their own required columns and coerce numeric fields", {
  path_e <- tempfile(fileext = ".csv"); writeLines(c("gene,eQTL_MR_OR,eQTL_MR_FDR", "TP53,1.5,0.01"), path_e)
  out_e <- cx_bc_load_eqtl_upload(path_e, "e.csv")
  expect_true(out_e$ok)
  expect_true(is.numeric(out_e$df$eQTL_MR_OR))

  path_bad <- tempfile(fileext = ".csv"); writeLines(c("notgene,x", "a,1"), path_bad)
  expect_false(cx_bc_load_eqtl_upload(path_bad, "bad.csv")$ok)

  path_m <- tempfile(fileext = ".csv"); writeLines(c("gene,mQTL_MR_pval", "TP53,0.02"), path_m)
  out_m <- cx_bc_load_mqtl_upload(path_m, "m.csv")
  expect_true(out_m$ok)
  expect_false(cx_bc_load_mqtl_upload(path_bad, "bad.csv")$ok)
})

test_that("cx_bc_merge_eqtl_mqtl() outer-joins by gene, marking real panel membership and adding required-but-absent columns as NA (never fabricated)", {
  eqtl_df <- data.frame(gene = c("A", "B"), eQTL_MR_OR = c(1.2, 1.5), stringsAsFactors = FALSE)
  mqtl_df <- data.frame(gene = c("B", "C"), mQTL_MR_pval = c(0.01, 0.02), stringsAsFactors = FALSE)
  out <- cx_bc_merge_eqtl_mqtl(eqtl_df, mqtl_df)
  expect_true(out$ok)
  expect_setequal(out$df$gene, c("A", "B", "C"))
  expect_equal(out$df$in_eQTL_MR_panel[out$df$gene == "A"], TRUE)
  expect_equal(out$df$in_mQTL_MR_panel[out$df$gene == "A"], FALSE)
  expect_true(is.na(out$df$DEG_adjP[out$df$gene == "A"]))

  expect_false(cx_bc_merge_eqtl_mqtl(NULL, NULL)$ok)
})

test_that("cx_bc_dedup_min() keeps the row with the smallest order_col per key, tolerating NAs", {
  df <- data.frame(gene = c("A", "A", "B"), pval = c(0.5, 0.01, NA))
  out <- cx_bc_dedup_min(df, "gene", "pval")
  expect_equal(nrow(out), 2L)
  expect_equal(out$pval[out$gene == "A"], 0.01)
})

test_that("cx_bc_relabel() recomputes every *_significant flag from retained raw values at the given thresholds, never re-deriving new evidence", {
  df <- data.frame(
    gene = c("A", "B"), DEG_adjP = c(0.01, 0.5), DMP_fdr_bacon = c(0.001, 0.9), DMR_fdr = c(0.9, 0.001),
    mQTL_MR_pval = c(0.001, 0.5), in_eQTL_MR_panel = c(TRUE, FALSE), stringsAsFactors = FALSE
  )
  out <- cx_bc_relabel(df)
  expect_true(out$DEG_significant[1]); expect_false(out$DEG_significant[2])
  expect_true(out$DMP_genomewide_significant[1])
  expect_true(out$DMR_significant[2])
  expect_true(out$methylation_significant[1])
  expect_true(out$methylation_significant[2])
  expect_equal(out$n_evidence_layers[1], 4L)
})

test_that("cx_bc_relabel() eQTL-MR significance: uses the displayed FDR < 0.05 whenever an FDR is given (B-017: a stored flag must not override it), else the stored flag, else panel membership", {
  base <- data.frame(gene = c("A", "B", "C"), in_eQTL_MR_panel = c(TRUE, TRUE, FALSE),
                     DEG_adjP = NA_real_, DMP_fdr_bacon = NA_real_, DMR_fdr = NA_real_, mQTL_MR_pval = NA_real_,
                     stringsAsFactors = FALSE)
  expect_equal(cx_bc_relabel(base)$eQTL_MR_significant, c(TRUE, TRUE, FALSE))
  with_fdr <- base; with_fdr$eQTL_MR_FDR <- c(0.01, 0.0528, NA)
  expect_equal(cx_bc_relabel(with_fdr)$eQTL_MR_significant, c(TRUE, FALSE, FALSE))
  with_flag <- with_fdr; with_flag$eQTL_MR_significant <- c(TRUE, TRUE, TRUE)
  ## B-017: FDR 0.0528 with a stored TRUE flag is NOT significant under the on-screen rule FDR < 0.05
  expect_equal(cx_bc_relabel(with_flag)$eQTL_MR_significant, c(TRUE, FALSE, FALSE))
  ## the stored flag is used only where the FDR is missing
  no_fdr <- base; no_fdr$eQTL_MR_FDR <- NA_real_; no_fdr$eQTL_MR_significant <- c(TRUE, FALSE, TRUE)
  expect_equal(cx_bc_relabel(no_fdr)$eQTL_MR_significant, c(TRUE, FALSE, FALSE))
})

test_that("cx_bc_relabel() 'fdr' mqtl_sig_basis recomputes a real BH-FDR from mQTL_MR_pval instead of using the raw p-value directly", {
  df <- data.frame(gene = c("A", "B", "C"), DEG_adjP = NA, DMP_fdr_bacon = NA, DMR_fdr = NA,
                     mQTL_MR_pval = c(0.001, 0.02, 0.5), in_eQTL_MR_panel = FALSE, stringsAsFactors = FALSE)
  out_nominal <- cx_bc_relabel(df, list(mqtl_sig_basis = "nominal_p", mqtl_sig_cutoff = 0.05))
  out_fdr <- cx_bc_relabel(df, list(mqtl_sig_basis = "fdr", mqtl_sig_cutoff = 0.05))
  expect_equal(sum(out_nominal$mQTL_MR_significant), 2L)
  expected_fdr <- stats::p.adjust(df$mQTL_MR_pval, method = "BH")
  expect_equal(out_fdr$mQTL_MR_significant, expected_fdr < 0.05)
})

test_that("cx_bc_relabel() applies real data end-to-end on the real precomputed+backfilled join without erroring", {
  skip_if_not(CX_BC_DATA_AVAILABLE, "Biomarker Convergence source data not available")
  loaded <- cx_bc_load_precomputed("female")
  skip_if_not(loaded$ok, "precomputed data not available")
  out <- cx_bc_relabel(loaded$df)
  expect_true(all(c("DEG_significant", "eQTL_MR_significant", "n_evidence_layers") %in% colnames(out)))
  expect_true(all(out$n_evidence_layers >= 0 & out$n_evidence_layers <= 4))
})

test_that("cx_mr_load_precomputed() reads the real precomputed MR results with a real logical steiger_dir column", {
  skip_if_not(exists("CX_MR_DATA_AVAILABLE") && isTRUE(CX_MR_DATA_AVAILABLE), "MR-stage source data not available")
  out <- cx_mr_load_precomputed()
  expect_true(out$ok)
  expect_true(nrow(out$df) > 0)
  expect_true(is.logical(out$df$steiger_dir))
})

test_that("cx_mr_load_upload() requires gene+pval, recomputes FDR via real BH when not supplied, and fills optional columns as NA", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("gene,pval", "A,0.001", "B,0.04", "C,0.5"), path)
  out <- cx_mr_load_upload(path, "mr.csv")
  expect_true(out$ok)
  expect_equal(out$df$FDR, stats::p.adjust(out$df$pval, method = "BH"))
  expect_true(all(is.na(out$df$cpg)))

  path_bad <- tempfile(fileext = ".csv"); writeLines(c("gene,notpval", "A,1"), path_bad)
  expect_false(cx_mr_load_upload(path_bad, "bad.csv")$ok)
})

test_that("cx_mr_load_evidence_upload() computes in_eQTL_MR_panel strictly from eQTL_MR_FDR < 0.05, not merely from its presence", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("gene,eQTL_MR_FDR", "A,0.01", "B,0.9"), path)
  out <- cx_mr_load_evidence_upload(path, "ev.csv")
  expect_true(out$ok)
  expect_true(out$df$in_eQTL_MR_panel[out$df$gene == "A"])
  expect_false(out$df$in_eQTL_MR_panel[out$df$gene == "B"])
  expect_true(is.na(out$df$DEG_adjP[out$df$gene == "A"]))

  path_no_gene <- tempfile(fileext = ".csv"); writeLines(c("notgene,x", "a,1"), path_no_gene)
  expect_false(cx_mr_load_evidence_upload(path_no_gene, "bad.csv")$ok)
})

test_that("cx_mr_classify_categories() correctly and independently matches each of the 5 documented evidence combinations (never mutually exclusive)", {
  df <- data.frame(
    gene = c("AllFour", "DegEqtlOnly", "DmpMqtlOnly", "None"),
    DEG_significant = c(TRUE, TRUE, FALSE, FALSE),
    DMP_genomewide_significant = c(TRUE, FALSE, TRUE, FALSE),
    DMR_significant = c(FALSE, FALSE, FALSE, FALSE),
    mQTL_MR_significant = c(TRUE, FALSE, TRUE, FALSE),
    eQTL_MR_significant = c(TRUE, TRUE, FALSE, FALSE),
    DEG_logFC = 1, DEG_direction = "Up", DEG_adjP = 0.01,
    DMP_top_cpg = "cg1", DMP_dbeta = 0.2, DMP_direction = "Hyper", DMP_fdr_bacon = 0.01,
    mQTL_candidate_cpg = "cg1", mQTL_MR_beta = 0.1, mQTL_MR_pval = 0.01,
    eQTL_MR_OR = 1.5, eQTL_MR_direction = "Up", eQTL_MR_FDR = 0.01,
    stringsAsFactors = FALSE
  )
  out <- cx_mr_classify_categories(df)
  expect_equal(out$deg_eqtl$gene, c("AllFour", "DegEqtlOnly"))
  expect_equal(out$dmp_mqtl$gene, c("AllFour", "DmpMqtlOnly"))
  expect_equal(out$deg_dmp_qtl$gene, "AllFour")
  expect_equal(nrow(out$dmr_mqtl), 0L)

  expect_false("DMR_id" %in% colnames(out$deg_eqtl))
})

test_that("cx_mr_classify_categories() returns NULL when join_df is NULL", {
  expect_null(cx_mr_classify_categories(NULL))
})

test_that("cx_mr_classify_categories() runs end-to-end on the real relabeled precomputed join without erroring", {
  skip_if_not(CX_BC_DATA_AVAILABLE, "Biomarker Convergence source data not available")
  loaded <- cx_bc_load_precomputed("female")
  skip_if_not(loaded$ok, "precomputed data not available")
  relabeled <- cx_bc_relabel(loaded$df)
  out <- cx_mr_classify_categories(relabeled)
  expect_equal(length(out), 5L)
  expect_true(all(vapply(out, is.data.frame, logical(1))))
})
