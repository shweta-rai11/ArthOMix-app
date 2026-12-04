## Module 3 (Multiomics) - B-026: Gene-CpG Mapping / Biomarker Card
## significance must come from the genome-wide FDR (never BH over the
## pre-selected pair table), a column named dbeta must never hold an
## M-value difference, and the "candidates" download must filter.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "multiomics", "functions", "multiomics_plots.R"))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))
source_from_app_root(file.path("R", "multiomics", "functions", "multiomics_helpers.R"))
source_from_app_root(file.path("R", "multiomics", "06_Gene_CpG_Mapping", "multiomics_mapping_helpers.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "multiomics", "06_Gene_CpG_Mapping", "mod_multi_mapping.R"))
source_from_app_root(file.path("R", "multiomics", "08_Biomarker_Card", "mod_multi_biomarkercard.R"))

b026_pairs <- function() {
  data.frame(
    gene_symbol = c("G1", "G2", "G3", "G4"),
    cpg = c("cg1", "cg2", "cg3", "cg4"),
    region_fine = c("TSS200", "TSS200", "Body", "TSS200"),
    log2fc = c(2, 2, 2, 2),
    expr_p = c(1e-9, 1e-9, 1e-9, 1e-9),
    delta_M = c(-1.2, -1.2, 1.2, -1.2),
    meth_p = c(1e-9, 1e-9, 1e-9, 1e-9),
    genome_expr_fdr = c(0.99, 0.001, NA, 0.001),
    genome_meth_fdr = c(0.001, 0.001, 0.001, NA),
    stringsAsFactors = FALSE
  )
}

test_that("multi_mapping_add_fdr(): expr_fdr/meth_fdr are the genome-wide values; BH over the panel is kept as panel_* only", {
  df <- b026_pairs()
  out <- multi_mapping_add_fdr(df)
  expect_equal(out$expr_fdr, df$genome_expr_fdr)
  expect_equal(out$meth_fdr, df$genome_meth_fdr)
  expect_equal(out$panel_expr_fdr, stats::p.adjust(df$expr_p, method = "BH"))
  expect_equal(out$panel_meth_fdr, stats::p.adjust(df$meth_p, method = "BH"))
  expect_true(all(out$panel_expr_fdr < 1e-6))
})

test_that("multi_mapping_add_fdr(): with no genome-wide columns the significance FDR is NA, never the within-panel value", {
  df <- b026_pairs()[, c("gene_symbol", "cpg", "expr_p", "meth_p")]
  out <- multi_mapping_add_fdr(df)
  expect_true(all(is.na(out$expr_fdr)))
  expect_true(all(is.na(out$meth_fdr)))
  expect_true(all(out$panel_expr_fdr < 1e-6))
})

test_that("genome-wide FDR 0.99 with a tiny within-panel p is NOT significant; NA genome-wide is NA / not assessable, never TRUE", {
  df <- multi_mapping_add_fdr(b026_pairs())
  out <- mcc_classify_direction(df, expr_thresh = 1, expr_fdr_thresh = 0.05, meth_thresh = 0.5, meth_fdr_thresh = 0.05)
  expect_identical(out$sig_expression[1], FALSE)
  expect_identical(out$sig_methylation[1], TRUE)
  expect_identical(as.character(out$direction_classification[1]), "Weak/uncertain")

  expect_identical(out$sig_expression[2], TRUE)
  expect_identical(out$sig_methylation[2], TRUE)
  expect_identical(as.character(out$direction_classification[2]), "Up expression + Hypomethylation")
  expect_identical(out$canonical[2], TRUE)

  expect_true(is.na(out$sig_expression[3]))
  expect_true(is.na(out$sig_methylation[4]))
  expect_false(isTRUE(out$sig_expression[3]))
  expect_false(isTRUE(out$sig_methylation[4]))
  expect_identical(as.character(out$direction_classification[3]), MCC_SIG_NOT_ASSESSABLE)
  expect_identical(as.character(out$direction_classification[4]), MCC_SIG_NOT_ASSESSABLE)
  expect_true(is.na(out$canonical[3]))
  expect_identical(mcc_significance_label(out$sig_expression), c("No", "Yes", MCC_SIG_NOT_ASSESSABLE, "Yes"))
  expect_false("dbeta" %in% colnames(out))
})

test_that("a pair that is not assessable or not genome-wide significant can never be labelled 'Supported'", {
  df <- multi_mapping_add_fdr(b026_pairs())
  df <- mcc_classify_direction(df, expr_thresh = 1, expr_fdr_thresh = 0.05, meth_thresh = 0.5, meth_fdr_thresh = 0.05)
  df$correlation_r <- NA_real_; df$diablo <- FALSE; df$snf <- FALSE
  sc <- mcc_priority_score(df)
  expect_identical(sc$evidence_label[2], MCC_LABEL_SUPPORTED)
  expect_false(any(sc$evidence_label[c(1, 3, 4)] == MCC_LABEL_SUPPORTED))
  expect_equal(mcc_summary_counts(cbind(df, sc[, c("priority_score", "evidence_label")]))$n_significant, 1L)
})

test_that("mcc_methylation_stats() names the M-value difference delta_M (no dbeta column), distinct from the real delta_beta", {
  set.seed(2600)
  ids <- paste0("S", 1:20)
  group <- setNames(rep(c("HC", "RA"), 10), ids)
  meth <- matrix(runif(20 * 3, 0.3, 0.5), 20, 3, dimnames = list(ids, paste0("cg", 1:3)))
  meth[group == "RA", 1] <- meth[group == "RA", 1] + 0.3
  out <- mcc_methylation_stats(meth, group, value_type = "beta")
  expect_true(out$ok)
  expect_false("dbeta" %in% colnames(out$df))
  expect_true(all(c("delta_M", "delta_beta") %in% colnames(out$df)))
  expect_false(isTRUE(all.equal(out$df$delta_M, out$df$delta_beta)))
  b <- meth[, "cg1"]
  expect_equal(out$df$delta_beta[out$df$feature == "cg1"], mean(b[group == "RA"]) - mean(b[group == "HC"]))
  m <- log2(b / (1 - b))
  expect_equal(out$df$delta_M[out$df$feature == "cg1"], mean(m[group == "RA"]) - mean(m[group == "HC"]), tolerance = 1e-6)
})

test_that("mcc_join_genome_wide_significance() stores the lookup's M-value difference as genome_meth_delta_M, not as a dbeta", {
  df <- data.frame(sex = "female", gene_id = "ENSG1", cpg = "cg1", stringsAsFactors = FALSE)
  deg <- data.frame(sex = "female", ensembl_id = "ENSG1", logFC_response = 0.4, p_response = 0.01, fdr_response = 0.99)
  dmp <- data.frame(sex = "female", CpG = "cg1", delta_M_response = 0.7, p_response = 0.02, fdr_response = 0.9)
  out <- mcc_join_genome_wide_significance(df, deg, dmp)
  expect_equal(out$genome_meth_delta_M, 0.7)
  expect_equal(out$genome_expr_fdr, 0.99)
  expect_false(any(grepl("dbeta", colnames(out))))
})

test_that("mcc_candidate_rows() keeps only the supported + prioritised labels (the old filter kept every row)", {
  df <- data.frame(gene_symbol = paste0("G", 1:4),
                   evidence_label = c(MCC_LABEL_SUPPORTED, MCC_LABEL_PRIORITISED, MCC_LABEL_CANDIDATE, MCC_LABEL_CANDIDATE),
                   stringsAsFactors = FALSE)
  out <- mcc_candidate_rows(df)
  expect_equal(out$gene_symbol, c("G1", "G2"))
  expect_true(all(out$evidence_label %in% c(MCC_LABEL_SUPPORTED, MCC_LABEL_PRIORITISED)))
  expect_false(MCC_LABEL_CANDIDATE %in% MCC_CANDIDATE_DOWNLOAD_LABELS)
  expect_equal(nrow(mcc_candidate_rows(df[3:4, ])), 0L)
})

test_that("preloaded mapping tables: no dbeta column, expr_fdr/meth_fdr are genome-wide, nothing is significant without a genome-wide FDR below threshold", {
  for (cohort in unname(MULTI_MAPPING_COHORTS)) {
    reg <- multi_read_registry_table(cohort)
    if (!isTRUE(reg$ok)) next
    input <- list(cohort = cohort, sex = "all", region = character(0), expr_thresh = 0.1, expr_fdr_thresh = 0.05,
                  meth_thresh = 0.1, meth_fdr_thresh = 0.05, genome_p_thresh = 0.05)
    res <- mcc_build_preloaded(input, multi_results = list())
    expect_true(isTRUE(res$ok), info = cohort)
    df <- res$pairs_df
    expect_false("dbeta" %in% colnames(df), info = cohort)
    expect_false(any(grepl("dbeta", colnames(df))), info = cohort)
    expect_true(all(c("delta_M", "panel_expr_fdr", "panel_meth_fdr", "genome_expr_fdr", "genome_meth_fdr") %in% colnames(df)), info = cohort)
    expect_identical(df$expr_fdr, df$genome_expr_fdr, info = cohort)
    expect_identical(df$meth_fdr, df$genome_meth_fdr, info = cohort)
    expect_equal(df$delta_M, reg$df$delta_M[seq_len(nrow(df))], info = cohort)
    expect_true(all(is.na(df$sig_expression[is.na(df$genome_expr_fdr)])), info = cohort)
    expect_true(all(is.na(df$sig_methylation[is.na(df$genome_meth_fdr)])), info = cohort)
    ok_e <- !is.na(df$genome_expr_fdr); ok_m <- !is.na(df$genome_meth_fdr)
    expect_false(any(df$sig_expression[ok_e] & df$genome_expr_fdr[ok_e] >= 0.05), info = cohort)
    expect_false(any(df$sig_methylation[ok_m] & df$genome_meth_fdr[ok_m] >= 0.05), info = cohort)
    both <- df$sig_expression %in% TRUE & df$sig_methylation %in% TRUE
    expect_true(all(df$evidence_label[!both] != MCC_LABEL_SUPPORTED), info = cohort)
  }
  skip_if(!any(vapply(unname(MULTI_MAPPING_COHORTS), function(c) isTRUE(multi_read_registry_table(c)$ok), logical(1))),
          "preloaded Gene-CpG mapping tables not available in this deployment")
})

test_that("live mapping run: significance follows the layer-wide FDR, the within-panel FDR is kept separately, and no dbeta column is exported", {
  skip_if_not(requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE), "450K annotation not installed")
  ar <- cx_get_region_annotation("450K")
  skip_if_not(isTRUE(ar$ok), "450K annotation failed to load")
  real_cpgs <- utils::head(rownames(ar$anno)[toupper(ar$anno$gene) %in% "TP53"], 3)
  skip_if(length(real_cpgs) < 2, "fewer than 2 real CpGs annotated to TP53 in this deployment's manifest")
  set.seed(2610)
  n <- 20; ids <- paste0("S", seq_len(n)); grp <- rep(c("HC", "RA"), each = n / 2)
  expr <- matrix(rnorm(n * 3), n, 3, dimnames = list(ids, c("TP53", "BRCA1", "EGFR")))
  expr[grp == "RA", "TP53"] <- expr[grp == "RA", "TP53"] + 3
  meth <- matrix(runif(n * length(real_cpgs), 0.3, 0.5), n, length(real_cpgs), dimnames = list(ids, real_cpgs))
  meth[grp == "RA", ] <- meth[grp == "RA", ] + 0.15
  multi_dataset <- shiny::reactiveValues(
    active = TRUE, source = "upload", layers = list(Transcriptomics = expr, Methylomics = meth),
    layer_meta = list(Transcriptomics = list(omics_type = "rnaseq"), Methylomics = list(omics_type = "methylation")),
    sample_meta = data.frame(design = grp, row.names = ids, stringsAsFactors = FALSE), table_label = NULL
  )
  multi_results <- shiny::reactiveValues()
  shiny::testServer(mod_multi_mapping_server, args = list(id = "cc", multi_dataset = multi_dataset, multi_results = multi_results), {
    session$setInputs(
      data_source = "active", expr_layer = "Transcriptomics", meth_layer = "Methylomics",
      source = "All candidates", sex = "all", array_type = "450K",
      custom_genes = "TP53", custom_cpgs = character(0), design_col = "design",
      expr_thresh = 1, expr_fdr_thresh = 0.05, meth_thresh = 0.1, meth_fdr_thresh = 0.05, cor_method = "pearson"
    )
    session$setInputs(run_btn = 1)
    r <- state$result
    expect_true(isTRUE(r$ok))
    df <- r$pairs_df
    expect_false("dbeta" %in% colnames(df))
    expect_true(all(c("delta_M", "delta_beta", "panel_expr_fdr", "panel_meth_fdr") %in% colnames(df)))
    expect_identical(df$expr_fdr, df$genome_expr_fdr)
    expect_identical(df$meth_fdr, df$genome_meth_fdr)
    expect_false(isTRUE(all.equal(df$delta_M, df$delta_beta)))
    expect_true(all(abs(df$delta_beta) < 1))
    expect_false("dbeta" %in% colnames(multi_results$mapping$df))
  })
})

test_that("Biomarker Card: a layer without a genome-wide FDR is reported 'Not assessable', never 'Yes'", {
  r <- data.frame(sig_expression = TRUE, expr_fdr = NA_real_, sig_methylation = NA, meth_fdr = 0.2,
                  log2fc = 2, delta_M = -1, panel_expr_fdr = 1e-6, stringsAsFactors = FALSE)
  expect_true(is.na(mbc_sig(r, "sig_expression", "expr_fdr")))
  expect_true(is.na(mbc_sig(r, "sig_methylation", "meth_fdr")))
  html <- as.character(mbc_section_expression(r))
  expect_true(grepl(MCC_SIG_NOT_ASSESSABLE, html, fixed = TRUE))
  expect_true(grepl("Genome-wide FDR", html, fixed = TRUE))
  expect_true(grepl("within-panel (descriptive)", html, fixed = TRUE))
  expect_false(grepl("<td>Yes</td>", html, fixed = TRUE))
  r2 <- data.frame(sig_expression = TRUE, expr_fdr = 0.01, stringsAsFactors = FALSE)
  expect_identical(mbc_sig(r2, "sig_expression", "expr_fdr"), TRUE)
})
