## Module 1 (Transcriptomics) - Differential Expression: the run summary must
## disclose a sex and/or dataset/batch/study column that has two or more levels
## in the analysed samples but is not in the design (validation 2026-12-03).
## The default model and every number stay as they were.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "01_Data", "crossomics_integration_upload.R"))
source_from_app_root(file.path("R", "provenance.R"))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "04_Differential_Expression", "mod_dge.R"))

dge_note_meta <- function(n = 24) {
  data.frame(sample = paste0("S", seq_len(n)), group = rep(c("HC", "RA"), each = n / 2),
             sex = rep(c("F", "M"), length.out = n),
             dataset = rep(c("GSE1", "GSE2", "GSE2", "GSE1"), length.out = n), stringsAsFactors = FALSE)
}

test_that("dge_unadjusted_terms() lists sex and dataset when they vary and are not in the design", {
  meta <- dge_note_meta()
  expect_identical(dge_unadjusted_terms(meta, "group"), c("sex", "dataset"))
  expect_identical(dge_unadjusted_terms(meta, c("group", "sex")), "dataset")
  expect_identical(dge_unadjusted_terms(meta, c("group", "sex", "dataset")), character(0))

  ## a column with one level left after filtering is not a missing adjustment
  expect_identical(dge_unadjusted_terms(meta[meta$sex == "F", ], "group"), "dataset")

  ## batch that only repeats dataset is reported once, and not at all when dataset is modelled
  meta$batch <- meta$dataset
  expect_identical(dge_unadjusted_terms(meta, "group"), c("sex", "dataset"))
  expect_identical(dge_unadjusted_terms(meta, c("group", "sex", "dataset")), character(0))

  expect_identical(dge_unadjusted_terms(data.frame(sample = "a", group = "x"), "group"), character(0))
  expect_identical(dge_unadjusted_note(c("sex", "dataset")), "This model is not adjusted for: sex, dataset")
  expect_null(dge_unadjusted_note(character(0)))
})

dge_note_dataset <- function(seed = 72) {
  set.seed(seed)
  meta <- dge_note_meta()
  n <- nrow(meta)
  m <- matrix(rnorm(40 * n, mean = 8, sd = 1.2), 40, n, dimnames = list(paste0("GENE", 1:40), meta$sample))
  m[1:5, meta$group == "RA"] <- m[1:5, meta$group == "RA"] + 2
  shiny::reactiveValues(expr = m, meta = meta, source = "dge note cohort", source_type = "uploaded",
                          is_bundled_reference = FALSE, geo_ids = character(0))
}

test_that("the default pooled run shows 'This model is not adjusted for: sex, dataset' and its numbers are the plain weighted limma fit", {
  dataset <- dge_note_dataset()
  results <- shiny::reactiveValues()
  shiny::testServer(mod_dge_server, args = list(id = "dge", dataset = dataset, results = results), {
    session$setInputs(data_source = "pipeline", method = "limma", contrast_col = "group",
                        ref_group = "HC", comp_group = "RA", padj_cut = 0.05, lfc_cut = 0.1)
    session$setInputs(run_btn = 0)
    session$setInputs(run_btn = 1)

    res <- fit_result()
    expect_identical(res$not_adjusted_for, c("sex", "dataset"))
    expect_identical(res$design_formula, "~0 + group")
    html <- fx_html_text(output$summary_ui)
    expect_true(grepl("This model is not adjusted for: sex, dataset", html, fixed = TRUE))

    expr <- shiny::isolate(dataset$expr); meta <- shiny::isolate(dataset$meta)
    grp <- factor(meta$group, levels = c("HC", "RA"))
    design <- model.matrix(~0 + grp); colnames(design) <- c("HC", "RA")
    aw <- limma::arrayWeights(expr, design)
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(expr, design, weights = aw),
                                              limma::makeContrasts(contrasts = "RA-HC", levels = design)))
    tt <- limma::topTable(fit, number = Inf, sort.by = "none")
    got <- res$table[match(rownames(tt), res$table$gene), ]
    expect_equal(got$logFC, tt$logFC, tolerance = 1e-10)
    expect_equal(got$P.Value, tt$P.Value, tolerance = 1e-10)
  })
})

test_that("adjusting for sex removes it from the note; filtering to one sex leaves only dataset", {
  dataset <- dge_note_dataset()
  results <- shiny::reactiveValues()
  shiny::testServer(mod_dge_server, args = list(id = "dge", dataset = dataset, results = results), {
    session$setInputs(data_source = "pipeline", method = "limma", contrast_col = "group",
                        ref_group = "HC", comp_group = "RA", padj_cut = 0.05, lfc_cut = 0.1,
                        covariate_col = "sex", covariate_mode = "adjust")
    session$setInputs(run_btn = 0)
    session$setInputs(run_btn = 1)
    expect_identical(fit_result()$not_adjusted_for, "dataset")
    html <- fx_html_text(output$summary_ui)
    expect_true(grepl("This model is not adjusted for: dataset", html, fixed = TRUE))
    expect_false(grepl("not adjusted for: sex", html, fixed = TRUE))

    session$setInputs(extra_covariates = "dataset")
    session$setInputs(run_btn = 2)
    expect_identical(fit_result()$not_adjusted_for, character(0))
    expect_false(grepl("not adjusted for", fx_html_text(output$summary_ui), fixed = TRUE))
  })
})
