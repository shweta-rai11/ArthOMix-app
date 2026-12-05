## Module 2 (Methylomics) - Probe QC "Use QC-filtered probes as the active
## dataset": the kept probes replace methyl_dataset$beta (all samples), parallel
## per-probe matrices follow, and methyl_results$qc records the counts.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "annotation.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "idat_metrics.R"))
source_from_app_root(file.path("R", "methylomics", "02_Quality_Control", "mod_methyl_qc.R"))

qc_promote_fixture <- function(n_probes = 30, n_samples = 12, seed = 240) {
  set.seed(seed)
  mat <- matrix(runif(n_probes * n_samples, 0, 1), n_probes, n_samples,
                 dimnames = list(paste0("cg", 10000000 + 1:n_probes), paste0("S", 1:n_samples)))
  detp <- matrix(0.001, n_probes, n_samples, dimnames = dimnames(mat))
  sheet <- data.frame(sample = colnames(mat), group = rep(c("HC", "RA"), n_samples / 2),
                        sex = rep(c("F", "M"), each = n_samples / 2), stringsAsFactors = FALSE)
  shiny::reactiveValues(beta = mat, sample_sheet = sheet, input_scale = "beta", array_type = "EPIC",
                          rg_set = NULL, mset = NULL, detp = detp, beadcount = NULL,
                          preloaded = FALSE, source_type = "uploaded", source = "qc promote test")
}

test_that("methyl_qc_apply_probe_filter() subsets beta and row-parallel matrices to the kept probes, for every sample", {
  set.seed(1)
  beta <- matrix(runif(40), 10, 4, dimnames = list(paste0("cg", 1:10), paste0("S", 1:4)))
  detp <- matrix(0.01, 10, 4, dimnames = dimnames(beta))
  bead <- matrix(5, 8, 4, dimnames = list(paste0("cg", 1:8), paste0("S", 1:4)))
  out <- methyl_qc_apply_probe_filter(beta, c("cg2", "cg5", "cg9", "cg_absent"), detp = detp, beadcount = bead)
  expect_equal(rownames(out$beta), c("cg2", "cg5", "cg9"))
  expect_equal(ncol(out$beta), 4L)
  expect_equal(out$beta["cg5", ], beta["cg5", ])
  expect_equal(rownames(out$detp), c("cg2", "cg5", "cg9"))
  expect_equal(rownames(out$beadcount), c("cg2", "cg5"))
  expect_equal(out$n_in, 10L)
  expect_equal(out$n_kept, 3L)
  expect_null(methyl_qc_apply_probe_filter(beta, c("cg2"), detp = NULL)$detp)
})

test_that("the promote button writes the QC-filtered probes back to the active dataset and records methyl_results$qc", {
  methyl_dataset <- qc_promote_fixture()
  shiny::isolate(methyl_dataset$beta[1:2, ] <- NA)
  methyl_results <- shiny::reactiveValues()
  shiny::testServer(mod_methyl_qc_server, args = list(id = "qc", methyl_dataset = methyl_dataset, methyl_results = methyl_results), {
    session$setInputs(f_missing = TRUE, missing_max = 0, f_detp = FALSE, f_beadcount = FALSE,
                        f_snp = FALSE, f_noncpg = FALSE, sexchr_mode = "keep",
                        f_crossreactive = FALSE, f_maf = FALSE, f_variance = FALSE, f_sd = FALSE, f_meanrange = FALSE)
    ## Probe QC run on the female stratum only: the kept probes must still be applied to all 12 samples.
    session$setInputs(live_group_col = "sex", live_stratum = "F")
    session$setInputs(run_probe_qc_btn = 1)
    r <- probe_qc_result()
    expect_equal(nrow(r$filtered), 28L)
    expect_equal(ncol(r$filtered), 6L)
    expect_null(methyl_results$qc)
    expect_true(grepl("promote_probe_qc_btn", output$probe_qc_result_ui$html))

    session$setInputs(promote_probe_qc_btn = 1)
    session$flushReact()
    expect_equal(dim(methyl_dataset$beta), c(28L, 12L))
    expect_false(any(c("cg10000001", "cg10000002") %in% rownames(methyl_dataset$beta)))
    expect_equal(rownames(methyl_dataset$detp), rownames(methyl_dataset$beta))
    expect_equal(methyl_results$qc$n_in, 30L)
    expect_equal(methyl_results$qc$n_kept, 28L)
    expect_true(isTRUE(methyl_results$qc$settings$f_missing))
    expect_equal(methyl_dataset$source, "qc promote test")
  })
})
