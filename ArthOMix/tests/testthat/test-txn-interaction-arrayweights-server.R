## Module 1 (Transcriptomics) - Sex Interaction Analysis must weight samples
## with limma::arrayWeights exactly as the Differential Expression tab does
## (validation 2026-12-03, bug-fix guide section 1.6).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "11_Sex_Interaction_Analysis", "mod_interaction.R"))

## Unequal sample quality (three noisy arrays) so array weights are far from 1 and the weighted fit must differ.
interaction_weights_fixture <- function(n_per_cell = 6, seed = 811) {
  set.seed(seed)
  n <- n_per_cell * 4
  genes <- paste0("GENE", 1:60)
  samples <- paste0("S", 1:n)
  grp <- rep(rep(c("HC", "RA"), each = n_per_cell), times = 2)
  sx  <- rep(c("F", "M"), each = n_per_cell * 2)
  m <- matrix(rnorm(60 * n, mean = 8, sd = 0.6), 60, n, dimnames = list(genes, samples))
  m[1:6, grp == "RA" & sx == "M"] <- m[1:6, grp == "RA" & sx == "M"] + 1.2
  noisy <- c(2, 9, 17)
  m[, noisy] <- m[, noisy] + matrix(rnorm(60 * length(noisy), sd = 2.5), 60, length(noisy))
  meta <- data.frame(sample = samples, group = grp, sex = sx, stringsAsFactors = FALSE)
  list(expr = m, meta = meta)
}

test_that("tx_limma_weighted_fit() is lmFit with limma::arrayWeights as sample weights", {
  fx <- interaction_weights_fixture()
  built <- interaction_build_design(factor(fx$meta$group, levels = c("HC", "RA")), factor(fx$meta$sex, levels = c("F", "M")), NULL)
  aw <- limma::arrayWeights(fx$expr, built$design)
  direct <- limma::lmFit(fx$expr, built$design, weights = aw)
  helper <- tx_limma_weighted_fit(fx$expr, built$design)
  expect_equal(helper$coefficients, direct$coefficients, tolerance = 1e-12)
  expect_equal(helper$sigma, direct$sigma, tolerance = 1e-12)
})

test_that("interaction-coefficient statistics equal a direct arrayWeights limma fit and differ from the unweighted fit", {
  fx <- interaction_weights_fixture()
  dataset <- shiny::reactiveValues(expr = fx$expr, meta = fx$meta, source = "interaction weights test",
                                     source_type = "uploaded", is_bundled_reference = FALSE, geo_ids = character(0))
  grp <- factor(fx$meta$group, levels = c("HC", "RA"))
  sx  <- factor(fx$meta$sex, levels = c("F", "M"))
  built <- interaction_build_design(grp, sx, NULL)
  coef_int <- built$coef_names$interaction

  aw <- limma::arrayWeights(fx$expr, built$design)
  expect_gt(max(aw) / min(aw), 2)
  tt_w <- limma::topTable(limma::eBayes(limma::lmFit(fx$expr, built$design, weights = aw)),
                           coef = coef_int, number = Inf, sort.by = "none")
  tt_u <- limma::topTable(limma::eBayes(limma::lmFit(fx$expr, built$design)),
                           coef = coef_int, number = Inf, sort.by = "none")

  shiny::testServer(mod_interaction_server, args = list(id = "int", dataset = dataset, results = shiny::reactiveValues()), {
    session$setInputs(ref_group = "HC", comp_group = "RA", ref_sex = "F", comp_sex = "M", padj_cut = 0.05)
    session$setInputs(run_btn = 0)
    session$setInputs(run_btn = 1)
    res <- fit_result()
    got <- res$tables$interaction
    got <- got[match(rownames(tt_w), got$gene), , drop = FALSE]

    for (cl in c("logFC", "t", "P.Value", "adj.P.Val")) {
      expect_equal(got[[cl]], tt_w[[cl]], tolerance = 1e-10, info = cl)
    }
    expect_gt(max(abs(got$t - tt_u$t)), 1e-3)
    expect_gt(max(abs(got$P.Value - tt_u$P.Value)), 1e-6)

    ## within-comparison-sex contrast comes from the same weighted fit
    fit_wc <- limma::eBayes(limma::contrasts.fit(limma::lmFit(fx$expr, built$design, weights = aw), built$contrast))
    tt_wc <- limma::topTable(fit_wc, coef = "within_comp_sex", number = Inf, sort.by = "none")
    got_wc <- res$tables$within_comp_sex
    got_wc <- got_wc[match(rownames(tt_wc), got_wc$gene), , drop = FALSE]
    expect_equal(got_wc$t, tt_wc$t, tolerance = 1e-10)

    expect_true(isTRUE(res$array_weights_used))
    html <- fx_html_text(output$summary_ui)
    expect_true(grepl("array quality weights", html, ignore.case = TRUE))
  })
})
