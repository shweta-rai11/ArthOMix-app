## Validation 2026-12-03, B-014: the Methylomics Biomarker Card mixed stored and live evidence:
## (a) "User dataset significant: Yes" came from the preloaded pipeline tables, (b) "No sex
## information" was shown when the live analysis had failed for another reason, (c) it quoted
## the stored external AUC (0.791) while this session's Validation module gave other values.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "15_Biomarker_Analysis", "mod_methyl_biomarkercard.R"))

test_that("(a) preloaded-pipeline significance and this session's dataset are separate rows", {
  d <- list(dmp_female = data.frame(fdr_bacon = 0.001), dmp_male = NULL,
            live = list(ok = FALSE, reason = "This CpG is not present in the currently loaded beta matrix."),
            primary_gene = NA, island = NULL, resolved = list(regulatory_group = NA))
  html <- as.character(bc_section_evidence_summary(d))
  expect_match(html, "Preloaded pipeline \\(GSE42861 DMP, bacon FDR &lt;= 0.05\\)")
  expect_match(html, "This session.{1,6}s loaded dataset")
  expect_match(html, "Not tested: This CpG is not present in the currently loaded beta matrix.")
  expect_false(grepl("User dataset significant", html))
})

test_that("(a) a live result is reported with its own P value", {
  d <- list(dmp_female = NULL, dmp_male = NULL,
            live = list(ok = TRUE, overall = list(ok = TRUE, p_value = 0.2)),
            primary_gene = NA, island = NULL, resolved = list(regulatory_group = NA))
  html <- as.character(bc_section_evidence_summary(d))
  expect_match(html, "No \\(P = 0.2")
  expect_match(html, "Not in the stored tables")
})

test_that("(c) this session's Validation runs that used the CpG are reported, others are not", {
  runs <- list(
    a = list(model_id = "rf", label = "Random forest", feature_ids = c("cg21740204", "cg1"), ext_roc = list(auc = 0.42), n_used = 30, ran_at = "t1", cohort = "GSE111942"),
    b = list(model_id = "glm", label = "Logistic", feature_ids = c("cg9"), ext_roc = list(auc = 0.9), n_used = 30, ran_at = "t2")
  )
  tbl <- bc_session_validation_runs(runs, "cg21740204")
  expect_equal(nrow(tbl), 1)
  expect_identical(tbl$Model, "Random forest")
  expect_match(bc_session_validation_text(tbl), "Random forest: AUC 0.42")
  expect_identical(bc_session_validation_text(NULL), "Not run in this session")

  d <- list(dmp_female = NULL, dmp_male = NULL, live = list(ok = FALSE, reason = "x"),
            primary_gene = NA, island = NULL, resolved = list(regulatory_group = NA))
  expect_match(as.character(bc_section_evidence_summary(d, session_validation = tbl)), "Random forest: AUC 0.42")
})

test_that("(c) stored external AUCs are the thesis Chapter 3 results, labelled by thesis figure and cohort", {
  ## cg02659117 is in the female all-three-selector panels (Figures 3.18 and 3.19); its own GSE111942 AUC is 0.469.
  m <- bc_thesis_design_membership("cg02659117")
  expect_setequal(m$Figure, c("Figure 3.18", "Figure 3.19"))
  expect_identical(unique(m$`This CpG: GSE111942 AUC`), "0.469")
  ext <- bc_thesis_design_performance(m, evaluations = c("GSE111942", "E-MTAB-6988"))
  expect_setequal(colnames(ext), c("Stratum", "Figure", "Algorithm", "GSE111942", "E-MTAB-6988"))
  expect_equal(nrow(ext), 12)   # six algorithms x two panels
  expect_null(bc_thesis_design_membership("cg00000029"))
  src <- paste(readLines(file.path(app_dir, "R", "methylomics", "15_Biomarker_Analysis", "mod_methyl_biomarkercard.R")), collapse = "\n")
  expect_false(grepl("`External validation AUC` =", src, fixed = TRUE))
})

test_that("(c) the Validation module publishes its runs to the shared results", {
  src <- paste(readLines(file.path(app_dir, "R", "methylomics", "14_Validation", "mod_methyl_validation.R")), collapse = "\n")
  expect_match(src, "results$validation_runs <- reactiveValuesToList(vruns)", fixed = TRUE)
})
