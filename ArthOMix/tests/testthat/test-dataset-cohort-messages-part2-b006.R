## Validation 2026-12-03, B-006: the strategy box said "Every group has enough samples" next
## to small-stratum warnings, and an upload dropped unmatched samples and kept missing values
## without saying so.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))
source_from_app_root(file.path("R", "dataset_import_audit.R"))
source_from_app_root(file.path("R", "transcriptomics", "functions", "expression_type.R"))
source_from_app_root(file.path("R", "transcriptomics", "01_Data", "mod_dataset.R"))

## The validation upload U1: healthy-control males n = 4, every group large in total.
u1_tbl <- data.frame(Cohort = c("HC", "RA"), Female = c(20L, 30L), Male = c(4L, 15L), Total = c(24L, 45L))

test_that("the sex-adjusted strategy names a small sex-by-group cell instead of saying every group is fine", {
  note <- cohort_strategy_note("all", u1_tbl)
  expect_true(note$ok)
  expect_false(grepl("^Every group has enough samples\\.$", note$text))
  expect_match(note$text, "male HC group has only 4")
  ## and it agrees with what the stratified strategy says about the same cell
  expect_match(cohort_strategy_note("male", u1_tbl)$text, "HC group contains only 4")
})

test_that("with every cell large, the sex-adjusted strategy keeps the plain message", {
  big <- data.frame(Cohort = c("HC", "RA"), Female = c(20L, 30L), Male = c(12L, 15L), Total = c(32L, 45L))
  expect_identical(cohort_strategy_note("all", big)$text, "Every group has enough samples.")
})

test_that("upload_alignment_note reports dropped IDs on each side and missing values", {
  kept <- matrix(c(1, NA, 3, 4, 5, 6), 2, 3)
  note <- upload_alignment_note(c("S1", "S2", "S3", "X9"), c("S1", "S2", "S3", "M7", "M8"), kept)
  expect_match(note, "1 expression-matrix column\\(s\\) had no row in the sample sheet and were dropped: X9")
  expect_match(note, "2 sample-sheet row\\(s\\) had no column in the expression matrix and were dropped: M7, M8")
  expect_match(note, "1 expression value\\(s\\) are missing")
  expect_null(upload_alignment_note(c("S1", "S2"), c("S1", "S2"), matrix(1:4, 2)))
})

test_that("loading an upload with unmatched samples shows the dropped IDs in the load message", {
  set.seed(3)
  genes <- paste0("G", 1:60); samples <- paste0("S", 1:8)
  expr <- matrix(rnorm(60 * 9, 8), 60, 9, dimnames = list(genes, c(samples, "EXTRA1")))
  meta <- data.frame(sample = c(samples, "GHOST1"), group = rep(c("HC", "RA"), length.out = 9),
                     sex = rep(c("F", "M"), length.out = 9), stringsAsFactors = FALSE)
  ep <- tempfile(fileext = ".csv"); mp <- tempfile(fileext = ".csv")
  write.csv(data.frame(gene = genes, expr, check.names = FALSE), ep, row.names = FALSE)
  write.csv(meta, mp, row.names = FALSE)

  dataset <- shiny::reactiveValues()
  shiny::testServer(mod_dataset_server, args = list(id = "ds", dataset = dataset), {
    session$setInputs(expr_file = fx_mkfile(ep), meta_file = fx_mkfile(mp))
    session$setInputs(map_id = "sample", map_group = "group", map_sex = "sex", map_batch = "(none)",
                      declared_data_type = "logtransformed")
    session$setInputs(load_btn = 1)
    expect_equal(ncol(dataset$expr), 8L)
    msg <- fx_html_text(output$load_message)
    expect_match(msg, "EXTRA1")
    expect_match(msg, "GHOST1")
  })
})
