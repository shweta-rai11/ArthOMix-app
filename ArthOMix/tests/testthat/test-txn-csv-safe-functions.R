## Module 1 (Transcriptomics) - tx_csv_safe(): spreadsheet-formula guard used by
## every Feature Selection and Diagnostic Model CSV download. The old pattern
## "^[=+\\-@]" was an invalid regex (TRE: Invalid character range), so every
## download errored (validation 2026-12-03, B-001).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "transcriptomics", "09_Feature_Selection", "mod_featureselection.R"))

test_that("tx_csv_safe() prefixes formula-leading cells with a quote and leaves gene symbols untouched", {
  expect_identical(tx_csv_safe(c("=a", "-b", "+c", "@d", "TP53")), c("'=a", "'-b", "'+c", "'@d", "TP53"))
})

test_that("tx_csv_safe() does not error and handles hyphenated symbols, numbers and NA", {
  expect_no_error(tx_csv_safe(c("HLA-DRB1", "MT-CO1", "a=b", "a-b")))
  expect_identical(tx_csv_safe(c("HLA-DRB1", "MT-CO1", "a=b")), c("HLA-DRB1", "MT-CO1", "a=b"))
  expect_identical(tx_csv_safe(c(1, -2)), c("1", "'-2"))
  expect_identical(tx_csv_safe(character(0)), character(0))
})

test_that("no file under R/transcriptomics still carries the invalid character-class pattern", {
  files <- list.files(file.path(app_dir, "R", "transcriptomics"), pattern = "\\.[rR]$", recursive = TRUE, full.names = TRUE)
  bad <- vapply(files, function(f) any(grepl("[=+\\\\-@]", readLines(f, warn = FALSE), fixed = TRUE)), logical(1))
  expect_false(any(bad), info = paste(basename(files[bad]), collapse = ", "))
})
