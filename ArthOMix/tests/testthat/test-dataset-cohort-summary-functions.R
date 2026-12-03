## Dataset tab's Cohort composition card (R/dataset_cohort_summary.R): per-strategy
## eligibility/warning logic (cohort_strategy_note()), pure function, no reactivity.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))

## Mirrors the reviewer-flagged real dataset: an ambiguous "X or Y" bucket with 0 females
## must not block a strategy about one named disease's own sex comparison.
ambiguous_tbl <- data.frame(
  Cohort = c("Ankylosing spondylitis", "Healthy", "Psoriatic arthritis",
             "Rheumatoid arthritis", "Rheumatoid or Psoriatic arthritis"),
  Female = c(4, 35, 5, 36, 0),
  Male   = c(4, 15, 5, 15, 1),
  Total  = c(8, 50, 10, 51, 1)
)

test_that("cohort_strategy_note() 'compare' ignores ambiguous multi-diagnosis buckets", {
  note <- cohort_strategy_note("compare", ambiguous_tbl)
  expect_true(note$ok)
  expect_false(grepl("Rheumatoid or Psoriatic", note$text))
})

test_that("cohort_strategy_note() 'full' interaction still blocks on the ambiguous bucket's empty cell", {
  note <- cohort_strategy_note("full", ambiguous_tbl)
  expect_false(note$ok)
  expect_match(note$text, "every sex-by-group cell")
})

test_that("cohort_strategy_note() 'compare' still blocks when the real single-diagnosis group is too small", {
  small_tbl <- data.frame(
    Cohort = c("Healthy", "Rheumatoid arthritis"),
    Female = c(35, 1),
    Male   = c(15, 1),
    Total  = c(50, 2)
  )
  note <- cohort_strategy_note("compare", small_tbl)
  expect_false(note$ok)
  expect_match(note$text, "Rheumatoid arthritis")
})

test_that("cohort_strategy_note() 'compare' blocks when only ambiguous groups exist", {
  only_ambiguous <- data.frame(
    Cohort = "Rheumatoid or Psoriatic arthritis",
    Female = 5, Male = 5, Total = 10
  )
  note <- cohort_strategy_note("compare", only_ambiguous)
  expect_false(note$ok)
  expect_match(note$text, "No single-diagnosis group")
})
