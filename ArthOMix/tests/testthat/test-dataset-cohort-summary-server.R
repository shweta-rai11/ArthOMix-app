## Dataset tab's Cohort composition card (R/dataset_cohort_summary.R): cohort_summary_server()
## reactive wiring, via shiny::testServer.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "dataset_cohort_summary.R"))

## Reproduces the reviewer-flagged real dataset: 120 samples, one of which has an unresolved
## ("X or Y") diagnosis recoded to NA in `group` at load time. table(g)'s default useNA = "no"
## would otherwise silently drop that row from the whole card - both from its own line and from
## every Total - while the rest of the app still counts 120 samples for this dataset.
na_group_meta <- function() {
  cohort <- function(label, n_female, n_male) {
    data.frame(group = label, sex = c(rep("Female", n_female), rep("Male", n_male)),
               stringsAsFactors = FALSE)
  }
  df <- rbind(
    cohort("AS", 4, 4),
    cohort("HC", 35, 15),
    cohort("PsA", 5, 5),
    cohort("RA", 36, 15),
    data.frame(group = NA_character_, sex = "Female", stringsAsFactors = FALSE)
  )
  df$sample <- paste0("S", seq_len(nrow(df)))
  df[c("sample", "group", "sex")]
}

test_that("cohort_summary_server() surfaces an NA-group sample instead of dropping it", {
  shiny::testServer(cohort_summary_server, args = list(meta_reactive = function() na_group_meta()), {
    inf <- info()
    expect_true("Unclassified" %in% inf$table$Cohort)
    expect_equal(sum(inf$table$Total), 120L)
  })
})

test_that("cohort_summary_server() 'compare' strategy ignores the Unclassified bucket", {
  shiny::testServer(cohort_summary_server, args = list(meta_reactive = function() na_group_meta()), {
    inf <- info()
    note <- cohort_strategy_note("compare", inf$table)
    expect_false(grepl("Unclassified", note$text))
  })
})
