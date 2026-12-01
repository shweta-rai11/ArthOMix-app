## Runs the complete testthat suite from the app root and writes one row per test_that() block to
## reproduce/paper_checks/test_results_per_test.csv (the file make_test_catalogue.py and the thesis
## Table "Results of one run of the automated test" are built from).
##   cd <app root>; NOT_CRAN=true TESTTHAT_PARALLEL=false nohup Rscript reproduce/paper_checks/run_full_suite.R > suite.log 2>&1 &
## Needs network for the OpenGWAS-backed tests; takes roughly 75-80 minutes.
suppressPackageStartupMessages(library(testthat))
## testthat stops a run after 10 failures by default; a reporting run must see every file.
testthat::set_max_fails(Inf)
t0 <- Sys.time()
res <- testthat::test_dir("tests/testthat", reporter = testthat::ProgressReporter$new(show_praise = FALSE),
                          stop_on_failure = FALSE, stop_on_warning = FALSE)
df <- as.data.frame(res)
df <- df[, c("file", "context", "test", "nb", "failed", "skipped", "error", "warning", "passed", "real")]
utils::write.csv(df, "reproduce/paper_checks/test_results_per_test.csv", row.names = FALSE)
cat(sprintf("\nFULL SUITE DONE: files=%d blocks=%d expectations=%d passed=%d failed=%d errors=%d warnings=%d skipped=%d elapsed=%.1f min\n",
            length(unique(df$file)), nrow(df), sum(df$nb), sum(df$passed), sum(df$failed), sum(df$error), sum(df$warning), sum(df$skipped),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
