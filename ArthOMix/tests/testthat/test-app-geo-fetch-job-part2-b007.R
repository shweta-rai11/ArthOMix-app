## Validation 2026-12-03, B-007: GEO fetches ran inside the Shiny process with no time
## limit or cancel, so one slow NCBI response froze the app for every visitor and repeated
## clicks queued behind it. R/geo_fetch_job.R runs the fetch in a separate R process.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))

wait_for_job <- function(job, max_s = 30) {
  t0 <- Sys.time()
  repeat {
    st <- arthomix_bg_job_poll(job)
    if (!identical(st$state, "running")) return(st)
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > max_s) return(st)
    Sys.sleep(0.2)
  }
}

test_that("a background job returns its value without the caller waiting on it", {
  skip_if_not_installed("callr")
  job <- arthomix_bg_job_start(function(x) { Sys.sleep(1); x * 2 }, args = list(x = 21), timeout_s = 30)
  expect_identical(arthomix_bg_job_poll(job)$state, "running")   # control came straight back
  st <- wait_for_job(job)
  expect_identical(st$state, "done")
  expect_identical(st$value, 42)
})

test_that("a job past its time limit is killed and reported as a timeout", {
  skip_if_not_installed("callr")
  job <- arthomix_bg_job_start(function() { Sys.sleep(60); "never" }, timeout_s = 1)
  st <- wait_for_job(job, max_s = 20)
  expect_identical(st$state, "timeout")
  Sys.sleep(0.5)
  expect_false(job$proc$is_alive())
})

test_that("killing a job (Cancel / session end) stops the process", {
  skip_if_not_installed("callr")
  job <- arthomix_bg_job_start(function() { Sys.sleep(60); "never" }, timeout_s = 120)
  expect_true(job$proc$is_alive())
  arthomix_bg_job_kill(job)
  Sys.sleep(0.5)
  expect_false(job$proc$is_alive())
})

test_that("a job that crashes is reported as failed with its message, not thrown", {
  skip_if_not_installed("callr")
  job <- arthomix_bg_job_start(function() stop("boom from child"), timeout_s = 30)
  st <- wait_for_job(job)
  expect_identical(st$state, "failed")
  expect_s3_class(st$value, "error")
  expect_match(conditionMessage(st$value), "boom from child")
})

test_that("the GEO worker is self-contained: it runs in a fresh R process", {
  skip_if_not_installed("callr")
  ## No GEOquery mock reaches a child process, so use a malformed accession on a
  ## nonexistent cache path with no network check: whatever GEO says, the worker must
  ## return a value (list or condition) rather than fail to find its own helpers.
  out <- callr::r(arthomix_geo_fetch_series,
                  args = list(acc = "GSE0", cache_dir = file.path(tempdir(), "geo_selfcontained"),
                              attempts = 1L, check_exists = FALSE))
  expect_true(is.list(out) || inherits(out, "condition"))
})

test_that("transient network errors are retried; other errors are not", {
  calls <- 0
  testthat::local_mocked_bindings(
    getGEO = function(...) { calls <<- calls + 1; if (calls < 3) stop("Timeout was reached") else list(GPL1 = "eset") },
    .package = "GEOquery"
  )
  res <- arthomix_geo_fetch_series("GSE1", cache_dir = tempfile(), attempts = 3L, check_exists = FALSE, retry_wait_s = 0)
  expect_equal(calls, 3)
  expect_identical(res$acc, "GSE1")

  calls <- 0
  testthat::local_mocked_bindings(
    getGEO = function(...) { calls <<- calls + 1; stop("Failed to parse series matrix") },
    .package = "GEOquery"
  )
  res <- arthomix_geo_fetch_series("GSE1", cache_dir = tempfile(), attempts = 3L, check_exists = FALSE, retry_wait_s = 0)
  expect_equal(calls, 1)
  expect_s3_class(res, "error")
  expect_match(conditionMessage(res), "Failed to parse")
})

test_that("the controller rejects a malformed accession without starting a fetch", {
  called <- FALSE
  testthat::local_mocked_bindings(getGEO = function(...) { called <<- TRUE; list() }, .package = "GEOquery")
  shiny::testServer(function(input, output, session) {
    ctl <- arthomix_geo_fetch_controller(input, session)
    res <- ctl$result
  }, {
    session$setInputs(geo_accession = "GSM123")
    session$setInputs(geo_fetch_btn = 1)
    expect_s3_class(res(), "error")
    expect_match(conditionMessage(res()), "valid GEO Series accession")
    expect_false(called)
  })
})
