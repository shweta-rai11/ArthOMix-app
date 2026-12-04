## Validation 2026-12-03, B-020/B-021/B-023/B-024/B-027/B-028: Multi-Omics jobs ran in a shared
## future::multisession pool with no time limit, cancel or cleanup, and one user's job made
## the site unreachable. arthomix_bg_task() (R/bg_job.R) runs each job in its own process.
## These tests use real child processes.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
for (f in arthomix_multiomics_source_files(app_dir)[-(1:2)]) source_from_app_root(f)

bg_cohort <- function(n = 30, seed = 200) {
  set.seed(seed)
  ids <- paste0("S", seq_len(n))
  y <- factor(rep(c("A", "B"), each = n / 2)); names(y) <- ids
  expr <- matrix(rnorm(n * 20), n, 20, dimnames = list(ids, paste0("g", 1:20)))
  expr[y == "B", 1:5] <- expr[y == "B", 1:5] + 2
  meth <- matrix(rnorm(n * 20), n, 20, dimnames = list(ids, paste0("cg", 1:20)))
  meth[y == "B", 1:5] <- meth[y == "B", 1:5] - 2
  list(ids = ids, y = y, layers = list(expression = expr, methylation = meth))
}

in_child <- function(fn, args) {
  callr::r(arthomix_bg_source_and_call,
           args = list(app_dir = app_dir, source_files = arthomix_multiomics_source_files(app_dir), fn = fn, args = args))
}

## The app process (global.R sourced, WGCNA attached, global cor <- WGCNA::cor) and the
## background process (multi-omics files only) must give the same numbers. An earlier mismatch
## came from the unseeded inner tune.block.splsda, not from WGCNA: mixOmics imports stats::cor.
test_that("DIABLO runs in a fresh background process: valid, finds the signal, reproducible", {
  skip_if_not_installed("mixOmics"); skip_if_not_installed("callr")
  cx <- bg_cohort()
  run <- function(layers, outcome, ids, params) { set.seed(7); mi_diablo_run(layers, outcome, ids, params) }
  ## The app always passes the Seed input as params$seed; mixOmics tuning/perf use it.
  p <- list(folds = 3, nrepeat = 1, validation_mode = "manual", validation_method = "mfold", seed = 7)
  child1 <- in_child(run, list(cx$layers, cx$y, cx$ids, p))
  child2 <- in_child(run, list(cx$layers, cx$y, cx$ids, p))
  expect_true(child1$ok)
  expect_setequal(child1$params$blocks, c("expression", "methylation"))
  expect_lt(mi_diablo_performance_summary(child1)$ber, 0.3)
  sel <- mi_diablo_selected_features_df(child1$fit)
  expect_true(all(c("g1", "cg1") %in% sel$feature))   # planted signal features
  expect_equal(mi_diablo_performance_summary(child2), mi_diablo_performance_summary(child1))
  expect_equal(mi_diablo_selected_features_df(child2$fit), sel)
  inline <- run(cx$layers, cx$y, cx$ids, p)
  expect_identical(mi_diablo_performance_summary(inline)$ber, mi_diablo_performance_summary(child1)$ber)
  expect_identical(mi_diablo_performance_summary(inline)$auc, mi_diablo_performance_summary(child1)$auc)
  expect_identical(mi_diablo_selected_features_df(inline$fit), sel)
})

test_that("SNF and SNF clustering with stability give the same result in a background process", {
  skip_if_not_installed("SNFtool"); skip_if_not_installed("callr")
  cx <- bg_cohort()
  p <- list(standardize = TRUE, k_mode = "manual", k = 8, alpha_mode = "manual", alpha = 0.5, t_mode = "manual", t = 20,
            cluster_mode = "manual", n_clusters = 2, cluster_method = "spectral", seed = 1)
  inline <- mi_snf_run(cx$layers, p)
  child <- in_child(mi_snf_run, list(cx$layers, p))
  expect_true(child$ok)
  expect_equal(child$clusters, inline$clusters)

  strat <- function(layers, params, carried) {
    if (is.null(carried)) sfc_snf_run_with_stability(layers, params) else sfc_carried_run_with_stability(carried, layers, params)
  }
  s_inline <- strat(cx$layers, p, NULL)
  s_child <- in_child(strat, list(cx$layers, p, NULL))
  expect_true(s_child$ok)
  expect_equal(s_child$res$clusters, s_inline$res$clusters)
})

test_that("the sex-stratified engine gives the same result in a background process", {
  skip_if_not_installed("randomForest"); skip_if_not_installed("callr")
  set.seed(5)
  n <- 40; ids <- paste0("S", seq_len(n))
  outcome <- rep(c("HC", "RA"), n / 2)
  expr <- matrix(rnorm(n * 20), n, 20, dimnames = list(ids, paste0("g", 1:20))); expr[outcome == "RA", 1:6] <- expr[outcome == "RA", 1:6] + 3
  meth <- matrix(rnorm(n * 20), n, 20, dimnames = list(ids, paste0("cg", 1:20))); meth[outcome == "RA", 1:6] <- meth[outcome == "RA", 1:6] - 3
  meta <- data.frame(outcome = outcome, sex = rep(c("Female", "Male"), each = n / 2), row.names = ids)
  p <- list(folds = 3, repeats = 1, top_expr_rf = 8, top_meth_rf = 8, ntree = 40, min_selected_rf = 3, min_train_rows_rf = 4)
  run <- function(...) { set.seed(3); mss_run_stratified(...) }
  args <- list(expr, meth, meta, "outcome", NULL, "both", "rf", p)
  inline <- do.call(run, args)
  child <- in_child(run, args)
  expect_true(child$ok)
  expect_equal(child$performance, inline$performance)
})

## Drive arthomix_bg_task() inside testServer with background mode switched on.
drive <- function(task_fn, timeout_s = 60, max_jobs = NULL, code) {
  withr::local_options(arthomix.background_jobs = TRUE)
  if (!is.null(max_jobs)) {
    old <- ARTHOMIX_BG_MAX_JOBS; assign("ARTHOMIX_BG_MAX_JOBS", max_jobs, envir = globalenv())
    on.exit(assign("ARTHOMIX_BG_MAX_JOBS", old, envir = globalenv()), add = TRUE)
  }
  code
}

wait_until <- function(session, cond, max_s = 60) {
  for (i in seq_len(max_s * 2)) { if (isTRUE(shiny::isolate(cond()))) return(TRUE); Sys.sleep(0.5); session$elapse(1000) }
  FALSE
}

test_that("a task runs in the background, returns its value and frees its slot", {
  skip_if_not_installed("callr")
  drive(NULL, code = shiny::testServer(function(input, output, session) {
    task <- arthomix_bg_task(function(x) { Sys.sleep(1); x * 2 }, label = "Test job", app_dir = app_dir)
  }, {
    task$invoke(21)
    expect_identical(shiny::isolate(task$status()), "running")
    expect_true(wait_until(session, function() task$status() != "running"))
    expect_identical(shiny::isolate(task$status()), "success")
    expect_identical(shiny::isolate(task$result()), 42)
    expect_identical(.arthomix_bg_slots$running, 0L)
  }))
})

test_that("a task past its time limit is stopped with a clear message", {
  skip_if_not_installed("callr")
  drive(NULL, code = shiny::testServer(function(input, output, session) {
    task <- arthomix_bg_task(function() { Sys.sleep(60); 1 }, timeout_s = 2, label = "DIABLO", app_dir = app_dir)
  }, {
    task$invoke()
    expect_true(wait_until(session, function() task$status() != "running", max_s = 30))
    err <- tryCatch(shiny::isolate(task$result()), error = function(e) e)
    expect_match(conditionMessage(err), "DIABLO was stopped after")
    expect_identical(.arthomix_bg_slots$running, 0L)
  }))
})

test_that("Cancel stops the job and frees the slot", {
  skip_if_not_installed("callr")
  drive(NULL, code = shiny::testServer(function(input, output, session) {
    task <- arthomix_bg_task(function() { Sys.sleep(60); 1 }, label = "SNF", app_dir = app_dir)
  }, {
    task$invoke()
    session$elapse(1000)
    task$cancel()
    expect_identical(shiny::isolate(task$status()), "error")
    expect_match(conditionMessage(tryCatch(shiny::isolate(task$result()), error = function(e) e)), "SNF was cancelled")
    expect_identical(.arthomix_bg_slots$running, 0L)
  }))
})

test_that("with one slot, a second job waits in the queue and starts when the first finishes", {
  skip_if_not_installed("callr")
  drive(NULL, max_jobs = 1L, code = shiny::testServer(function(input, output, session) {
    t1 <- arthomix_bg_task(function() { Sys.sleep(2); "first" }, label = "One", app_dir = app_dir)
    t2 <- arthomix_bg_task(function() "second", label = "Two", app_dir = app_dir)
  }, {
    t1$invoke(); t2$invoke()
    expect_identical(shiny::isolate(t2$queue_position()), 1L)
    expect_true(wait_until(session, function() t1$status() == "success" && t2$status() == "success"))
    expect_identical(shiny::isolate(t1$result()), "first")
    expect_identical(shiny::isolate(t2$result()), "second")
    expect_identical(.arthomix_bg_slots$running, 0L)
    expect_length(.arthomix_bg_slots$queue, 0)
  }))
})

test_that("without a running app the task runs inline (so module tests can mock)", {
  shiny::testServer(function(input, output, session) {
    task <- arthomix_bg_task(function(x) x + 1, app_dir = app_dir)
  }, {
    task$invoke(1)
    expect_identical(shiny::isolate(task$result()), 2)
  })
})

## 2026-12-04: the job function was serialised with its module environment (823 MB per MOFA
## run on disk). Only the function itself may be sent to the child.
test_that("the function sent to the background process does not carry its enclosing data", {
  make_fn <- function() { big <- numeric(5e6); function(x) x + 1 }   # ~40 MB in the closure
  fn <- make_fn()
  expect_gt(length(serialize(fn, NULL)), 3e7)
  sent <- arthomix_bg_child_fn(fn)
  expect_lt(length(serialize(sent, NULL)), 1e6)   # source references only
  expect_identical(sent(1), 2)
  expect_identical(environment(fn)$big[1], 0)   # the caller's own copy is untouched
  src <- paste(readLines(file.path(app_dir, "R", "bg_job.R")), collapse = "\n")
  expect_match(src, "fn = arthomix_bg_child_fn(fn)", fixed = TRUE)
})
