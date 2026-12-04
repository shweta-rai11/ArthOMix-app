## R/bg_job.R
## Running long work in a separate R process so the Shiny process keeps serving every visitor.
##
## The live server is a single R process: anything slow that runs inside it (a GEO download,
## EpiDISH over a whole cohort) freezes the site for everyone, and on the Space it can fail the
## platform's health check and restart the container (validation 2026-12-03, B-007, B-016).
## These helpers start a function in a callr child process, poll it from an observer with
## invalidateLater(), enforce a wall-clock limit and kill it on Cancel or session end.
##
## The function given to arthomix_bg_job_start() runs in a fresh R process: callr resets its
## environment to the child's global environment, so it must be self-contained (use pkg::fn,
## or receive the functions it needs as arguments).

## Background only inside the real app; under shiny::testServer() and in scripts, callers run
## the same function inline so tests can mock packages in-process.
arthomix_bg_available <- function() {
  shiny::isRunning() && requireNamespace("callr", quietly = TRUE)
}

## A small background-job handle: start / poll / kill, with a wall-clock limit.
arthomix_bg_job_start <- function(func, args = list(), timeout_s = 600) {
  proc <- callr::r_bg(func = func, args = args, supervise = TRUE, package = FALSE)
  list(proc = proc, started = Sys.time(), timeout_s = timeout_s)
}

## Returns list(state = "running" | "done" | "timeout" | "failed", value, elapsed_s).
arthomix_bg_job_poll <- function(job) {
  elapsed <- as.numeric(difftime(Sys.time(), job$started, units = "secs"))
  if (isTRUE(job$proc$is_alive())) {
    if (elapsed > job$timeout_s) {
      arthomix_bg_job_kill(job)
      return(list(state = "timeout", value = NULL, elapsed_s = elapsed))
    }
    return(list(state = "running", value = NULL, elapsed_s = elapsed))
  }
  value <- tryCatch(job$proc$get_result(), error = function(e) e)
  if (inherits(value, "error")) {
    msg <- conditionMessage(value)
    parent <- value$parent
    if (!is.null(parent)) msg <- conditionMessage(parent)
    return(list(state = "failed", value = simpleError(msg), elapsed_s = elapsed))
  }
  list(state = "done", value = value, elapsed_s = elapsed)
}

arthomix_bg_job_kill <- function(job) {
  if (!is.null(job) && !is.null(job$proc)) {
    tryCatch(job$proc$kill_tree(), error = function(e) tryCatch(job$proc$kill(), error = function(e2) NULL))
  }
  invisible(NULL)
}
