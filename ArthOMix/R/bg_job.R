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
## options(arthomix.background_jobs = TRUE/FALSE) forces it on or off (tests, debugging).
arthomix_bg_available <- function() {
  forced <- getOption("arthomix.background_jobs", NA)
  if (!is.na(forced)) return(isTRUE(forced) && requireNamespace("callr", quietly = TRUE))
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

## ---------------------------------------------------------------------------------------------
## A drop-in replacement for ExtendedTask$new(function(...) promises::future_promise(fn(...)))
## (validation 2026-12-03, B-020/B-021/B-023/B-024/B-027/B-028).
##
## Multi-Omics jobs ran in a shared, long-lived future::multisession worker pool with no time
## limit, no cancel and no cleanup when the session closed; on the 2-vCPU Space one user's job
## made the site unreachable for ~14 minutes and 4 of 7 jobs ended in a restart. Here each run
## gets its own fresh R process that loads only the app files it needs, is killed after
## `timeout_s`, on Cancel or when the session ends, and at most ARTHOMIX_BG_MAX_JOBS heavy jobs
## run at once across all sessions (later ones wait, with their place in the queue shown).
##
## Same calls as ExtendedTask: $invoke(...), $status() ("initial", "running", "success",
## "error"; a queued job reports "running"), $result() (silent while not finished, the value on
## success, an error on failure). Extra: $cancel(), $queue_position(), $elapsed().
## Under shiny::testServer() (no running app) invoke() runs `fn` inline, so tests can mock.

ARTHOMIX_BG_MAX_JOBS <- max(1L, suppressWarnings(as.integer(Sys.getenv("ARTHOMIX_BG_MAX_JOBS", "2"))), na.rm = TRUE)
.arthomix_bg_slots <- new.env(parent = emptyenv())
.arthomix_bg_slots$running <- 0L
.arthomix_bg_slots$queue <- character(0)

arthomix_multiomics_source_files <- function(app_dir = getwd()) {
  mo <- sort(list.files(file.path(app_dir, "R", "multiomics"), pattern = "[.][rR]$", recursive = TRUE))
  ## shared_data_helpers.R: helpers global.R also uses (collapse_probes_to_genes, safe_read_rds, ...).
  c("data_paths.R", file.path("R", "provenance.R"), file.path("R", "shared_data_helpers.R"),
    file.path("R", "multiomics", mo))
}

## Runs in the child: load the listed app files, then call `fn` (whose environment callr has
## already reset to the child's global environment) with `args`.
arthomix_bg_source_and_call <- function(app_dir, source_files, fn, args) {
  setwd(app_dir)
  suppressPackageStartupMessages(library(shiny))
  for (f in source_files) source(f, local = globalenv())
  environment(fn) <- globalenv()
  do.call(fn, args)
}

## The copy of `fn` that is sent to the child. callr strips the environment only from its own
## `func`; a function passed inside `args` is serialised with its enclosing environment. For a
## function written inside a module server that is the whole module (session, reactive values,
## every dataset it can reach): 823 MB per MOFA run on 2026-12-04. The child resets the
## environment anyway, so drop it before sending.
arthomix_bg_child_fn <- function(fn) {
  environment(fn) <- globalenv()
  fn
}

arthomix_bg_task <- function(fn, timeout_s = 1200, label = "This analysis",
                             app_dir = getwd(), source_files = arthomix_multiomics_source_files(app_dir)) {
  session <- shiny::getDefaultReactiveDomain()
  status_rv <- shiny::reactiveVal("initial")
  value_rv <- shiny::reactiveVal(NULL)
  error_rv <- shiny::reactiveVal(NULL)
  tick <- shiny::reactiveVal(0)
  job <- NULL; pending_args <- NULL; holds_slot <- FALSE
  ticket <- paste0("job", as.integer(stats::runif(1, 1, 1e9)), format(Sys.time(), "%OS6"))

  release <- function() {
    if (holds_slot) { .arthomix_bg_slots$running <- max(0L, .arthomix_bg_slots$running - 1L); holds_slot <<- FALSE }
    .arthomix_bg_slots$queue <- setdiff(.arthomix_bg_slots$queue, ticket)
  }
  finish <- function(status, value = NULL, error = NULL) {
    release(); job <<- NULL; pending_args <<- NULL
    value_rv(value); error_rv(error); status_rv(status)
  }
  try_start <- function() {
    if (is.null(pending_args) || !is.null(job)) return(FALSE)
    if (.arthomix_bg_slots$running >= ARTHOMIX_BG_MAX_JOBS || !identical(.arthomix_bg_slots$queue[1], ticket)) return(FALSE)
    .arthomix_bg_slots$queue <- setdiff(.arthomix_bg_slots$queue, ticket)
    .arthomix_bg_slots$running <- .arthomix_bg_slots$running + 1L; holds_slot <<- TRUE
    job <<- tryCatch(arthomix_bg_job_start(arthomix_bg_source_and_call,
                       args = list(app_dir = app_dir, source_files = source_files, fn = arthomix_bg_child_fn(fn), args = pending_args),
                       timeout_s = timeout_s),
                     error = function(e) { finish("error", error = simpleError(paste("Could not start the background process:", conditionMessage(e)))); NULL })
    !is.null(job)
  }

  invoke <- function(...) {
    if (identical(shiny::isolate(status_rv()), "running")) return(invisible(FALSE))
    args <- list(...)
    if (!arthomix_bg_available()) {
      status_rv("running")
      out <- tryCatch(do.call(fn, args), error = function(e) e)
      if (inherits(out, "error")) finish("error", error = out) else finish("success", value = out)
      return(invisible(TRUE))
    }
    value_rv(NULL); error_rv(NULL)
    pending_args <<- args
    .arthomix_bg_slots$queue <- c(.arthomix_bg_slots$queue, ticket)
    status_rv("running")
    try_start()
    tick(shiny::isolate(tick()) + 1)
    invisible(TRUE)
  }

  shiny::observe({
    tick()
    if (!identical(status_rv(), "running") || !arthomix_bg_available()) return()
    shiny::invalidateLater(1000)
    if (is.null(job)) { try_start(); return() }
    st <- arthomix_bg_job_poll(job)
    if (identical(st$state, "running")) return()
    if (identical(st$state, "done")) {
      finish("success", value = st$value)
    } else if (identical(st$state, "timeout")) {
      finish("error", error = simpleError(sprintf(
        "%s was stopped after %d minutes. Try fewer features, fewer repeats or a smaller tuning grid.", label, round(timeout_s / 60))))
    } else {
      finish("error", error = st$value)
    }
  })

  cancel <- function() {
    if (!is.null(job)) arthomix_bg_job_kill(job)
    if (identical(shiny::isolate(status_rv()), "running")) finish("error", error = simpleError(paste(label, "was cancelled.")))
    invisible(NULL)
  }
  if (!is.null(session)) session$onSessionEnded(function() { if (!is.null(job)) arthomix_bg_job_kill(job); release() })

  list(
    invoke = invoke,
    cancel = cancel,
    status = function() status_rv(),
    result = function() {
      st <- status_rv()
      if (identical(st, "error")) stop(error_rv())
      if (!identical(st, "success")) shiny::req(FALSE)
      value_rv()
    },
    queue_position = function() {
      tick(); if (identical(status_rv(), "running") && is.null(job)) { shiny::invalidateLater(1000); match(ticket, .arthomix_bg_slots$queue) } else NA_integer_
    },
    elapsed = function() {
      if (is.null(job)) return(NA_real_)
      shiny::invalidateLater(1000); as.numeric(difftime(Sys.time(), job$started, units = "secs"))
    }
  )
}

## Status line for a running arthomix_bg_task(): queue position or elapsed time, the limit, and a
## Cancel button (`cancel_id` is the namespaced input ID; wire it with arthomix_bg_task_cancel_on()).
arthomix_bg_task_status_ui <- function(task, cancel_id, what = "Running", timeout_s = 1200) {
  pos <- task$queue_position()
  msg <- if (!is.na(pos)) {
    sprintf(" %s: waiting for a free slot (%s in the queue). Other users' analyses are running.", what,
            if (pos == 1) "next" else paste0(pos, " in line"))
  } else {
    el <- task$elapsed()
    sprintf(" %s in the background (%s; stopped automatically after %d minutes). The rest of the app stays usable.",
            what, if (is.finite(el)) sprintf("%d s", round(el)) else "starting", round(timeout_s / 60))
  }
  shiny::div(class = "empty-note", shiny::icon("spinner", class = "fa-spin"), msg, " ",
             shiny::actionButton(cancel_id, "Cancel", icon = shiny::icon("xmark"), class = "btn-default btn-xs"))
}

arthomix_bg_task_cancel_on <- function(input, id, task) {
  shiny::observeEvent(input[[id]], task$cancel(), ignoreInit = TRUE)
}
