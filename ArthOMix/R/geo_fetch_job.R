## R/geo_fetch_job.R
## Fetching a GEO series without blocking the app (validation 2026-12-03, B-007).
##
## GEOquery::getGEO() used to run inside the Shiny process with no time limit. The live
## server is a single R process, so one slow fetch froze the site for every visitor, and
## repeated clicks queued further fetches behind it. Here the fetch runs in its own R
## process (callr), with a time limit, retries for transient network errors, a download
## cache and a cancel handle. Uses the job helpers in R/bg_job.R. Sourced from global.R
## (like provenance.R) so tests that load global.R alone get these functions too.

ARTHOMIX_GEO_FETCH_TIMEOUT_S <- 300

## Self-contained so it can run in a fresh R process: callr resets a function's environment
## to the child's global environment, so everything it uses is defined here or called with ::.
## Returns list(acc, platforms, gpl_skipped), or a condition object on failure (never throws).
arthomix_geo_fetch_series <- function(acc, cache_dir = NULL, attempts = 3L, check_exists = TRUE, retry_wait_s = 2) {
  options(timeout = max(300, getOption("timeout", 60)))
  if (!requireNamespace("GEOquery", quietly = TRUE)) {
    return(simpleError("The GEOquery package is not installed in this deployment. Install it with BiocManager::install(\"GEOquery\") to enable fetching by GEO accession, or use \"Upload your own data\" instead."))
  }
  destdir <- if (!is.null(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    cache_dir
  } else tempdir()

  ## Fails fast on a nonexistent/mistyped accession. NA (could not check) falls through to getGEO.
  if (isTRUE(check_exists)) {
    resp <- tryCatch(
      httr::GET(sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=brief", acc),
                httr::timeout(15)),
      error = function(e) NULL)
    txt <- if (!is.null(resp) && !httr::http_error(resp)) tryCatch(httr::content(resp, "text", encoding = "UTF-8"), error = function(e) NULL) else NULL
    if (!is.null(txt)) {
      lines <- strsplit(txt, "\r?\n")[[1]]
      if (!any(grepl(paste0("^\\^SERIES = ", acc, "\\s*$"), lines))) {
        return(simpleError(sprintf(
          "%s was not found on GEO. Check the accession number - it should be an existing Series (GSExxxxx), not a Sample (GSM) or Platform (GPL) ID, and not a typo.",
          acc)))
      }
    }
  }

  fetch_once <- function() {
    gpl_skipped <- FALSE
    gset <- tryCatch(
      suppressMessages(GEOquery::getGEO(acc, GSEMatrix = TRUE, destdir = destdir)),
      error = function(e) {
        if (!grepl("series_data_table_begin", conditionMessage(e), fixed = TRUE)) stop(e)
        gpl_skipped <<- TRUE
        suppressMessages(GEOquery::getGEO(acc, GSEMatrix = TRUE, getGPL = FALSE, destdir = destdir))
      }
    )
    list(gset = gset, gpl_skipped = gpl_skipped)
  }

  ## Retry only what looks like a network hiccup; a malformed series fails the same way every time.
  transient <- function(msg) grepl("timeout|timed out|cannot open|connection|resolve|reset|HTTP error 5|status was '5", msg, ignore.case = TRUE)
  last_err <- NULL
  for (i in seq_len(max(1L, attempts))) {
    out <- tryCatch(fetch_once(), error = function(e) e)
    if (!inherits(out, "error")) break
    last_err <- out
    if (i < attempts && transient(conditionMessage(out))) Sys.sleep(retry_wait_s * i) else break
  }
  if (inherits(out, "error")) {
    return(simpleError(conditionMessage(last_err)))
  }
  if (!is.list(out$gset) || length(out$gset) == 0) {
    return(simpleError(paste(acc, "returned no series matrix from GEO - check the accession is a Series (GSExxxxx), not a Sample (GSM) or Platform (GPL) ID.")))
  }
  list(acc = acc, platforms = out$gset, gpl_skipped = out$gpl_skipped)
}

## Run in a background R process only inside the real app; under shiny::testServer (and in
## scripts) run inline so tests can mock GEOquery in-process.
arthomix_geo_fetch_in_background <- function() {
  isTRUE(getOption("arthomix.geo_fetch_background", TRUE)) && arthomix_bg_available()
}

arthomix_geo_cache_dir <- function() file.path(tempdir(), "arthomix_geo_cache")

## Wires a GEO "Fetch" button to a background fetch inside a module server. Returns a list:
##   result()  - NULL until a fetch finishes, then list(acc, platforms, gpl_skipped) or an error
##   running() - TRUE while a fetch is in progress
##   status_ui() - spinner + elapsed time + Cancel button while running, else NULL
## Only one fetch runs per session; clicks while one is running are ignored, and the Fetch
## button is disabled until it ends. The job is killed when the session ends.
arthomix_geo_fetch_controller <- function(input, session, fetch_btn = "geo_fetch_btn",
                                          accession_input = "geo_accession",
                                          cancel_btn = "geo_fetch_cancel_btn",
                                          timeout_s = ARTHOMIX_GEO_FETCH_TIMEOUT_S) {
  result_rv <- shiny::reactiveVal(NULL)
  job_rv <- shiny::reactiveVal(NULL)

  set_button <- function(enabled) {
    if (!shiny::isRunning()) return(invisible(NULL))
    tryCatch(if (enabled) shinyjs::enable(fetch_btn) else shinyjs::disable(fetch_btn),
             error = function(e) NULL)
  }

  shiny::observeEvent(input[[fetch_btn]], {
    if (!is.null(job_rv())) return()
    acc <- toupper(trimws(input[[accession_input]] %||% ""))
    if (!grepl("^GSE[0-9]+$", acc)) {
      result_rv(simpleError("Enter a valid GEO Series accession, e.g. GSE12345."))
      return()
    }
    result_rv(NULL)
    if (arthomix_geo_fetch_in_background()) {
      job_rv(arthomix_bg_job_start(
        arthomix_geo_fetch_series,
        args = list(acc = acc, cache_dir = arthomix_geo_cache_dir()),
        timeout_s = timeout_s
      ))
      set_button(FALSE)
    } else {
      result_rv(arthomix_geo_fetch_series(acc, cache_dir = arthomix_geo_cache_dir()))
    }
  })

  shiny::observe({
    job <- job_rv()
    shiny::req(job)
    st <- arthomix_bg_job_poll(job)
    if (identical(st$state, "running")) {
      shiny::invalidateLater(1000)
      return()
    }
    job_rv(NULL)
    set_button(TRUE)
    result_rv(switch(st$state,
      done = st$value,
      timeout = simpleError(sprintf(
        "NCBI GEO did not finish sending this series within %d minutes, so the fetch was stopped. GEO may be slow right now - try again later, or download the series matrix yourself and use \"Upload your own data\".",
        round(timeout_s / 60))),
      st$value
    ))
  })

  shiny::observeEvent(input[[cancel_btn]], {
    job <- job_rv()
    if (is.null(job)) return()
    arthomix_bg_job_kill(job)
    job_rv(NULL)
    set_button(TRUE)
    result_rv(simpleError("Fetch cancelled."))
  }, ignoreInit = TRUE)

  session$onSessionEnded(function() arthomix_bg_job_kill(shiny::isolate(job_rv())))

  status_ui <- function() {
    job <- job_rv()
    if (is.null(job)) return(NULL)
    shiny::invalidateLater(1000)
    elapsed <- round(as.numeric(difftime(Sys.time(), job$started, units = "secs")))
    shiny::div(class = "empty-note",
      shiny::icon("spinner", class = "fa-spin"),
      sprintf(" Fetching from NCBI GEO (%d s; stopped automatically after %d minutes). The rest of the app stays usable meanwhile. ",
              elapsed, round(timeout_s / 60)),
      shiny::actionButton(session$ns(cancel_btn), "Cancel", icon = shiny::icon("xmark"), class = "btn-default btn-xs")
    )
  }

  list(result = shiny::reactive(result_rv()), running = shiny::reactive(!is.null(job_rv())), status_ui = status_ui)
}
