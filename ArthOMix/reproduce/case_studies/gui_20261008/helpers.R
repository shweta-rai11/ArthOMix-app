Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(shinytest2))
## Run from the ArthOMix app root (or set ARTHOMIX_APP_DIR).
APP_DIR <- normalizePath(Sys.getenv("ARTHOMIX_APP_DIR", "."))
stopifnot(file.exists(file.path(APP_DIR, "global.R")))
OUT <- Sys.getenv("CS_GUI_OUT", file.path(APP_DIR, "reproduce/case_studies/output/gui"))
dir.create(file.path(OUT, "dl"), recursive = TRUE, showWarnings = FALSE)
LOGF <- NULL
logf <- function(...) { msg <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(..., collapse = "")); cat(msg, "\n"); if (!is.null(LOGF)) cat(msg, "\n", file = LOGF, append = TRUE) }
start_app <- function(name) {
  setwd(tempdir())
  app <- AppDriver$new(app_dir = APP_DIR, name = name, height = 1100, width = 1500, timeout = 300 * 1000, load_timeout = 900 * 1000,
                       shiny_args = list(port = httpuv::randomPort()), options = list(shiny.maxRequestSize = 3072 * 1024^2))
  app
}
idle <- function(app, ms = 30000) invisible(try(app$wait_for_idle(timeout = ms), silent = TRUE))
shot <- function(app, name, sel = NULL) { Sys.sleep(2); try(app$get_screenshot(file.path(OUT, "shots", paste0(name, ".png")), selector = sel), silent = TRUE); logf("shot: ", name) }
txt <- function(app, sel) { out <- tryCatch(app$get_text(sel), error = function(e) character(0)); paste(out, collapse = "\n") }
html <- function(app, sel) { h <- tryCatch(app$get_html(sel), error = function(e) character(0)); if (!length(h)) "" else paste(h, collapse = "") }
## poll until `sel` text matches pat (fixed) or timeout seconds elapse; returns the text
wait_txt <- function(app, sel, pat, timeout = 120, every = 2) {
  d <- Sys.time() + timeout
  repeat { t <- txt(app, sel); if (nzchar(pat) && grepl(pat, t, fixed = TRUE)) return(t); if (Sys.time() > d) { logf("TIMEOUT waiting for '", pat, "' in ", sel, " (last text: ", substr(gsub("\\s+", " ", t), 1, 200), ")"); return(t) }; Sys.sleep(every) }
}
wait_input <- function(app, id, timeout = 60) {
  d <- Sys.time() + timeout
  repeat { v <- tryCatch(app$get_values(input = id)$input[[id]], error = function(e) NULL); if (!is.null(v)) return(v); if (Sys.time() > d) { logf("TIMEOUT waiting for input ", id); return(NULL) }; Sys.sleep(1) }
}
wait_el <- function(app, sel, timeout = 60) {
  d <- Sys.time() + timeout
  repeat { h <- html(app, sel); if (nzchar(h)) return(TRUE); if (Sys.time() > d) { logf("TIMEOUT waiting for element ", sel); return(FALSE) }; Sys.sleep(1) }
}
save_txt <- function(name, text) { writeLines(text, file.path(OUT, paste0(name, ".txt"))); logf("saved ", name, ".txt (", nchar(text), " chars)") }
inputs_of <- function(app, prefix) { v <- app$get_values(input = TRUE)$input; v[grepl(paste0("^", prefix), names(v))] }
dump_inputs <- function(app, prefix, name) { v <- inputs_of(app, prefix); v <- v[!vapply(v, is.data.frame, logical(1))]; s <- paste(capture.output(str(v, give.attr = FALSE)), collapse = "\n"); save_txt(name, s) }
errors_txt <- function(app) paste(tryCatch(app$get_text(".shiny-output-error, .shiny-output-error-validation"), error = function(e) character(0)), collapse = " | ")
dismiss_modal <- function(app) { try(app$run_js("$('.modal').modal('hide'); $('.modal-backdrop').remove(); $('body').removeClass('modal-open');"), silent = TRUE); Sys.sleep(1) }
shot_sel <- function(app, name, sel) { Sys.sleep(1); f <- file.path(OUT, "figs", paste0(name, ".png")); r <- try(app$get_screenshot(f, selector = sel), silent = TRUE); logf("fig shot: ", name, if (inherits(r, "try-error")) " FAILED" else ""); }
shot_closest <- function(app, name, anchor, what = ".box") { try(app$run_js(sprintf("$('#shot_target').removeAttr('id'); $('%s').closest('%s').attr('id','shot_target'); window.scrollTo(0,0);", anchor, what)), silent = TRUE); shot_sel(app, name, "#shot_target") }
wait_html_pat <- function(app, sel, pat, timeout = 120) { d <- Sys.time() + timeout; repeat { h <- html(app, sel); if (grepl(pat, h)) return(TRUE); if (Sys.time() > d) { logf("TIMEOUT html pattern ", pat, " in ", sel); return(FALSE) }; Sys.sleep(2) } }
