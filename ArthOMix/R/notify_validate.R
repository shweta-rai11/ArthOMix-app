## R/notify_validate.R
## validate() inside an observeEvent()/observe() stops the handler, but Shiny shows its message
## nowhere (it is only displayed by render* outputs), so a button with an unmet requirement
## did nothing at all (validation 2026-12-03, guide 3.2: Cross-Omics "Use this data", and the
## same construct in Multi-Omics, Methylomics MR/Diagnostic/Validation and Enrichment).
## arthomix_notify_validate() takes the same arguments as validate(), stops the handler the
## same way, and shows the message as a notification first. Sourced from global.R.

arthomix_notify_validate <- function(..., errorClass = character(0)) {
  msg <- tryCatch({ shiny::validate(..., errorClass = errorClass); NULL },
                  error = function(e) conditionMessage(e))
  if (is.null(msg)) return(invisible(TRUE))
  if (nzchar(msg)) {
    tryCatch(shiny::showNotification(msg, type = "warning", duration = 10), error = function(e) NULL)
  }
  shiny::req(FALSE)
}
