## Validation 2026-12-03 (guide 3.2): validate() inside an observer stopped the handler but
## showed nothing, so buttons such as Cross-Omics "Use this data" did nothing. Observers now use
## arthomix_notify_validate(), which stops the handler the same way and shows the message.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))

test_that("passes silently when every requirement is met", {
  shown <- character(0)
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { shown <<- c(shown, ui); "id" }, .package = "shiny")
  expect_true(arthomix_notify_validate(shiny::need(TRUE, "never shown")))
  expect_length(shown, 0)
})

test_that("an unmet requirement shows its message and stops the handler like validate()", {
  shown <- character(0)
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { shown <<- c(shown, ui); "id" }, .package = "shiny")
  err <- tryCatch(arthomix_notify_validate(shiny::need(FALSE, "Load a dataset first.")), error = function(e) e)
  expect_s3_class(err, "shiny.silent.error")
  expect_identical(shown, "Load a dataset first.")
})

test_that("inside an observer the handler stops after the message, and the session survives", {
  shown <- character(0)
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { shown <<- c(shown, ui); "id" }, .package = "shiny")
  ran_past <- FALSE
  shiny::testServer(function(input, output, session) {
    shiny::observeEvent(input$go, {
      arthomix_notify_validate(shiny::need(!is.null(input$data), "Pick a table first."))
      ran_past <<- TRUE
    })
  }, {
    session$setInputs(go = 1)
    expect_false(ran_past)
    expect_identical(shown, "Pick a table first.")
    session$setInputs(data = "x", go = 2)
    expect_true(ran_past)
  })
})

test_that("no observer in the app calls validate() directly any more", {
  files <- list.files(file.path(app_dir, "R"), pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
  offenders <- character(0)
  for (f in files) {
    pd <- getParseData(parse(f, keep.source = TRUE))
    obs <- pd[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text %in% c("observeEvent", "observe"), ]
    for (i in seq_len(nrow(obs))) {
      call <- pd$parent[pd$id == pd$parent[pd$id == obs$id[i]]]
      l1 <- pd$line1[pd$id == call]; l2 <- pd$line2[pd$id == call]
      v <- pd[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text == "validate" & pd$line1 >= l1 & pd$line2 <= l2, ]
      for (j in seq_len(nrow(v))) {
        anc <- v$parent[j]; inner <- FALSE
        while (!is.na(anc) && anc != call && anc != 0) {
          k <- pd[pd$parent == anc & pd$token == "expr", ]
          fn <- pd$text[pd$parent %in% k$id & pd$token == "SYMBOL_FUNCTION_CALL"]
          if (any(grepl("^render|^reactive$|^eventReactive$|^tryCatch$", fn))) { inner <- TRUE; break }
          anc <- pd$parent[pd$id == anc]
        }
        if (!inner) offenders <- c(offenders, sprintf("%s:%d", basename(f), v$line1[j]))
      }
    }
  }
  expect_identical(unique(offenders), character(0))
})
