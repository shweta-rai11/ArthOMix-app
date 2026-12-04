## Validation 2026-12-03, B-002: the first click on many Run buttons did nothing.
## eventReactive(..., ignoreInit = TRUE) discards its first evaluation, which is the click when
## nothing read the result earlier; observeEvent(<eventReactive>(), ignoreInit = TRUE) drops the
## first result. All such sites were fixed; this guard keeps the construct out of the app.

test_that("no eventReactive uses ignoreInit = TRUE, and no observer uses it on an eventReactive", {
  files <- list.files(file.path(app_dir, "R"), pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
  offenders <- character(0)
  for (f in files) {
    pd <- getParseData(parse(f, keep.source = TRUE))
    src <- readLines(f)
    event_reactives <- unique(sub("^\\s*([A-Za-z_.][A-Za-z0-9_.]*)\\s*<-\\s*eventReactive\\(.*", "\\1",
                                  grep("^\\s*[A-Za-z_.][A-Za-z0-9_.]*\\s*<-\\s*eventReactive\\(", src, value = TRUE)))
    calls <- pd[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text %in% c("eventReactive", "observeEvent"), ]
    for (i in seq_len(nrow(calls))) {
      call_expr <- pd$parent[pd$id == calls$parent[i]]
      kids <- pd[pd$parent == call_expr, ]
      k <- which(kids$token == "SYMBOL_SUB" & kids$text == "ignoreInit")
      if (!length(k)) next
      kids <- kids[order(kids$line1, kids$col1), ]
      k <- which(kids$token == "SYMBOL_SUB" & kids$text == "ignoreInit")
      if (getParseText(pd, kids$id[k + 2]) != "TRUE") next
      if (calls$text[i] == "eventReactive") {
        offenders <- c(offenders, sprintf("%s:%d eventReactive", basename(f), calls$line1[i]))
      } else {
        trig <- getParseText(pd, kids$id[which(kids$token == "expr")[2]])
        if (sub("\\(\\)$", "", trig) %in% event_reactives && grepl("\\(\\)$", trig)) {
          offenders <- c(offenders, sprintf("%s:%d observeEvent(%s)", basename(f), calls$line1[i], trig))
        }
      }
    }
  }
  expect_identical(offenders, character(0))
})
