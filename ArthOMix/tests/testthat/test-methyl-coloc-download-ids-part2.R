## Validation 2026-12-03 (guide 3.2): in Methylomics Colocalisation, three downloads appeared
## both in a results tab and in the Export tab under the same output ID, so "Download CSV"
## did nothing. The Export-tab copies now have their own IDs sharing the same handler.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "12_Colocalization", "mod_methyl_coloc.R"))

test_that("no output ID is used by two output widgets in the Colocalisation module", {
  src <- readLines(file.path(app_dir, "R", "methylomics", "12_Colocalization", "mod_methyl_coloc.R"))
  widget <- "(downloadButton|downloadLink|plotOutput|uiOutput|dataTableOutput|DTOutput|tableOutput|textOutput|verbatimTextOutput|plotlyOutput)"
  hits <- regmatches(src, gregexpr(paste0(widget, "\\(ns\\(\"[A-Za-z0-9_]+\"\\)"), src))
  ids <- sub('.*ns\\("([A-Za-z0-9_]+)"\\).*', "\\1", unlist(hits))
  expect_gt(length(ids), 10)
  expect_identical(ids[duplicated(ids)], character(0))
})

test_that("both copies of each download are registered and run the same handler", {
  shiny::testServer(mod_methyl_coloc_server, args = list(id = "mc", dataset = shiny::reactiveValues(),
                                                         results = shiny::reactiveValues()), {
    ## Sensitivity copes with "not run yet": both IDs must write the same file.
    a <- output$dl_sensitivity
    b <- output$dl_sensitivity_export
    expect_true(file.exists(a) && file.exists(b))
    expect_identical(readLines(a), readLines(b))
    ## The other two need a run; both IDs must reach the same handler (and fail the same way),
    ## not "no such output".
    for (id in c("dl_hypotheses", "dl_snp")) {
      e1 <- tryCatch({ output[[id]]; "ok" }, error = conditionMessage)
      e2 <- tryCatch({ output[[paste0(id, "_export")]]; "ok" }, error = conditionMessage)
      expect_identical(e1, e2)
    }
  })
})
