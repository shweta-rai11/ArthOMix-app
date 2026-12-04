## Validation 2026-12-03 (guide 3.2): Methylomics WGCNA "Run Functional Enrichment" stayed blank
## when enrichment could not run, because every error was swallowed. The reason is now shown.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "08_WGCNA_Co_Methylation_Network", "mod_methyl_wgcna.R"))

test_that("nothing is shown before the first click", {
  shiny::testServer(mod_methyl_wgcna_server, args = list(id = "mw", dataset = shiny::reactiveValues()), {
    html <- paste(fx_html_text(tryCatch(output$enrich_result_ui, error = function(e) NULL)), collapse = "")
    expect_false(grepl("empty-note", html, fixed = TRUE))
  })
})

test_that("clicking without a module-trait run shows why enrichment did not run", {
  shiny::testServer(mod_methyl_wgcna_server, args = list(id = "mw", dataset = shiny::reactiveValues()), {
    session$setInputs(enrich_btn = 1)
    expect_match(fx_html_text(output$enrich_result_ui), "Run Module-Trait Analysis first")
  })
})
