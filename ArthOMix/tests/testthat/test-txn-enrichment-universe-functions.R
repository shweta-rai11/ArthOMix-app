## Module 1 (Transcriptomics) - Functional Enrichment background universe must be
## mapped with the same alias-aware harmoniser as the input list, so measured
## genes whose row name is an outdated symbol (CXorf23 -> BCLAF3, C5orf30 -> MACIR)
## are not reported "not measured" (validation 2026-12-03, B-004).

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "crossomics", "functions", "integration", "crossomics_integration_helpers.R"))
source_from_app_root(file.path("R", "transcriptomics", "14_Functional_Enrichment", "mod_enrichment.R"))

test_that("enrich_universe_entrez() keeps rows named with outdated symbols in the universe", {
  skip_if_not_installed("org.Hs.eg.db")
  rows <- c("CXorf23", "C5orf30", "TP53", "IL6", "NOT_A_REAL_GENE_XYZ")
  u <- enrich_universe_entrez(rows)
  expect_true(isTRUE(u$ok))
  current <- cx_harmonize_gene_ids(c("BCLAF3", "MACIR", "TP53"))$df
  expect_true(all(current$entrez_id %in% u$entrez))
  expect_equal(u$n_measured, 5L)
  expect_equal(length(u$entrez), 4L)

  ## the old strict official-symbol mapping loses exactly these two
  strict <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = rows, keytype = "SYMBOL", columns = "ENTREZID"))
  expect_false(any(current$entrez_id[1:2] %in% strict$ENTREZID))
})

test_that("enrich_universe_label() states the mapped count and defers the tested background to BgRatio", {
  lab <- enrich_universe_label(15667)
  expect_true(grepl("15,667 measured gene", lab, fixed = TRUE))
  expect_true(grepl("mapped to Entrez", lab, fixed = TRUE))
  expect_true(grepl("BgRatio", lab, fixed = TRUE))
})

test_that("a run on a matrix whose rows use outdated symbols tests them and shows the user's own spelling", {
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("clusterProfiler")
  d0 <- load_default_dataset()
  immune <- c("IL6", "TNF", "IL1B", "CXCL8", "IL10", "STAT3", "NFKB1", "TLR4")
  keep <- unique(c(intersect(immune, rownames(d0$expr)), utils::head(rownames(d0$expr), 3000)))
  expr <- d0$expr[keep, , drop = FALSE]
  ## rename two measured rows to outdated symbols; they must stay "measured"
  spare <- setdiff(rownames(expr), c(immune, "BCLAF3", "MACIR"))[1:2]
  rownames(expr)[match(spare, rownames(expr))] <- c("CXorf23", "C5orf30")
  dataset <- shiny::reactiveValues(expr = expr, meta = d0$meta, source = "universe test",
                                     source_type = "uploaded", is_bundled_reference = FALSE)
  results <- shiny::reactiveValues()
  shiny::testServer(mod_enrichment_server, args = list(id = "enr", dataset = dataset, results = results), {
    session$setInputs(gene_source = "own", ontology = "GO_BP", qval_cut = 0.05,
                      gene_list = paste(c(intersect(immune, rownames(expr)), "CXorf23", "C5orf30", "Notagene1"), collapse = "\n"))
    session$setInputs(run_btn = 0)
    session$setInputs(run_btn = 1)
    res <- result()
    expect_false(any(c("CXorf23", "C5orf30", "CXORF23", "C5ORF30") %in% res$excluded_not_measured))
    expect_identical(res$unmapped_genes, "Notagene1")
    expect_true(grepl("BgRatio", res$universe_label, fixed = TRUE))
  })
})
