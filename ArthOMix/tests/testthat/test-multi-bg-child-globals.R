## 2026-12-04: Multi-Omics jobs run in a background R process that loads only
## arthomix_multiomics_source_files(), not global.R. Two helpers there depended on global.R:
## multi_live_run_mofa() (MULTI_MOFA_AVAILABLE -> "object not found", MOFA failed on the live
## site) and multi_geo_platform_matrix() (collapse_probes_to_genes -> silently left GEO data
## probe-level). Both now work in that process.

suppressWarnings(suppressMessages(source_from_app_root("global.R")))

in_child <- function(fn, args = list()) {
  callr::r(arthomix_bg_source_and_call,
           args = list(app_dir = app_dir, source_files = arthomix_multiomics_source_files(app_dir), fn = fn, args = args))
}

test_that("a GEO platform matrix is collapsed to genes inside the background process", {
  skip_if_not_installed("callr"); skip_if_not_installed("Biobase"); skip_if_not_installed("WGCNA")
  ex <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9), 3, dimnames = list(c("p1", "p2", "p3"), c("s1", "s2", "s3")))
  fd <- data.frame(`Gene Symbol` = c("TNF", "TNF", "IL6"), row.names = rownames(ex), check.names = FALSE)
  eset <- Biobase::ExpressionSet(ex, featureData = Biobase::AnnotatedDataFrame(fd))
  out <- in_child(function(e) multi_geo_platform_matrix(e, collapse_genes = TRUE), list(eset))
  expect_true(out$ok)
  expect_true(out$collapsed)
  expect_setequal(colnames(out$mat), c("TNF", "IL6"))
})

test_that("the MOFA entry point runs in the background process without global.R", {
  skip_if_not_installed("callr")
  out <- in_child(function() tryCatch(multi_live_run_mofa(list()), error = function(e) list(ok = FALSE, error = conditionMessage(e))))
  expect_false(grepl("not found", out$error %||% "", fixed = TRUE))
})

test_that("no computational helper in the background file set depends on a global.R-only name", {
  child <- new.env(); glob <- new.env()
  old <- setwd(app_dir); on.exit(setwd(old), add = TRUE)
  suppressWarnings(suppressMessages({
    for (f in arthomix_multiomics_source_files(app_dir)) sys.source(file.path(app_dir, f), envir = child, keep.source = FALSE)
    sys.source(file.path(app_dir, "global.R"), envir = glob, keep.source = FALSE)
  }))
  only_global <- setdiff(ls(glob, all.names = TRUE), ls(child, all.names = TRUE))
  ## Styling objects and the Shiny modules themselves only ever run in the app process.
  allowed <- c("%||%", "ARTHOMIX_COLORS", "ARTHOMIX_STATUS", "theme_arthomix", "arthomix_pair",
               "ARTHOMIX_ASYNC_AVAILABLE", "MULTI_MOFA_AVAILABLE", "MULTI_SNF_LIVE_AVAILABLE", "validate")
  fns <- Filter(function(n) is.function(child[[n]]) && !grepl("plot|heatmap|_ui$|_server$|card|badge|note|stat_card", n), ls(child))
  bad <- character(0)
  for (n in fns) {
    g <- setdiff(intersect(codetools::findGlobals(child[[n]], merge = TRUE), only_global), allowed)
    if (length(g)) bad <- c(bad, sprintf("%s: %s", n, paste(g, collapse = ", ")))
  }
  expect_identical(bad, character(0))
})
