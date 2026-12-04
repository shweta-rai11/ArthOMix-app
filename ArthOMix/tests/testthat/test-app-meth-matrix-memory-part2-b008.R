## Validation 2026-12-03, B-008: loading the preloaded 2.2 GB methylation matrix was followed
## by a whole-site disconnect. A background worker that loaded it kept its own cached copy for
## the life of the worker (measured: worker 912 MB -> 3,116 MB held after the load returned),
## and the sample subset copied the whole matrix even when every column already matched.
## Uses small stand-in files so the test is fast.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))

with_small_meth_files <- function(beta, pheno, code) {
  bp <- tempfile(fileext = ".rds"); pp <- tempfile(fileext = ".rds")
  saveRDS(beta, bp); saveRDS(pheno, pp)
  old <- mget(c("METH_BETA_RAW_RDS", "METH_PHENO_RDS", "METH_RAW_DATA_AVAILABLE"), envir = globalenv())
  assign("METH_BETA_RAW_RDS", bp, envir = globalenv())
  assign("METH_PHENO_RDS", pp, envir = globalenv())
  assign("METH_RAW_DATA_AVAILABLE", TRUE, envir = globalenv())
  saved_cache <- .arthomix_cache[["meth_default_matrix"]]
  .arthomix_cache[["meth_default_matrix"]] <- NULL
  on.exit({
    for (n in names(old)) assign(n, old[[n]], envir = globalenv())
    .arthomix_cache[["meth_default_matrix"]] <- saved_cache
  }, add = TRUE)
  force(code)
}

small_beta <- matrix(runif(20), 5, 4, dimnames = list(paste0("cg", 1:5), paste0("GSM", 1:4)))

test_that("cache = FALSE (the background-worker call) leaves no copy behind", {
  with_small_meth_files(small_beta, data.frame(gsm = paste0("GSM", 1:4)), {
    res <- load_default_meth_matrix(cache = FALSE)
    expect_equal(dim(res$beta), c(5L, 4L))
    expect_null(.arthomix_cache[["meth_default_matrix"]])
  })
})

test_that("the default call still caches for later sessions", {
  with_small_meth_files(small_beta, data.frame(gsm = paste0("GSM", 1:4)), {
    load_default_meth_matrix()
    expect_false(is.null(.arthomix_cache[["meth_default_matrix"]]))
  })
})

test_that("samples are still matched to the sheet when they differ", {
  pheno <- data.frame(gsm = c("GSM3", "GSM1", "GSM9"))
  with_small_meth_files(small_beta, pheno, {
    res <- load_default_meth_matrix(cache = FALSE)
    expect_identical(colnames(res$beta), c("GSM1", "GSM3"))
    expect_identical(res$pheno$sample, c("GSM1", "GSM3"))
    expect_equal(res$beta, small_beta[, c("GSM1", "GSM3")])
  })
})

test_that("the Methylomics Dataset tab asks its background worker not to cache", {
  src <- paste(readLines(file.path(app_dir, "R", "methylomics", "01_Data", "mod_methyl_dataset.R")), collapse = "\n")
  expect_match(src, "future_promise(load_default_meth_matrix(cache = FALSE))", fixed = TRUE)
})
