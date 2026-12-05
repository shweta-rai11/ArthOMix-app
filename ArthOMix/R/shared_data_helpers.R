## R/shared_data_helpers.R
## Small, dependency-free data helpers used both by the app (sourced from global.R) and by the
## background R processes that run Multi-Omics jobs (R/bg_job.R sources this file there too).
## They used to live in global.R, which the background process does not load: there,
## collapse_probes_to_genes() was missing and Multi-Omics GEO data silently stayed probe-level.

safe_read_rds <- function(path, max_size_mb = 1024,
                           allowed_classes = c("matrix", "array", "data.frame", "numeric",
                                                "integer", "character", "list", "factor")) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    return(list(ok = FALSE, value = NULL, error = "File not found."))
  }
  sz_mb <- as.numeric(file.info(path)$size) / (1024^2)
  if (!is.finite(sz_mb) || sz_mb > max_size_mb) {
    return(list(ok = FALSE, value = NULL,
                error = sprintf("This .rds file is larger than the %sMB limit for uploads.", max_size_mb)))
  }
  if (!requireNamespace("callr", quietly = TRUE)) {
    return(list(ok = FALSE, value = NULL, error = "The .rds upload path requires the 'callr' package, which is not installed."))
  }
  obj <- tryCatch(
    callr::r(function(p) readRDS(p), args = list(path), timeout = 60),
    error = function(e) e
  )
  if (inherits(obj, "condition")) {
    return(list(ok = FALSE, value = NULL, error = "Could not read this .rds file (it may be corrupt, oversized, or in an unsupported format)."))
  }
  cls <- class(obj)
  if (!any(cls %in% allowed_classes)) {
    return(list(ok = FALSE, value = NULL, error = sprintf(
      "This .rds file contains a %s object; only plain matrices, data frames, or vectors are accepted here.",
      paste(cls, collapse = "/"))))
  }
  list(ok = TRUE, value = obj, error = NULL)
}

## Repair gene symbols Excel mangled into dates (e.g. "MARCH1" -> "1-Mar"); all verified in org.Hs.eg.db, SEPT15 excluded.
ARTHOMIX_EXCEL_DATE_GENE_MAP <- local({
  mar <- setNames(paste0("MARCH", 1:11), 1:11)
  sep <- setNames(paste0("SEPT", c(1:12, 14)), c(1:12, 14))
  dec <- c(`1` = "DEC1")
  list(Mar = mar, Sep = sep, Dec = dec)
})

repair_excel_date_gene_symbols <- function(ids) {
  ids <- as.character(ids)
  pattern <- "^(\\d{1,2})-(Mar|Sep|Dec)$|^(Mar|Sep|Dec)-(\\d{1,2})$"
  m <- regmatches(ids, regexec(pattern, ids, ignore.case = TRUE))
  fixed <- ids
  n_fixed <- 0L
  examples <- character(0)
  for (i in seq_along(m)) {
    g <- m[[i]]
    if (length(g) == 0) next
    if (nzchar(g[2])) { day <- g[2]; mon <- g[3] } else { day <- g[5]; mon <- g[4] }
    mon <- paste0(toupper(substr(mon, 1, 1)), tolower(substr(mon, 2, 3)))
    lookup <- ARTHOMIX_EXCEL_DATE_GENE_MAP[[mon]]
    repl <- unname(lookup[as.character(as.integer(day))])
    if (!is.na(repl)) {
      fixed[i] <- repl
      n_fixed <- n_fixed + 1L
      if (length(examples) < 5) examples <- c(examples, sprintf("%s -> %s", ids[i], repl))
    }
  }
  list(ids = fixed, n_fixed = n_fixed, examples = examples)
}

collapse_probes_to_genes <- function(eset) {
  fd <- Biobase::fData(eset)
  col <- grep("^gene[ ._]?symbol$", colnames(fd), ignore.case = TRUE, value = TRUE)[1]
  ex <- Biobase::exprs(eset)
  if (is.na(col)) return(structure(ex, collapsed = FALSE))
  sym <- as.character(fd[[col]])
  sym <- repair_excel_date_gene_symbols(sym)$ids
  keep <- !is.na(sym) & sym != "" & !grepl("///", sym)
  ex <- ex[keep, , drop = FALSE]; sym <- sym[keep]
  ok <- rowSums(is.na(ex)) < ncol(ex)
  ex <- ex[ok, , drop = FALSE]; sym <- sym[ok]
  if (nrow(ex) == 0) return(structure(ex, collapsed = FALSE))
  out <- WGCNA::collapseRows(
    ex, rowGroup = sym, rowID = rownames(ex), method = "MaxMean",
    connectivityBasedCollapsing = FALSE, connectivityPower = 1,
    selectFewestMissing = TRUE, thresholdCombine = NA
  )$datETcollapsed
  structure(out, collapsed = TRUE)
}
