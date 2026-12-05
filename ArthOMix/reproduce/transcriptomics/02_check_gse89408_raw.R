## Checks data/preloaded/transcriptomics/raw/GSE89408_raw.rds against GEO.
## The file is the GEOquery ExpressionSet of the GSE89408 series matrix (synovial RNA-seq, so it
## holds sample annotation only, no expression values). This downloads the series matrix from GEO
## again and compares samples, order and every sample-annotation column.
## Run from the app root:  Rscript reproduce/transcriptomics/02_check_gse89408_raw.R
suppressMessages({ library(Biobase); library(GEOquery) })
old <- readRDS(file.path("data", "preloaded", "transcriptomics", "raw", "GSE89408_raw.rds"))
new <- getGEO("GSE89408", GSEMatrix = TRUE, destdir = tempdir(), getGPL = FALSE)[[1]]
po <- pData(old); pn <- pData(new)
same_cols <- identical(sort(names(po)), sort(names(pn)))
same_vals <- same_cols && all(vapply(names(po), function(k) identical(as.character(po[[k]]), as.character(pn[[k]])), logical(1)))
ok <- identical(dim(old), dim(new)) && identical(rownames(po), rownames(pn)) && same_vals &&
  identical(annotation(old), annotation(new))
cat(sprintf("GSE89408: %d samples, %d annotation columns; identical to GEO: %s\n", ncol(old), ncol(po), ok))
if (!ok) quit(status = 1)
