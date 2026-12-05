#!/usr/bin/env Rscript
# 06_prepare_GSE137634.R -- Newcastle Early Arthritis Clinic (treatment-naive), RA vs disease controls, paired within patient.
#   CD4+ T cells: expression GSE141934 (Illumina HT-12, log2 normalised) + 450K methylation GSE137593
#   CD19+ B cells: expression GSE142049 + 450K methylation GSE137594
# Per cell type: link by clinic number, keep patients with both layers; probes -> current HGNC symbol (illuminaHumanv4.db;
# duplicate symbols -> most expressed probe); 450K: detection p > 0.01 -> NA, drop probes >10% missing, common-SNP probes
# (MAF >= 0.05) and chrX/Y; QC: recorded sex vs XIST expression and vs chrX methylation.
suppressMessages({ library(data.table); library(illuminaHumanv4.db); library(org.Hs.eg.db); library(IlluminaHumanMethylation450kanno.ilmn12.hg19) })
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
MO  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY/MULTIOMICS"
RAW <- file.path(MO, "data", "raw", "GSE137634"); PRO <- file.path(MO, "data", "processed"); TAB <- file.path(MO, "TABLE")

read_series <- function(f) {                                       # annotation + data table of a series matrix
  L <- readLines(gzcon(file(f, "rb"))); b <- which(L == "!series_matrix_table_begin"); e <- which(L == "!series_matrix_table_end")
  H <- L[startsWith(L, "!Sample_")]; sp <- lapply(strsplit(H, "\t"), function(v) gsub('^"|"$', "", v))
  get <- function(k) sp[[which(sapply(sp, `[`, 1) == k)[1]]][-1]
  a <- data.table(gsm = get("!Sample_geo_accession"), title = get("!Sample_title"), source = get("!Sample_source_name_ch1"))
  for (v in sp[sapply(sp, `[`, 1) == "!Sample_characteristics_ch1"]) a[, (make.names(sub(":.*", "", v[2]))) := trimws(sub("^[^:]*:", "", v[-1]))]
  a[, patient := as.integer(sapply(regmatches(title, gregexpr("[0-9]+", title)), function(z) tail(z, 1)))]
  dat <- if (length(b) && e - b > 2) fread(text = L[(b + 1):(e - 1)]) else NULL
  list(ann = a, dat = dat)
}
cur <- keys(org.Hs.eg.db, "SYMBOL")
al  <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, "ALIAS"), "SYMBOL", "ALIAS")))[, .(k = uniqueN(SYMBOL), s = SYMBOL[1]), by = ALIAS][k == 1]
harm <- function(x) { i <- !(x %in% cur) & x %in% al$ALIAS; x[i] <- al$s[match(x[i], al$ALIAS)]; x }
a450 <- as.data.table(as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)[, c("chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "CpG_maf", "SBE_maf")]), keep.rownames = "cpg")

prep <- function(cell, expr_acc, meth_acc) {
  ex <- read_series(file.path(RAW, sprintf("%s_series_matrix.txt.gz", expr_acc)))
  ma <- read_series(file.path(RAW, sprintf("%s_series_matrix.txt.gz", meth_acc)))$ann
  ## expression: probes -> symbols
  E <- as.matrix(ex$dat[, -1]); rownames(E) <- ex$dat$ID_REF
  sym <- mapIds(illuminaHumanv4.db, rownames(E), "SYMBOL", "PROBEID", multiVals = "first")
  E <- E[!is.na(sym), ]; sym <- harm(sym[!is.na(sym)]); o <- order(-rowMeans(E)); E <- E[o, ]; sym <- sym[o]
  E <- E[!duplicated(sym), ]; rownames(E) <- sym[!duplicated(sym)]
  ## methylation: beta + detection p
  mm <- fread(cmd = sprintf("gunzip -c '%s'", file.path(RAW, sprintf("%s_norm_avg_beta_pval.txt.gz", meth_acc))))
  bi <- grep("^EA[0-9]+$", names(mm)); pi <- bi + 1L
  beta <- as.matrix(mm[, ..bi]); det <- as.matrix(mm[, ..pi]); rownames(beta) <- mm$ID_REF; rm(mm); invisible(gc())
  colnames(beta) <- as.character(as.integer(sub("^EA", "", colnames(beta))))
  ## pair by clinic number
  ann <- merge(ex$ann[, .(patient, gsm_expr = gsm, group = fifelse(grepl("Rheumatoid", source), "RA", "DC"), sex = substr(toupper(gender), 1, 1),
                          age = as.numeric(age), first_dx = first_diagnosis, working_dx = working_diagnosis)],
               ma[, .(patient, gsm_meth = gsm, group_m = fifelse(grepl("Rheumatoid", source), "RA", "DC"), sex_m = substr(toupper(gender), 1, 1), age_m = as.numeric(age))], by = "patient")
  stopifnot(all(ann$group == ann$group_m), all(ann$sex == ann$sex_m), all(ann$age == ann$age_m))
  ann <- ann[as.character(patient) %in% colnames(beta)]
  ann[, `:=`(RA = as.integer(group == "RA"), female = as.integer(sex == "F"), id = as.character(patient))]
  colnames(E) <- ex$ann$patient[match(colnames(E), ex$ann$gsm)]
  E <- E[, ann$id]; beta <- beta[, ann$id]; det <- det[, match(ann$id, colnames(beta))]
  n0 <- nrow(beta); beta[det > 0.01] <- NA; rm(det); invisible(gc()); beta <- beta[rowMeans(is.na(beta)) <= 0.10, ]
  ea <- a450[cpg %in% rownames(beta)]
  xm <- colMeans(beta[ea[chr == "chrX", cpg], ], na.rm = TRUE)
  drop <- ea[chr %in% c("chrX", "chrY") | (!is.na(CpG_maf) & CpG_maf >= 0.05) | (!is.na(SBE_maf) & SBE_maf >= 0.05), cpg]
  beta <- beta[setdiff(rownames(beta), drop), ]; beta[beta < 1e-3] <- 1e-3; beta[beta > 1 - 1e-3] <- 1 - 1e-3
  ## sex QC
  yg <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"), rownames(E))
  sc <- if ("XIST" %in% rownames(E)) E["XIST", ] else if (length(yg)) -colMeans(E[yg, , drop = FALSE]) else rep(NA_real_, ncol(E))
  qc <- data.table(id = ann$id, sex = ann$sex, expr_marker = sc, xmeth = xm[ann$id])
  if (all(is.na(sc))) qc[, sex_expr := NA_character_] else {
    km <- kmeans(sc, centers = range(sc)); qc[, sex_expr := fifelse(km$cluster == which.max(km$centers), "F", "M")] }
  qc[, sex_meth := fifelse(xmeth > mean(range(xmeth)), "F", "M")]
  say("%s expression sex markers: XIST %s; Y genes: %s", cell, "XIST" %in% rownames(E), paste(yg, collapse = ",") )
  say("%s: paired n=%d (RA %d / DC %d; F %d / M %d); genes %d; CpGs %d -> %d; sex concordance expr %d/%d, meth %d/%d", cell, nrow(ann), sum(ann$RA), sum(1 - ann$RA),
      sum(ann$female), sum(1 - ann$female), nrow(E), n0, nrow(beta), sum(qc$sex_expr == qc$sex, na.rm = TRUE), sum(!is.na(qc$sex_expr)), sum(qc$sex_meth == qc$sex), nrow(qc))
  fwrite(qc, file.path(TAB, sprintf("06_sex_QC_%s.csv", cell))); fwrite(ann, file.path(TAB, sprintf("06_sample_annotation_%s.csv", cell)))
  saveRDS(list(ann = ann, expr = E, beta = beta, ann450 = a450[cpg %in% rownames(beta)]), file.path(PRO, sprintf("GSE137634_%s_paired.rds", cell)))
}
prep("CD4", "GSE141934", "GSE137593")
prep("B", "GSE142049", "GSE137594")
say("DONE")
