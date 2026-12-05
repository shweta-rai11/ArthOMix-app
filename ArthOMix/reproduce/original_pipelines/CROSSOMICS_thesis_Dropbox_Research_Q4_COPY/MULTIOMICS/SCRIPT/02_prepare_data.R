#!/usr/bin/env Rscript
# 02_prepare_data.R -- paired PBMC RNA-seq (GSE138746) + EPIC methylation (GSE138653), 80 RA patients.
#  1 sample annotation from both series matrices, linked by the patient index (01..80) in the sample titles
#  2 RNA-seq: expressed-gene filter, TMM, log2-CPM; Ensembl -> current HGNC symbol
#  3 EPIC: detection p > 0.01 -> NA; drop probes >10% missing, common-SNP probes (CpG/SBE MAF >= 0.05), chrX/Y
#  4 PBMC cell proportions from methylation (EpiDISH, RPC, centDHSbloodDMC.m)
#  5 QC: recorded sex vs XIST/RPS4Y1 expression and vs chrX methylation (confirms both layers are the same person)
suppressMessages({ library(data.table); library(edgeR); library(org.Hs.eg.db); library(EpiDISH)
                   library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
MO  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY/MULTIOMICS"
RAW <- file.path(MO, "data", "raw"); PRO <- file.path(MO, "data", "processed"); TAB <- file.path(MO, "TABLE")

## ---- 1. sample annotation ---------------------------------------------------------------------
read_ann <- function(f) {
  L <- readLines(gzcon(file(f, "rb")), n = 200); L <- L[startsWith(L, "!Sample_")]
  sp <- lapply(strsplit(L, "\t"), function(v) gsub('^"|"$', "", v))
  titles <- sp[[which(sapply(sp, `[`, 1) == "!Sample_title")]][-1]
  d <- data.table(title = titles, gsm = sp[[which(sapply(sp, `[`, 1) == "!Sample_geo_accession")]][-1])
  for (v in sp[sapply(sp, `[`, 1) == "!Sample_characteristics_ch1"]) {
    k <- sub(":.*", "", v[2]); d[, (make.names(tolower(k))) := trimws(sub("^[^:]*:", "", v[-1]))] }
  d[, id := as.integer(sub(".*_", "", title))]; d
}
ra <- read_ann(file.path(RAW, "GSE138746_series_matrix.txt.gz"))[cell.type == "PBMC"]
ma <- read_ann(file.path(RAW, "GSE138653_series_matrix.txt.gz"))
stopifnot(setequal(ra$id, ma$id), nrow(ra) == 80)
ann <- merge(ra[, .(id, gsm_rna = gsm, rna_title = title, sex, age = as.numeric(age), drug, response, rf, anti.ccp)],
             ma[, .(id, gsm_meth = gsm, meth_title = title, sex_meth = sex, age_meth = as.numeric(age), smoking = smokingstatus,
                    bmi_w = as.numeric(weight), bmi_h = as.numeric(height))], by = "id")
stopifnot(all(ann$sex == ann$sex_meth), all(abs(ann$age - ann$age_meth) < 1e-6))
ann[, `:=`(female = as.integer(sex == "f"), drug = fifelse(grepl("^A", drug), "ADA", "ETN"),
           response3 = factor(response, c("no", "moderate", "good")), responder = as.integer(response %in% c("good", "moderate")),
           rf_pos = as.integer(rf == "Positive"), ccp_pos = as.integer(anti.ccp == "Positive"), bmi = bmi_w / (bmi_h / 100)^2)]
ann[, code := sub("^PBMC_", "", rna_title)]                                   # e.g. E_n_01, shared by both matrices
log("linked %d patients: %d F / %d M; ADA %d / ETN %d; response good %d / moderate %d / no %d", nrow(ann), sum(ann$female), sum(1 - ann$female),
    sum(ann$drug == "ADA"), sum(ann$drug == "ETN"), sum(ann$response == "good"), sum(ann$response == "moderate"), sum(ann$response == "no"))

## ---- 2. RNA-seq -------------------------------------------------------------------------------
## raw reads (all 80 PBMC); row 2 of the file holds sequencing IDs. Patient 09 is absent from the authors' normalised
## PBMC matrix (their QC exclusion); it is excluded here too, and its library size is reported.
cnt <- fread(cmd = sprintf("gunzip -c '%s'", file.path(RAW, "GSE138746_rawReadsData.csv.gz")), header = FALSE)
setnames(cnt, c("ensembl", unlist(cnt[1, -1]))); cnt <- cnt[-(1:2)]                      # row 1 = sample names, row 2 = sequencing IDs
ens <- cnt$ensembl; cnt <- cnt[, grep("^PBMC_", names(cnt)), with = FALSE]
cnt <- as.matrix(cnt[, lapply(.SD, as.numeric)]); rownames(cnt) <- ens; colnames(cnt) <- sub("^PBMC_", "", colnames(cnt))
libsize <- colSums(cnt); norm_codes <- sub("^\"?PBMC_|\"$", "", strsplit(readLines(gzcon(file(file.path(RAW, "GSE138746_Counts_Normalization_PBMC.csv.gz"), "rb")), n = 1), ",")[[1]][-1])
norm_codes <- gsub('"', "", sub('^"?PBMC_', "", norm_codes))
excluded <- setdiff(colnames(cnt), norm_codes)
log("RNA raw counts: %d samples; excluded as in the authors' normalised matrix: %s (library %.1fM vs median %.1fM)",
    ncol(cnt), paste(excluded, collapse = ","), libsize[excluded] / 1e6, median(libsize) / 1e6)
ann <- ann[!code %in% excluded]
stopifnot(all(ann$code %in% colnames(cnt))); cnt <- cnt[, ann$code]
y <- DGEList(cnt); keep <- filterByExpr(y, min.count = 10); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
logcpm <- cpm(y, log = TRUE, prior.count = 2)
cur <- keys(org.Hs.eg.db, "SYMBOL")
sym <- mapIds(org.Hs.eg.db, sub("\\..*", "", rownames(logcpm)), "SYMBOL", "ENSEMBL", multiVals = "first")
logcpm <- logcpm[!is.na(sym), ]; sym <- sym[!is.na(sym)]
o <- order(-rowMeans(logcpm)); logcpm <- logcpm[o, ]; sym <- sym[o]                # duplicate symbols: keep the most expressed
logcpm <- logcpm[!duplicated(sym), ]; rownames(logcpm) <- sym[!duplicated(sym)]
log("RNA: %d Ensembl genes, %d expressed, %d with a unique symbol", length(ens), sum(keep), nrow(logcpm))
## sex check (expression)
ygenes <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"), rownames(logcpm))
xs <- data.table(code = colnames(logcpm), XIST = if ("XIST" %in% rownames(logcpm)) logcpm["XIST", ] else NA_real_,
                 Y = if (length(ygenes)) colMeans(logcpm[ygenes, , drop = FALSE]) else NA_real_)
# no chrY genes in the count matrix (removed upstream), so XIST alone: 2-cluster split
km <- kmeans(xs$XIST, centers = range(xs$XIST)); hi <- which.max(km$centers)
xs[, sex_expr := fifelse(km$cluster == hi, "f", "m")]
log("expression sex markers: XIST %s; Y genes used: %s", "XIST" %in% rownames(logcpm), paste(ygenes, collapse = ","))

## ---- 3. EPIC methylation ----------------------------------------------------------------------
mm <- fread(cmd = sprintf("gunzip -c '%s'", file.path(RAW, "GSE138653_MatrixProcessed_Raw.csv.gz")))
bcol <- grep("AVG_Beta$", names(mm), value = TRUE); pcol <- sub("AVG_Beta$", "DectionPval", bcol)
beta <- as.matrix(mm[, ..bcol]); det <- as.matrix(mm[, ..pcol]); rownames(beta) <- mm$ID_REF; rm(mm); invisible(gc())
colnames(beta) <- sub("^DNA_(.*)__AVG_Beta$", "\\1", bcol); stopifnot(all(ann$code %in% colnames(beta)))
beta <- beta[, ann$code]; det <- det[, match(ann$code, colnames(beta))]
n0 <- nrow(beta); beta[det > 0.01] <- NA; rm(det); invisible(gc())
beta <- beta[rowMeans(is.na(beta)) <= 0.10, ]
ea <- as.data.table(as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)[, c("chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "CpG_maf", "SBE_maf")]), keep.rownames = "cpg")
ea <- ea[cpg %in% rownames(beta)]
## sex check (methylation): mean beta of chrX CpG-island probes (X-inactivation -> intermediate in females)
xi <- ea[chr == "chrX", cpg]; xm <- colMeans(beta[xi, ], na.rm = TRUE)
drop <- ea[chr %in% c("chrX", "chrY") | (!is.na(CpG_maf) & CpG_maf >= 0.05) | (!is.na(SBE_maf) & SBE_maf >= 0.05), cpg]
beta <- beta[setdiff(rownames(beta), drop), ]
log("EPIC: %d probes -> %d after detection, SNP and sex-chromosome filters", n0, nrow(beta))
beta[beta < 1e-3] <- 1e-3; beta[beta > 1 - 1e-3] <- 1 - 1e-3

## ---- 4. cell proportions (PBMC) ---------------------------------------------------------------
data(centDHSbloodDMC.m, package = "EpiDISH")
bi <- beta; for (j in seq_len(ncol(bi))) { k <- is.na(bi[, j]); if (any(k)) bi[k, j] <- rowMeans(bi[k, , drop = FALSE], na.rm = TRUE) }
cf <- epidish(beta.m = bi[intersect(rownames(bi), rownames(centDHSbloodDMC.m)), ], ref.m = centDHSbloodDMC.m, method = "RPC")$estF
cf <- as.data.table(cf, keep.rownames = "code"); rm(bi); invisible(gc())
log("cell fractions (median): %s", paste(sprintf("%s=%.2f", names(cf)[-1], sapply(cf[, -1], median)), collapse = ", "))

## ---- 5. QC table + save --------------------------------------------------------------------------
xs[, xmeth := xm[code]]
thr <- mean(range(xs$xmeth)); xs[, sex_meth_pred := fifelse(xmeth > thr, "f", "m")]
qc <- merge(ann[, .(code, sex)], xs, by = "code")
qc[, `:=`(expr_ok = sex_expr == sex, meth_ok = sex_meth_pred == sex)]
log("sex concordance: expression %d/%d, methylation %d/%d (threshold %.3f)", sum(qc$expr_ok), nrow(qc), sum(qc$meth_ok), nrow(qc), thr)
ann <- merge(ann, cf, by = "code"); setorder(ann, id)
fwrite(ann, file.path(TAB, "02_sample_annotation_linked.csv")); fwrite(qc, file.path(TAB, "02_sex_QC.csv"))
ea2 <- ea[cpg %in% rownames(beta)]
saveRDS(list(ann = ann, logcpm = logcpm[, ann$code], beta = beta[, ann$code], epic_ann = ea2), file.path(PRO, "GSE138747_PBMC_paired.rds"))
log("saved %s", file.path(PRO, "GSE138747_PBMC_paired.rds"))
