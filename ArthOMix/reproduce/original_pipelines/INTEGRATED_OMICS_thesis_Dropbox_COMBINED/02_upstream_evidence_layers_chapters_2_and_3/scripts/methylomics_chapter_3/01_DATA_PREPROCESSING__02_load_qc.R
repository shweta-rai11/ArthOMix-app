#!/usr/bin/env Rscript
# 02_load_qc.R — parse GSE42861 series matrix -> beta + pheno, QC, probe filter
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(ChAMP); library(matrixStats)
})
STAGE_DIR <- file.path(ROOT, "01_DATA_PREPROCESSING")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
setDTthreads(PARAM$cores)
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1],r[2],r[3], a*255, maxColorValue=255) }

## ---- 1. phenotype from header ---------------------------------------------
log("reading header for phenotype")
con <- gzfile(F$series_gz, "rt"); hdr <- readLines(con, n = 70); close(con)
splitq <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]])
gsm  <- splitq(grep("^!Sample_geo_accession", hdr, value = TRUE))[-1]
charL <- grep("^!Sample_characteristics_ch1", hdr, value = TRUE)
getchar <- function(key) {
  for (cl in charL) {
    v <- splitq(cl)[-1]
    if (any(grepl(paste0("^", key), v, ignore.case = TRUE)))
      return(trimws(sub(paste0("^", key, ":?\\s*"), "", v, ignore.case = TRUE)))
  }
  rep(NA_character_, length(gsm))
}
pheno <- data.table(
  gsm     = gsm,
  disease = getchar("disease state"),
  subject = getchar("subject"),
  age     = suppressWarnings(as.numeric(getchar("age"))),
  sex     = toupper(substr(getchar("gender"), 1, 1)),
  smoking = getchar("smoking status")
)
pheno[, group := ifelse(grepl("rheumatoid", disease, ignore.case = TRUE), "RA", "Control")]
stopifnot(all(pheno$sex %in% c("M", "F")))
log(sprintf("pheno: %d samples | RA=%d Control=%d | F=%d M=%d",
    nrow(pheno), sum(pheno$group=="RA"), sum(pheno$group=="Control"),
    sum(pheno$sex=="F"), sum(pheno$sex=="M")))
print(pheno[, .N, by = .(group, sex)][order(group, sex)])

## ---- 2. beta matrix -------------------------------------------------------
log("fread beta matrix (large)")
dt <- fread(cmd = paste0("gzcat '", F$series_gz, "'"),
            skip = "\"ID_REF\"", header = TRUE, fill = TRUE,
            na.strings = c("NA","null",""), showProgress = FALSE)
dt <- dt[!startsWith(get(names(dt)[1]), "!")]
setnames(dt, 1, "cpg")
log(sprintf("raw matrix: %d probes x %d samples", nrow(dt), ncol(dt) - 1L))
stopifnot(identical(colnames(dt)[-1], pheno$gsm))       # column order must match

cpg <- dt$cpg
beta <- as.matrix(dt[, -1]); rownames(beta) <- cpg
stopifnot(is.numeric(beta))
rm(dt); gc()

## ---- 3. sample QC ---------------------------------------------------------
log("sample QC")
na_per_sample <- colSums(is.na(beta))
na_per_probe <- rowSums(is.na(beta))
complete_enough <- rownames(beta)[na_per_probe <= 0.05 * ncol(beta)]
rv   <- matrixStats::rowVars(beta[complete_enough, ], na.rm = TRUE)
topv <- complete_enough[head(order(rv, decreasing = TRUE), 20000)]
bt   <- beta[topv, ]; bt[is.na(bt)] <- rowMeans(bt, na.rm = TRUE)[row(bt)[is.na(bt)]]
pc   <- prcomp(t(bt), scale. = FALSE)
pcd  <- data.table(gsm = pheno$gsm, group = pheno$group, sex = pheno$sex,
                   PC1 = pc$x[,1], PC2 = pc$x[,2], na = na_per_sample)
pve <- data.table(pc = seq_along(pc$sdev), pct_var = 100 * pc$sdev^2 / sum(pc$sdev^2))
fwrite(pve[1:10], file.path(DIR$proc, "qc_pca_variance_explained.csv"))
# outlier: >5 MAD on PC1 or PC2
mad_out <- function(x) abs(x - median(x)) > 5 * mad(x)
pcd[, outlier := mad_out(PC1) | mad_out(PC2), by = sex]   # within-sex (PC1 is sex)
log(sprintf("PCA outliers (>5 MAD): %d", sum(pcd$outlier)))

anno_full <- readRDS(F$anno_full_rds)
yprobes <- anno_full[chr == "chrY", cpg]; yprobes <- intersect(yprobes, rownames(beta))
ymean <- colMeans(beta[yprobes, , drop = FALSE], na.rm = TRUE)
pcd[, chrY_mean := ymean]
pcd[, sex_pred := ifelse(chrY_mean > median(chrY_mean), "M", "F")]
km <- kmeans(ymean, centers = 2, nstart = 25)  # nstart>1: avoid a bad single random init
hi <- which.max(tapply(ymean, km$cluster, mean))
pcd[, sex_km_cluster := ifelse(km$cluster == hi, "hi", "lo")]
clust_sex_tab <- table(pcd$sex_km_cluster, pcd$sex)
hi_sex <- names(which.max(clust_sex_tab["hi", ]))
lo_sex <- setdiff(c("M", "F"), hi_sex)
pcd[, sex_km := ifelse(sex_km_cluster == "hi", hi_sex, lo_sex)]
pcd[, sex_mismatch := sex_km != sex]
sex_tab <- pcd[, .N, by = .(sex, sex_km)]
log("reported sex vs chrY kmeans-inferred sex:"); print(sex_tab)
log(sprintf("chrY-based sex mismatches flagged: %d", sum(pcd$sex_mismatch)))
pheno <- merge(pheno, pcd[, .(gsm, PC1, PC2, na, outlier, chrY_mean, sex_mismatch)],
               by = "gsm", sort = FALSE)
stopifnot(is.logical(pheno$outlier), nrow(pheno) == length(gsm))

png(file.path(DIR$fig, "qc_pca.png"), FIG$w, FIG$h, res = FIG$res)
par(mfrow = c(1,2))
sPC1 <- sort(pcd$PC1); gap_i <- which.max(diff(sPC1))
gap_x <- sPC1[gap_i] + diff(range(pcd$PC1)) * 0.02   # small margin past the left cluster's max PC1
gap_y <- max(pcd$PC2) - diff(range(pcd$PC2)) * 0.03
y_lim <- range(c(pcd$PC2, -10, 10))
plot(pcd$PC1, pcd$PC2, col = ifelse(pcd$group=="RA","firebrick","steelblue"),
     pch = ifelse(pcd$outlier, 4, 16), xlab="PC1", ylab="PC2", ylim=y_lim, yaxt="n")
axis(2, at=seq(-10,10,5))
legend(gap_x, gap_y, c("RA","Control","outlier"), col=c("firebrick","steelblue","black"),
       pch=c(16,16,4), bty="n", cex=.8, xjust=0, yjust=1)
plot(pcd$PC1, pcd$PC2, col = ifelse(pcd$sex=="F","violetred","darkgreen"),
     pch = ifelse(pcd$outlier, 4, 16), xlab="PC1", ylab="PC2", ylim=y_lim, yaxt="n")
axis(2, at=seq(-10,10,5))
legend(gap_x, gap_y, c("F","M","outlier"), col=c("violetred","darkgreen","black"),
       pch=c(16,16,4), bty="n", cex=.8, xjust=0, yjust=1)
dev.off()

bw_common <- bw.nrd0(beta[sample(length(beta), min(2e6, length(beta)))])
rng <- range(beta, na.rm = TRUE); pad <- 3 * bw_common
grid <- seq(rng[1] - pad, rng[2] + pad, length.out = 512)
dens_mat <- apply(beta, 2, function(x) { x <- x[!is.na(x)]
  density(x, bw = bw_common, from = grid[1], to = grid[length(grid)], n = length(grid))$y })
colnames(dens_mat) <- colnames(beta)
saveRDS(list(grid = grid, dens = dens_mat, bw = bw_common,
             n_probes = nrow(beta), n_samples = ncol(beta)), F$qc_density_rds)
rm(bt, pc, dens_mat); gc()

## ---- 4. probe filtering ---------------------------------------------------
log("probe filtering (Zhou MASK_general + multi-hit + SNP-hit + XY + cg-only)")
data("hm450.manifest.hg19", package = "ChAMPdata", envir = environment())
data("multi.hit",           package = "ChAMPdata", envir = environment())
data("probe.features",      package = "ChAMPdata", envir = environment())

manifest <- get("hm450.manifest.hg19")
if (is.data.frame(manifest)) {
  mask_general <- rownames(manifest)[which(manifest$MASK_general)]
} else {                                   # GRanges fallback
  mask_general <- names(manifest)[which(GenomicRanges::mcols(manifest)$MASK_general)]
}
multihit <- get("multi.hit")
multihit <- if (is.data.frame(multihit)) as.character(multihit$TargetID) else as.character(multihit)
pf <- get("probe.features")
xy <- rownames(pf)[pf$CHR %in% c("X","Y")]

keep <- rownames(beta)
n0 <- length(keep)
keep <- keep[startsWith(keep, "cg")];             log(sprintf("after cg-only: %d (-%d)", length(keep), n0-length(keep)))
n1<-length(keep); keep <- setdiff(keep, mask_general); log(sprintf("after MASK_general: %d (-%d)", length(keep), n1-length(keep)))
n2<-length(keep); keep <- setdiff(keep, multihit);     log(sprintf("after multi-hit: %d (-%d)", length(keep), n2-length(keep)))
n3<-length(keep); keep <- setdiff(keep, xy);           log(sprintf("after XY drop: %d (-%d)", length(keep), n3-length(keep)))

# drop probes with excessive NA (>5% of samples)
na_probe <- rowSums(is.na(beta[keep, , drop = FALSE]))
keep <- keep[na_probe <= 0.05 * ncol(beta)]
log(sprintf("after NA<=5%%: %d probes retained", length(keep)))

beta <- beta[keep, ]
# impute remaining sparse NAs by probe (row) mean
if (anyNA(beta)) {
  rm_ <- rowMeans(beta, na.rm = TRUE)
  idx <- which(is.na(beta), arr.ind = TRUE)
  beta[idx] <- rm_[idx[,1]]
  log(sprintf("imputed %d residual NA cells", nrow(idx)))
}

anno <- anno_full[cpg %in% keep]
setkey(anno, cpg); anno <- anno[keep]

## ---- 5. save --------------------------------------------------------------
log("saving")
saveRDS(beta,  F$beta_rds)
saveRDS(pheno, F$pheno_rds)
saveRDS(anno,  F$anno_rds)
fwrite(pheno,  file.path(DIR$tab, "sample_metadata_qc.csv"))
fwrite(pcd,    file.path(DIR$tab, "qc_pca_sexcheck.csv"))
log(sprintf("DONE. final beta: %d probes x %d samples", nrow(beta), ncol(beta)))
