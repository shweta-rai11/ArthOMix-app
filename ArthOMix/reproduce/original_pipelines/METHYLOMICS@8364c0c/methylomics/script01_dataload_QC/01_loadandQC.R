#!/usr/bin/env Rscript
# =============================================================================
# 01_loadandQC.R — parse GSE42861 series matrix -> beta + pheno, QC, probe filter
# Memory-conscious (16 GB machine): fread once, filter probes, drop copies, gc.
# Run 00_setup_env.R first (installs packages, downloads data, builds
# anno450k_full.rds).
#
# QC:
#   * sample NA burden
#   * per-group beta density (figure)
#   * PCA on top-variable probes -> outlier flag
#   * reported-sex consistency vs chrY methylation
# Probe filtering (ChAMP/Zhou standard):
#   * keep 'cg' probes only (drop ch. / rs.)
#   * drop Zhou MASK_general (cross-reactive + SNP + mapping issues)
#   * drop multi-hit and SNP-hit probes
#   * drop chrX / chrY (avoid sex confounding in pooled analyses)
# Outputs: beta_raw.rds, pheno.rds, anno450k.rds, figures/qc_*.png
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(ChAMP); library(matrixStats)
})
## This stage's own output folders (figures/tables live inside
## script01_dataload_QC/, not in a project-wide shared folder).
STAGE_DIR <- file.path(ROOT, "script01_dataload_QC")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
setDTthreads(PARAM$cores)
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1],r[2],r[3], a*255, maxColorValue=255) }

## ---- 1. phenotype from header ---------------------------------------------
# APPROACH: parse the GEO series-matrix header for RA/Control status, sex, age,
# smoking. Source dataset = GSE42861 (Illumina 450K whole-blood EWAS in RA).
# REF: Liu Y et al. Epigenome-wide association data implicate DNA methylation as
#      an intermediary of genetic risk in RA. Nat Biotechnol 2013;31:142-7.
#      PMID:23334450 (GEO accession GSE42861).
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
# hard requirement: the chrY sex-check below (Section 3) assumes sex is only
# ever "M" or "F". Fail fast here rather than let that logic silently
# mis-assign sex_km for every sample if an unexpected code or NA slips through.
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
dt <- dt[!startsWith(get(names(dt)[1]), "!")]           # drop trailing GEO tag rows (col1 starts with "!", e.g. series_matrix_table_end)
setnames(dt, 1, "cpg")
log(sprintf("raw matrix: %d probes x %d samples", nrow(dt), ncol(dt) - 1L))
stopifnot(identical(colnames(dt)[-1], pheno$gsm))       # column order must match

cpg <- dt$cpg
beta <- as.matrix(dt[, -1]); rownames(beta) <- cpg
# fread should have typed every value column as numeric; if any column had an
# unexpected non-numeric value, as.matrix() on a data.table silently coerces
# the WHOLE matrix to character instead of throwing. Fail loudly here instead.
stopifnot(is.numeric(beta))
rm(dt); gc()

## ---- 3. sample QC ---------------------------------------------------------
# APPROACH: PCA on top-variable probes; flag arrays >5 MAD from the median on
# PC1/PC2 (robust outlier rule), within sex; confirm reported sex from chrY signal.
# REF: robust median-absolute-deviation outlier rule: Leys C et al. J Exp Soc
#      Psychol 2013;49:764-6. Methylation-array QC/PCA practice: Teschendorff AE,
#      Relton CL. Nat Rev Genet 2018;19:129-47. PMID:29129922.
log("sample QC")
na_per_sample <- colSums(is.na(beta))
# top-variable probes for PCA / density (memory light). Rank variance only
# among probes that are reasonably complete (<=5% missing, same threshold
# used in the probe-filtering step below) so the ranking isn't driven by
# probes whose apparent high variance is an artefact of very few non-missing
# observations rather than genuine biological variability.
na_per_probe <- rowSums(is.na(beta))
complete_enough <- rownames(beta)[na_per_probe <= 0.05 * ncol(beta)]
rv   <- matrixStats::rowVars(beta[complete_enough, ], na.rm = TRUE)
topv <- complete_enough[head(order(rv, decreasing = TRUE), 20000)]
bt   <- beta[topv, ]; bt[is.na(bt)] <- rowMeans(bt, na.rm = TRUE)[row(bt)[is.na(bt)]]
pc   <- prcomp(t(bt), scale. = FALSE)
pcd  <- data.table(gsm = pheno$gsm, group = pheno$group, sex = pheno$sex,
                   PC1 = pc$x[,1], PC2 = pc$x[,2], na = na_per_sample)
# outlier: >5 MAD on PC1 or PC2
mad_out <- function(x) abs(x - median(x)) > 5 * mad(x)
pcd[, outlier := mad_out(PC1) | mad_out(PC2), by = sex]   # within-sex (PC1 is sex)
log(sprintf("PCA outliers (>5 MAD): %d", sum(pcd$outlier)))

# sex check via chrY methylation; direction (M vs F higher) is NOT assumed a
# priori (it can vary by dataset/platform) and is instead resolved empirically
# below by matching each kmeans cluster to whichever reported sex it agrees
# with most often.
anno_full <- readRDS(F$anno_full_rds)
yprobes <- anno_full[chr == "chrY", cpg]; yprobes <- intersect(yprobes, rownames(beta))
ymean <- colMeans(beta[yprobes, , drop = FALSE], na.rm = TRUE)
pcd[, chrY_mean := ymean]
pcd[, sex_pred := ifelse(chrY_mean > median(chrY_mean), "M", "F")]
km <- kmeans(ymean, centers = 2, nstart = 25)  # nstart>1: avoid a bad single random init
hi <- which.max(tapply(ymean, km$cluster, mean))
pcd[, sex_km_cluster := ifelse(km$cluster == hi, "hi", "lo")]
# resolve hi/lo cluster -> M/F by majority concordance with reported sex, then
# flag any sample whose chrY-based call disagrees with its reported sex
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
# fail fast (not 60 lines later at which(pheno$outlier)) if this script is
# re-sourced into a session with a stale pre-merge pheno left over
stopifnot(is.logical(pheno$outlier), nrow(pheno) == length(gsm))

# QC figures -- fixed canvas (FIG, from config.R) for every figure in the
# project; no in-plot title (caption is written separately, not by this
# script).
png(file.path(DIR$fig, "qc_pca.png"), FIG$w, FIG$h, res = FIG$res)
par(mfrow = c(1,2))
# PC1 separates the cohort into two clusters (sex, see Section 2.X.5) with an
# empty gap between them; the legend is anchored just right of the left
# cluster's true edge (xjust=0, i.e. left-justified from that point) rather
# than centred on the gap's midpoint, because the legend box's rendered width
# depends on the device/panel size (narrower per-panel width here, at fixed
# text cex, than a single-panel plot of the same pixel dimensions) -- a
# centred placement was verified to push the box's left edge back into the
# left cluster. Left-anchoring makes placement independent of that box width.
sPC1 <- sort(pcd$PC1); gap_i <- which.max(diff(sPC1))
gap_x <- sPC1[gap_i] + diff(range(pcd$PC1)) * 0.02   # small margin past the left cluster's max PC1
gap_y <- max(pcd$PC2) - diff(range(pcd$PC2)) * 0.03
# PC2 axis: fixed -10/-5/0/5/10 ticks on both panels (same pcd$PC2 in each,
# so this also keeps the two panels visually consistent with each other).
# ylim is the union of that range with the actual PC2 range so no sample
# (including any beyond +-10) is ever clipped from the plot.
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

# Beta density QC plot -- per-sample curves overlaid and coloured by group is
# the field-standard presentation for this check (cf. minfi::densityPlot()).
# Two additions on top of that standard format, both derived from this
# script's own QC results rather than decorative: (1) all per-sample curves
# share one bandwidth, so visual differences in curve shape reflect the data
# and not per-sample automatic bandwidth choice; (2) the bold group-mean
# curves and the dashed highlighting of the samples already flagged as PCA
# outliers (Section 2.X.5) let this plot be read directly against the PCA
# figure above, rather than as an unrelated diagnostic.
png(file.path(DIR$fig, "qc_beta_density.png"), FIG$w, FIG$h, res = FIG$res)
bw_common <- bw.nrd0(as.vector(bt))
rng <- range(bt); pad <- 3 * bw_common
grid <- seq(rng[1] - pad, rng[2] + pad, length.out = 512)
dens_mat <- apply(bt, 2, function(x) density(x, bw = bw_common, from = grid[1], to = grid[length(grid)], n = length(grid))$y)
grp <- pheno$group

plot(grid, dens_mat[,1], type="n", xlab="Beta", ylab="Density", xlim=c(0,1), ylim=c(0,4))
samp_idx <- sample(ncol(bt), min(150, ncol(bt)))  # subsample up to 150 profiles for plot legibility; not all samples are drawn
for (j in samp_idx)
  lines(grid, dens_mat[,j], col=alpha(ifelse(grp[j]=="RA","firebrick","steelblue"),.15))

outlier_idx <- which(pheno$outlier)
for (j in outlier_idx)
  lines(grid, dens_mat[,j], col="black", lty=2, lwd=1)

lines(grid, rowMeans(dens_mat[, grp=="RA"]),      col="firebrick",  lwd=2.5)
lines(grid, rowMeans(dens_mat[, grp=="Control"]), col="steelblue", lwd=2.5)

legend("topright", c("RA sample","Control sample","RA mean","Control mean","PCA outlier"),
       col=c(alpha("firebrick",.5), alpha("steelblue",.5), "firebrick", "steelblue", "black"),
       lty=c(1,1,1,1,2), lwd=c(1,1,2.5,2.5,1), bty="n", cex=.8)
dev.off()
rm(bt, pc, dens_mat); gc()

## ---- 4. probe filtering ---------------------------------------------------
# APPROACH (ChAMP-style Infinium probe QC): keep cg-probes only; drop Zhou
# MASK_general (cross-reactive + SNP + mapping-artefact), multi-mapping probes,
# and chrX/chrY (avoid sex confounding in pooled analyses); drop probes >5% NA.
# REF: Zhou W, Laird PW, Shen H. Nucleic Acids Res 2017;45:e22. PMID:27924034
#      (MASK_general). Cross-reactive/polymorphic probes: Chen YA et al.
#      Epigenetics 2013;8:203-9. PMID:23314698. Pipeline/resources: Tian Y et al.
#      ChAMP. Bioinformatics 2017;33:3982-4. PMID:28961746; Morris TJ et al.
#      Bioinformatics 2014;30:428-30. PMID:24336642.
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
multihit <- get("multi.hit"); multihit <- if (is.data.frame(multihit)) rownames(multihit) else multihit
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
