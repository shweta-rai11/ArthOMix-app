#!/usr/bin/env Rscript
# =============================================================================
# 03_dmp_sexstratified.R — sex-stratified differential methylation (RA vs
# Control), fit independently in females and in males (F n=492, M n=197; see
# script01 Table 2.X.1).
#
# Model: limma moderated t-test on M-values, adjusted for age, smoking
# status, and estimated cell-type composition (script02_celltype). Test
# statistics are bias/inflation-corrected per model with bacon before BH-FDR.
#
# REFS:
#   Design/lmFit/eBayes/topTable pattern: Maksimovic, Phipson & Oshlack 2016,
#     F1000Research 5:1281.
#   M-values for testing, beta-values for effect size: Du et al. 2010,
#     BMC Bioinformatics 11:587.
#   bacon inflation/bias correction: van Iterson, van Zwet & BIOS Consortium
#     2017, Genome Biology 18:19.
#   Gene annotation: ChAMPdata::probe.features (Morris et al. 2014
#     Bioinformatics 30:428-30; Tian et al. 2017 Bioinformatics 33:3982-4).
# Run after script02_celltype/02_celltype.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(bacon); library(ChAMPdata)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

## This stage's own output folders.
STAGE_DIR <- file.path(ROOT, "script03_dmp_sexstratified")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load ----------------------------------------------------------------
log("loading beta_raw.rds, pheno_celltype.rds, anno450k.rds, gene annotation")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
anno  <- readRDS(F$anno_rds)   # cpg, chr (autosomal only -- XY already dropped in script01)
stopifnot(identical(colnames(beta), pheno$gsm))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")  # script02_celltype output
stopifnot(all(celltypes %in% names(pheno)))

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- data.table(cpg = rownames(pf), gene = pf$gene)
gene_map[gene == "", gene := NA_character_]
gene_map <- gene_map[cpg %in% rownames(beta)]

## ---- 2. drop samples with unresolved smoking status --------------------------
# 2 of 689 samples carry an unresolved smoking-status value (Section 2.X.3 of
# script01's METHODS), encoded as the literal string "na" (verified by direct
# inspection of pheno_celltype.rds), not an R NA or an empty string. Excluded
# from the modelled dataset rather than given an invented "unknown" factor
# level, since a near-singleton category risks rank deficiency once further
# split by sex; the exclusion count is asserted against script01's logged
# Results ("two samples") to fail fast if this ever silently changes.
n0 <- nrow(pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
beta  <- beta[, pheno$gsm]
log(sprintf("dropped %d sample(s) with unresolved smoking status (%d -> %d)", n0 - nrow(pheno), n0, nrow(pheno)))
stopifnot(n0 - nrow(pheno) == 2)

pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, sex     := factor(sex,   levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]

## ---- 3. cell-type covariate set ----------------------------------------------
# 6 of the 7 estimated fractions (script02_celltype) are used as covariates;
# the 7th is dropped as an implicit reference category to avoid the
# collinearity inherent in a compositional variable set (Section 2.Y.6),
# chosen programmatically as the largest-mean fraction so the same choice
# applies identically to both sex-stratified models.
ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
ref_ct   <- names(which.max(ct_means))
adj_ct   <- setdiff(celltypes, ref_ct)
log(sprintf("cell-type covariates: %s used as implicit reference (mean fraction=%.3f); adjusting for: %s",
            ref_ct, ct_means[[ref_ct]], paste(adj_ct, collapse = ", ")))

## ---- 4. beta -> M-values ------------------------------------------------------
# M = log2(beta / (1 - beta)); undefined at exact 0/1, so beta is clipped a
# small epsilon away from the boundary first.
eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
rm(beta_c); gc()

## ---- 5. per-sex limma model + bacon correction --------------------------------
# APPROACH: model.matrix(~ group + age + smoking + <6 of 7 cell fractions>),
# fit independently within each sex stratum; moderated t-test via
# lmFit/eBayes (limma); bacon bias/inflation correction on the resulting
# t-statistics before BH-FDR (van Iterson et al. 2017).
run_stratum <- function(sex_lvl) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- M[, idx]
  Bs  <- beta[, idx]

  design <- model.matrix(as.formula(paste("~ group + age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
  coef_name <- "groupRA"
  stopifnot(coef_name %in% colnames(design))

  fit <- eBayes(lmFit(Ms, design))
  bc  <- bacon(teststatistics = fit$t[, coef_name])
  p_bacon <- as.numeric(bacon::pval(bc, corrected = TRUE))
  lambda  <- as.numeric(bacon::inflation(bc))[1]

  tt <- data.table(
    cpg     = rownames(Ms),
    logFC_M = fit$coefficients[, coef_name],
    dbeta   = rowMeans(Bs[, ph$group == "RA", drop = FALSE]) - rowMeans(Bs[, ph$group == "Control", drop = FALSE]),
    t       = fit$t[, coef_name],
    p_raw   = fit$p.value[, coef_name],
    p_bacon = p_bacon
  )
  tt[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
  setorder(tt, p_bacon)
  log(sprintf("%s stratum: n=%d | bacon inflation lambda=%.3f | FDR<0.05: %d CpGs",
              sex_lvl, length(idx), lambda, sum(tt$fdr_bacon < 0.05)))
  list(tt = tt, lambda = lambda)
}

log("fitting female-stratum model")
res_F <- run_stratum("F")
log("fitting male-stratum model")
res_M <- run_stratum("M")

## ---- 6. sex-specific gene panels ------------------------------------------------
# Each stratum's own bacon-corrected, genome-wide FDR<0.05 CpGs, mapped to
# their annotated gene, form that sex's panel directly.
build_panel <- function(tt, tag) {
  sig <- tt[fdr_bacon < 0.05]
  sig <- merge(sig, gene_map, by = "cpg", all.x = TRUE)
  sig[, direction := ifelse(dbeta > 0, "hyper", "hypo")]
  setorder(sig, p_bacon)
  log(sprintf("%s panel: %d significant CpGs (%d annotated genes)",
              tag, nrow(sig), uniqueN(sig$gene, na.rm = TRUE)))
  sig
}
panel_F <- build_panel(res_F$tt, "female")
panel_M <- build_panel(res_M$tt, "male")

## ---- 7. figures ------------------------------------------------------------
# Fixed canvas (FIG, config.R), no in-plot titles, per project convention
# (Section 2.X.5). Volcano plots label the gene symbol of every significant,
# gene-annotated CpG directly on the figure.
volcano <- function(tt, path) {
  d <- merge(tt, gene_map, by = "cpg", all.x = TRUE)
  png(path, FIG$w, FIG$h, res = FIG$res)
  sig <- d$fdr_bacon < 0.05
  plot(d$dbeta, -log10(d$p_bacon), pch = 16, cex = .4,
       col = ifelse(sig, alpha("firebrick", .7), alpha("grey40", .3)),
       xlab = expression(Delta * beta ~ "(RA - Control)"),
       ylab = expression(-log[10] ~ "(bacon-corrected p)"))
  if (any(sig)) {
    abline(h = -log10(max(d$p_bacon[sig])), lty = 2, col = "grey50")
    has_gene <- sig & !is.na(d$gene) & d$gene != ""
    text(d$dbeta[has_gene], -log10(d$p_bacon[has_gene]), labels = d$gene[has_gene], cex = .6, pos = 3)
  }
  legend("topright", c("FDR<0.05", "not significant"), col = c("firebrick", "grey40"), pch = 16, bty = "n", cex = .8)
  dev.off()
}
volcano(res_F$tt, file.path(DIR$fig, "volcano_female.png"))
volcano(res_M$tt, file.path(DIR$fig, "volcano_male.png"))

qq_lambda <- function(tt, lambda, path) {
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mfrow = c(1, 2))
  n <- nrow(tt); expct <- -log10(ppoints(n))
  obs_raw <- -log10(sort(tt$p_raw))
  plot(expct, obs_raw, pch = 16, cex = .3, col = alpha("steelblue", .5),
       xlab = expression(-log[10] ~ "expected"), ylab = expression(-log[10] ~ "observed (raw)"))
  abline(0, 1, col = "firebrick")
  obs_bacon <- -log10(sort(tt$p_bacon))
  plot(expct, obs_bacon, pch = 16, cex = .3, col = alpha("steelblue", .5),
       xlab = expression(-log[10] ~ "expected"), ylab = expression(-log[10] ~ "observed (bacon-corrected)"))
  abline(0, 1, col = "firebrick")
  mtext(sprintf("lambda (raw inflation estimate) = %.3f", lambda), side = 3, line = -1.5, outer = TRUE, cex = .8)
  dev.off()
}
qq_lambda(res_F$tt, res_F$lambda, file.path(DIR$fig, "qq_female.png"))
qq_lambda(res_M$tt, res_M$lambda, file.path(DIR$fig, "qq_male.png"))

manhattan <- function(tt, path) {
  mh <- merge(tt, anno, by = "cpg")
  mh[, chr_num := suppressWarnings(as.integer(gsub("chr", "", chr)))]
  mh <- mh[!is.na(chr_num)]
  setorder(mh, chr_num)
  mh[, idx := .I]
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mar = c(6, 4, 1, 1) + 0.1)
  cols <- ifelse(mh$chr_num %% 2 == 0, "steelblue", "grey40")
  plot(mh$idx, -log10(mh$p_bacon), pch = 16, cex = .3, col = alpha(cols, .5),
       xlab = "", ylab = expression(-log[10] ~ "(bacon-corrected p)"), xaxt = "n")
  ax <- mh[, .(mid = mean(idx)), by = chr_num]
  # las=2 (vertical labels): 22 autosome labels at horizontal orientation
  # overlap/obscure each other at readable size; vertical avoids this.
  axis(1, at = ax$mid, labels = ax$chr_num, cex.axis = .75, las = 2)
  mtext("Chromosome (autosomes)", side = 1, line = 4.5)
  abline(h = -log10(0.05 / nrow(mh)), lty = 2, col = "firebrick")
  dev.off()
}
manhattan(res_F$tt, file.path(DIR$fig, "manhattan_female.png"))
manhattan(res_M$tt, file.path(DIR$fig, "manhattan_male.png"))

## ---- 8. save ------------------------------------------------------------------
log("saving")
fwrite(res_F$tt, file.path(DIR$tab, "dmp_female_full.csv"))
fwrite(res_M$tt, file.path(DIR$tab, "dmp_male_full.csv"))
fwrite(panel_F,  file.path(DIR$tab, "gene_panel_female.csv"))
fwrite(panel_M,  file.path(DIR$tab, "gene_panel_male.csv"))
saveRDS(list(female = res_F$tt, male = res_M$tt), F$dmp_rds)
log(sprintf("DONE. female panel: %d CpGs | male panel: %d CpGs", nrow(panel_F), nrow(panel_M)))
