#!/usr/bin/env Rscript
# =============================================================================
# 03_dmp_sva_sexstratified.R — sex-stratified differential methylation (RA vs
# Control), fit independently in females and in males, with surrogate
# variables (SVA) added per model to absorb latent, unmeasured technical/
# biological structure that script03_dmp_sexstratified found was leaving
# both stratified models severely miscalibrated even after bacon correction
# (female bacon lambda=2.285, classical genomic-control lambda=12.1; male
# bacon lambda=1.189, classical lambda=4.1; see
# script03_dmp_sexstratified/METHODS_dmp_sexstratified.md, Section 2.Z.5).
#
# A direct SVA diagnostic on that same data confirmed 83 surrogate variables
# in the female stratum and 40 in the male stratum; adding them as covariates
# reduced female bacon lambda to 1.200 (recovering genome-wide-significant
# CpGs) and brought the male nominal-p seed rate to ~5%, the value expected
# under a properly calibrated null. This script is the SVA-corrected,
# properly calibrated version of the sex-stratified analysis, run as a
# separate, self-contained stage rather than in place of
# script03_dmp_sexstratified, so that the original (uncorrected) attempt and
# its diagnosis remain on record as a distinct, reproducible stage.
#
# Model: limma moderated t-test on M-values, adjusted for age, smoking
# status, estimated cell-type composition (script02_celltype), and
# per-stratum surrogate variables (sva). Test statistics are further
# bias/inflation-corrected with bacon before BH-FDR.
#
# REFS:
#   Design/lmFit/eBayes/topTable pattern: Maksimovic, Phipson & Oshlack 2016,
#     F1000Research 5:1281.
#   M-values for testing, beta-values for effect size: Du et al. 2010,
#     BMC Bioinformatics 11:587.
#   bacon inflation/bias correction: van Iterson, van Zwet & BIOS Consortium
#     2017, Genome Biology 18:19.
#   Surrogate variable analysis: Leek & Storey 2007, PLoS Genetics 3(9):e161.
#   Gene annotation: ChAMPdata::probe.features (Morris et al. 2014
#     Bioinformatics 30:428-30; Tian et al. 2017 Bioinformatics 33:3982-4).
# Run after script03_dmp_sexstratified/03_dmp_sexstratified.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(bacon); library(ChAMPdata); library(sva); library(matrixStats)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

## This stage's own output folders.
STAGE_DIR <- file.path(ROOT, "script03_dmp_sva_sexstratified")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load ----------------------------------------------------------------
log("loading beta_raw.rds, pheno_celltype.rds, anno450k.rds, gene annotation")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
anno  <- readRDS(F$anno_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
stopifnot(all(celltypes %in% names(pheno)))

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- data.table(cpg = rownames(pf), gene = pf$gene)
gene_map[gene == "", gene := NA_character_]
gene_map <- gene_map[cpg %in% rownames(beta)]

## ---- 2. drop samples with unresolved smoking status --------------------------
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
ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
ref_ct   <- names(which.max(ct_means))
adj_ct   <- setdiff(celltypes, ref_ct)
log(sprintf("cell-type covariates: %s used as implicit reference (mean fraction=%.3f); adjusting for: %s",
            ref_ct, ct_means[[ref_ct]], paste(adj_ct, collapse = ", ")))

## ---- 4. beta -> M-values ------------------------------------------------------
eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
rm(beta_c); gc()

## ---- 5. surrogate variable estimation + per-sex model + bacon correction -----
# APPROACH: within each sex stratum, estimate surrogate variables via
# sva::sva() (Leek & Storey 2007), contrasting a full model (~ group + age +
# smoking + cell-type covariates) against the same model without `group`, so
# that variation associated with the RA/Control contrast itself is protected
# from being absorbed into the surrogate variables. SVA is run on the 20,000
# most variable probes within the stratum for tractability, the same
# top-variable-probe convention already used for QC PCA in script01 (Section
# 2.X.5), using the "irw" (iteratively reweighted) method with 5 refinement
# iterations (sva defaults). The estimated surrogate variables are added as
# extra covariates to the full model fitted genome-wide via
# limma::lmFit()/eBayes(); the resulting moderated t-statistic for `group` is
# bacon-corrected before BH-FDR, exactly as in script03_dmp_sexstratified.
run_stratum <- function(sex_lvl) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- M[, idx]
  Bs  <- beta[, idx]

  full_form <- as.formula(paste("~ group + age + smoking +", paste(adj_ct, collapse = " + ")))
  null_form <- as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + ")))
  mod  <- model.matrix(full_form, data = ph)
  mod0 <- model.matrix(null_form, data = ph)

  rv   <- matrixStats::rowVars(Ms)
  topv <- order(rv, decreasing = TRUE)[1:20000]
  log(sprintf("%s: estimating surrogate variables (sva, top 20000 variable probes)", sex_lvl))
  sv_obj <- sva::sva(Ms[topv, ], mod = mod, mod0 = mod0, method = "irw", B = 5)
  log(sprintf("%s: sva estimated %d surrogate variables", sex_lvl, sv_obj$n.sv))

  design <- mod
  if (sv_obj$n.sv > 0) {
    sv_df <- as.data.frame(sv_obj$sv)
    colnames(sv_df) <- paste0("SV", seq_len(ncol(sv_df)))
    design <- cbind(mod, sv_df)
  }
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
  log(sprintf("%s stratum: n=%d | %d SVs | bacon inflation lambda=%.3f | FDR<0.05: %d CpGs",
              sex_lvl, length(idx), sv_obj$n.sv, lambda, sum(tt$fdr_bacon < 0.05)))

  ## Covariate/SVA-adjusted residuals, for downstream co-methylation network
  ## analysis (WGCNA). Residualized against the NULL model only (age +
  ## smoking + cell-type covariates + surrogate variables) -- deliberately
  ## NOT including `group` -- so that RA-associated variation is preserved in
  ## the residuals rather than removed. Regressing out the full model
  ## (including `group`) would silently guarantee every downstream
  ## co-methylation module comes back uncorrelated with RA status, defeating
  ## the purpose of that later module-trait correlation step. Restricted to
  ## the same 20,000 top-variable (by raw M-value variance) probes already
  ## selected above for SVA, both for tractability and so the same probe set
  ## underlies both the surrogate-variable estimate and the residuals derived
  ## from it.
  mod0_sv <- mod0
  if (sv_obj$n.sv > 0) mod0_sv <- cbind(mod0, sv_df)
  fit0  <- lmFit(Ms[topv, ], mod0_sv)
  resid <- Ms[topv, ] - fit0$coefficients %*% t(mod0_sv)
  log(sprintf("%s: computed null-model residuals for %d top-variable probes (WGCNA input)", sex_lvl, nrow(resid)))

  list(tt = tt, lambda = lambda, n_sv = sv_obj$n.sv, resid = resid)
}

log("fitting female-stratum model")
res_F <- run_stratum("F")
log("fitting male-stratum model")
res_M <- run_stratum("M")

## ---- 6. sex-specific gene panels ------------------------------------------------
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

## ---- 6b. male suggestive panel (nominal, NOT genome-wide significant) -----------
# The male stratum retains 0 CpGs at genome-wide bacon-corrected FDR<0.05
# even after SVA correction, and the male model is now well-calibrated
# (nominal p<0.05 seed rate ~5.6%, matching the null expectation -- Section
# 2.AA.6), so this null is attributed to limited power at n=196 rather than
# residual inflation. To still provide male candidates, a separate,
# independent, genome-wide EXPLORATORY panel is built at a nominal
# (uncorrected-for-genome-wide-testing) bacon-corrected p<1e-4 threshold.
# This is deliberately NOT presented as significant: it is a
# hypothesis-generating candidate list only, clearly distinguished from
# panel_F/panel_M's genome-wide FDR<0.05 standard, and is reported alongside
# an explicit multiple-testing caveat (Section 2.AA.6).
suggestive_thr <- 1e-4
panel_M_suggestive <- res_M$tt[p_bacon < suggestive_thr]
panel_M_suggestive <- merge(panel_M_suggestive, gene_map, by = "cpg", all.x = TRUE)
panel_M_suggestive[, direction := ifelse(dbeta > 0, "hyper", "hypo")]
setorder(panel_M_suggestive, p_bacon)
log(sprintf("male SUGGESTIVE panel (nominal p_bacon<%.0e, not genome-wide significant): %d CpGs (%d annotated genes)",
            suggestive_thr, nrow(panel_M_suggestive), uniqueN(panel_M_suggestive$gene, na.rm = TRUE)))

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
fwrite(panel_M_suggestive, file.path(DIR$tab, "gene_panel_male_suggestive.csv"))
saveRDS(list(female = res_F$tt, male = res_M$tt, n_sv_female = res_F$n_sv, n_sv_male = res_M$n_sv), F$dmp_sva_rds)
saveRDS(res_F$resid, F$resid_female_rds)
saveRDS(res_M$resid, F$resid_male_rds)
log(sprintf("saved null-model residuals for WGCNA: female %d x %d, male %d x %d",
            nrow(res_F$resid), ncol(res_F$resid), nrow(res_M$resid), ncol(res_M$resid)))
log(sprintf("DONE. female panel: %d CpGs | male panel: %d CpGs", nrow(panel_F), nrow(panel_M)))
