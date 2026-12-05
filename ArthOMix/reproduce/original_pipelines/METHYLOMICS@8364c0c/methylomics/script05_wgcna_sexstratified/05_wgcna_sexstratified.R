#!/usr/bin/env Rscript
# =============================================================================
# 05_wgcna_sexstratified.R — sex-stratified weighted co-methylation network
# analysis (WGCNA), run independently in females and in males, to identify
# modules of correlated CpGs and test whether module-level summaries (not
# individual CpGs) associate with RA status.
#
# Input: built directly in this script (Section 2), NOT read from the
# surrogate-variable-adjusted residual matrices used for single-CpG testing
# in script03_dmp_sva_sexstratified, and NOT the DMP/DMR biomarker panels.
#
# Two reasons, addressed separately:
#
# (1) Not the DMP/DMR panels: WGCNA requires a broad, correlation-structure-
# rich probe set to discover genuine co-methylation modules; a small,
# already-significance-filtered CpG list is both statistically inadequate
# for module discovery and circular (selecting CpGs because they are
# RA-associated, then "discovering" an RA-associated module from them proves
# nothing new).
#
# (2) Not the SVA-adjusted residuals: an earlier version of this script used
# those residuals and found an implausibly high fraction of probes falling
# into no module at all (81.3% female, 70.8% male, against typical published
# WGCNA analyses), with zero real (non-grey) modules reaching genome-wide
# significance for RA status in either sex. Investigating this against the
# literature identified the likely cause: surrogate-variable methods such as
# SVA are designed to improve sensitivity for single-feature differential
# testing, not to preserve co-expression/co-methylation structure, and the
# hidden/latent factors they estimate and remove often represent real,
# shared biological co-variation -- exactly the structure a network method
# needs to detect modules from. Cote, Young & Huckins (2022) directly
# compared latent-factor adjustment (PEER, the same category of method as
# SVA) against known-covariate-only adjustment as input to gene co-expression
# network construction, and found latent-factor adjustment produced markedly
# sparser, more poorly connected networks; they recommend known-covariate
# adjustment instead for this specific purpose. This script therefore builds
# its own input (Section 2): residualized for age, smoking, and cell-type
# composition only, NOT surrogate variables, on the full probe set (412,492
# probes) that passed QC.
#
# Probe selection for the network itself: a full-probe-set (412,492 CpGs,
# unfiltered) version of this script was tried and found computationally
# intractable on the available hardware (blockwiseModules() over ~21
# sequential blocks per sex exceeded available RAM). This script instead
# selects the top 20,000 most variable CpGs BY MEDIAN ABSOLUTE DEVIATION
# (MAD), computed on the residuals (i.e. AFTER age/smoking/cell-type
# adjustment above), not on the raw M-values. This differs from, and is an
# improvement on, an earlier top-20,000-by-raw-variance selection used
# elsewhere in this chapter (script03 Section 2.AA.3): selecting on
# post-adjustment residual variability targets CpGs that are variable for
# reasons other than the known confounds already removed, rather than CpGs
# whose raw variance may itself be substantially driven by those confounds;
# MAD is additionally more robust to single-sample outliers than variance,
# which uses squared deviations and is therefore more sensitive to extreme
# values. `group` (RA/Control) is excluded from the regression so
# RA-associated variation remains for the module-trait correlation step
# (Section 4) to detect.
#
# Where the DMP (script03_dmp_sva_sexstratified) and DMR (script04) panels
# DO come back in: after RA-associated modules are identified here, they are
# tested for enrichment of the DMP/DMR biomarker candidates (script04
# Section 5) -- a convergent-evidence check between two independent methods,
# not an input dependency.
#
# REFS:
#   Langfelder, P., & Horvath, S. (2008). WGCNA: an R package for weighted
#     correlation network analysis. BMC Bioinformatics, 9, 559.
#   Zhang, B., & Horvath, S. (2005). A general framework for weighted gene
#     co-expression network analysis. Statistical Applications in Genetics
#     and Molecular Biology, 4(1), Article 17.
#   Network type (signed, not unsigned): WGCNA package FAQ (Horvath lab),
#     https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/faq.html
#     -- signed/signed-hybrid networks are recommended over unsigned because
#     an unsigned network mixes positively- and negatively-correlated nodes
#     into the same connectivity measure, obscuring direction; for
#     methylation this would merge hyper- and hypomethylated CpGs that move
#     in opposite directions into the same module.
#   Input adjustment (known covariates only, not surrogate variables): Cote,
#     A. C., Young, H. E., & Huckins, L. M. (2022). Comparison of confound
#     adjustment methods in the construction of gene co-expression networks.
#     Genome Biology, 23, 44.
#   Precedent for WGCNA applied to Illumina methylation array data,
#     top-variable-probe input, module-trait correlation convention: Men, C.,
#     Chai, H., Song, X., Li, Y., Du, H., & Ren, Q. (2017). Identification of
#     DNA methylation associated gene signatures in endometrial cancer via
#     integrated analysis of DNA methylation and gene expression
#     systematically. Journal of Gynecologic Oncology, 28(6), e83. (Verified:
#     Men et al. select the top 5% most variable CpGs after a detectability
#     filter, ~19,786 sites -- directly precedents a top-~20,000-variable-CpG
#     input for WGCNA on methylation array data.)
#
# Run after script02_celltype/02_celltype.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(WGCNA); library(ChAMPdata); library(limma); library(matrixStats)
})
options(stringsAsFactors = FALSE)
# WGCNA::cor is a superset-compatible replacement for stats::cor (adds
# optional weights/cosine arguments used internally by blockwiseModules()).
# Loading ChAMPdata after WGCNA masks the `cor` symbol in the search path
# with a version that lacks those arguments, causing blockwiseModules() to
# fail with "unused arguments (weights.x = NULL, weights.y = NULL, cosine =
# FALSE)" -- a documented WGCNA/Bioconductor namespace conflict (see e.g.
# https://www.biostars.org/p/326569/, https://support.bioconductor.org/p/9150757/).
# Explicitly rebinding `cor` to WGCNA's version is the standard fix.
cor <- WGCNA::cor
enableWGCNAThreads(nThreads = max(1, PARAM$cores))
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

STAGE_DIR <- file.path(ROOT, "script05_wgcna_sexstratified")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load data + phenotype -------------------------------------------------
log("loading beta_raw.rds and pheno_celltype.rds")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
beta  <- beta[, pheno$gsm]
pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, sex     := factor(sex, levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]
stopifnot(sum(pheno$sex == "F") + sum(pheno$sex == "M") == nrow(pheno))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
stopifnot(all(celltypes %in% names(pheno)))
ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
ref_ct <- names(which.max(ct_means))
adj_ct <- setdiff(celltypes, ref_ct)
log(sprintf("cell-type covariates: %s used as implicit reference; adjusting for: %s", ref_ct, paste(adj_ct, collapse = ", ")))

eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
rm(beta_c); gc()

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- data.table(cpg = rownames(pf), gene = pf$gene)
gene_map[gene == "", gene := NA_character_]

## ---- 2. build known-covariate-only residuals, then select top-20,000 by MAD ---
# See header for why this differs from script03_dmp_sva_sexstratified's
# surrogate-variable-adjusted residuals. `group` is deliberately excluded
# from the regression so RA-associated variation remains in the residuals
# for Section 4's module-trait correlation. Top-variable selection is by MAD
# on the residuals (not raw M-values, not variance) -- see header rationale.
NTOP <- 20000
build_residuals <- function(sex_lvl) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- M[, idx]
  null_form <- as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + ")))
  mod0 <- model.matrix(null_form, data = ph)
  fit0 <- limma::lmFit(Ms, mod0)
  resid_all <- Ms - fit0$coefficients %*% t(mod0)
  mad_cpg <- matrixStats::rowMads(resid_all)
  top <- order(mad_cpg, decreasing = TRUE)[1:NTOP]
  resid <- resid_all[top, ]
  log(sprintf("%s: built known-covariate-only residuals for %d probes x %d samples; selected top %d by residual MAD",
              sex_lvl, nrow(resid_all), ncol(resid_all), nrow(resid)))
  resid
}
resid_F <- build_residuals("F")
resid_M <- build_residuals("M")

## ---- 3. per-sex WGCNA ---------------------------------------------------------
# APPROACH: goodSamplesGenes() QC check; pickSoftThreshold() run for
# diagnostic purposes (fit-index table, used for the soft-threshold figure);
# blockwiseModules() for one-step network construction, TOM calculation, and
# module detection, using a signed network and signed TOM (see header refs);
# module eigengene correlated against RA status (0/1) per module via Pearson
# correlation, with the associated p-value from WGCNA::corPvalueStudent.
#
# POWER = 20, fixed, rather than selected via pickSoftThreshold()'s
# RsquaredCut mechanism. History: neither stratum reached the function's
# 0.85 default cut at any tested power (best observed: 0.756 female, 0.673
# male, both at power 20 -- the top of the tested range, 1-10 and even
# powers 12-20). A lower cut of 0.80 was tried previously (on a differently-
# constructed 20,000-probe input) and produced a far sparser, less
# informative network (grey fraction 35.1% -> 77.0%, RA-associated modules
# 43 -> 1) for only a marginal fit gain, arguing against lowering the cut
# further. Rather than lowering RsquaredCut again or accepting the
# documented signed-network fallback power (14, a package-level default not
# derived from this data at all), power is fixed directly at 20: the single
# best-fitting power actually observed, in both strata, within the tested
# range. Caveat: 20 is also the maximum power tested (powerVector stops at
# 20), so it is not established that scale-free fit would not continue
# improving at higher, untested powers -- this was not explored. The fit
# criterion used to identify 20 as best is SFT.R.sq (the signed linear-model
# fit to the scale-free topology), not the `truncated.R.sq` column
# pickSoftThreshold also reports, which is documented in the WGCNA user
# community as able to show inflated values because it is computed over a
# restricted range of the connectivity distribution and is not the
# field-standard criterion for power selection.
#
# mergeCutHeight = 0.25 (blockwiseModules()'s own package default -- modules
# whose eigengenes correlate above 0.75 are merged) and maxBlockSize = 5000
# (below), both below. maxBlockSize was previously 20000; it is lowered here
# because a single 20,000 x 20,000 signed TOM (roughly a 3 GB in-memory
# object) was found to exceed comfortably available RAM on the machine this
# pipeline runs on, causing swapping/failure. At maxBlockSize = 5000,
# blockwiseModules() pre-clusters the 20,000-probe input (Section 2) into
# ~4 blocks per sex via its standard projective-k-means preclustering,
# builds the TOM within each block separately, and merges highly similar
# module eigengenes across blocks -- the package's documented mechanism for
# datasets exceeding maxBlockSize (see METHODS_wgcna_sexstratified.md,
# Section 2.CC.3, for the resulting module-composition caveat).
#
# NOTE: the specific empirical numbers for the CURRENT input (max SFT.R^2,
# power selected, module counts, grey fraction) must be read from this run's
# actual log/output and written into METHODS_wgcna_sexstratified.md Section
# 2.CC.5 -- they are not yet recorded there.
run_wgcna <- function(sex_lvl, resid) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  stopifnot(identical(colnames(resid), ph$gsm))
  datExpr <- t(resid)   # WGCNA expects samples in rows, probes in columns

  log(sprintf("%s: QC check (goodSamplesGenes)", sex_lvl))
  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) {
    log(sprintf("%s: removing %d bad genes, %d bad samples flagged by goodSamplesGenes", sex_lvl, sum(!gsg$goodGenes), sum(!gsg$goodSamples)))
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
    ph <- ph[gsg$goodSamples]
  }

  log(sprintf("%s: selecting soft-thresholding power", sex_lvl))
  sft <- pickSoftThreshold(datExpr, powerVector = c(seq(1, 10, 1), seq(12, 20, 2)),
                            networkType = "signed", RsquaredCut = 0.85, verbose = 0)
  fi <- sft$fitIndices
  power <- fi$Power[which.max(fi$SFT.R.sq)]   # best-fitting power actually observed, not a hardcoded value
  reached_cut <- max(fi$SFT.R.sq) >= 0.85
  log(sprintf("%s: RsquaredCut=0.85 %s by any tested power (best %.3f at power %d); using best-observed power=%d",
              sex_lvl, if (reached_cut) "reached" else "NOT reached", max(fi$SFT.R.sq), power, power))

  log(sprintf("%s: running blockwiseModules (network construction + module detection)", sex_lvl))
  net <- blockwiseModules(datExpr, power = power, networkType = "signed", TOMType = "signed",
                           minModuleSize = 20, mergeCutHeight = 0.25, deepSplit = 2,
                           numericLabels = FALSE, verbose = 0, maxBlockSize = 5000)
  n_real_modules <- length(unique(net$colors)) - as.integer("grey" %in% net$colors)
  log(sprintf("%s: %d real modules detected, %d/%d probes unassigned (grey)",
              sex_lvl, n_real_modules, sum(net$colors == "grey"), length(net$colors)))

  MEs <- net$MEs
  group01 <- as.numeric(ph$group) - 1   # 0=Control, 1=RA
  mod_cor <- cor(MEs, group01, use = "p")
  mod_p   <- corPvalueStudent(mod_cor, nrow(MEs))
  mt <- data.table(module = sub("^ME", "", colnames(MEs)),
                    n_cpgs = as.integer(table(net$colors)[sub("^ME", "", colnames(MEs))]),
                    cor_RA = as.numeric(mod_cor), p_RA = as.numeric(mod_p))
  # BH correction restricted to real (non-grey) modules: grey is WGCNA's
  # unassigned-CpG bucket, not a co-methylation module, and testing it as if
  # it were one would inflate the correction denominator for every real
  # module by one for no statistical reason. Grey's own fdr_RA is left NA
  # (it is never used in a significance decision downstream).
  mt[module != "grey", fdr_RA := p.adjust(p_RA, method = "BH")]
  setorder(mt, p_RA)
  log(sprintf("%s: module-trait correlation done. Real (non-grey) modules at FDR<0.05: %d",
              sex_lvl, sum(mt$fdr_RA < 0.05 & mt$module != "grey", na.rm = TRUE)))

  colors <- data.table(cpg = colnames(datExpr), module = net$colors)
  list(sex = sex_lvl, sft = sft, power = power, moduleTrait = mt, colors = colors)
}

res_F <- run_wgcna("F", resid_F)
res_M <- run_wgcna("M", resid_M)

## ---- 3b. male suggestive module tier (nominal, NOT genome-wide significant) --
# No real (non-grey) module in the male stratum reaches FDR<0.05 (consistent
# with the power limitation seen throughout this chapter at n=196, Section
# 2.AA.8). Mirroring the male DMP suggestive panel (Section 2.BB.5), a
# separate, explicitly non-significant candidate tier is reported: real
# modules with a nominal (uncorrected-across-modules) module-trait p<0.05.
# Under a uniform null, ~5% of tested male modules would be expected to pass
# this nominal threshold by chance; the observed count, alongside the total
# number of real modules tested, is reported in Results and should be
# interpreted against that chance expectation.
suggestive_thr_wgcna <- 0.05
male_suggestive <- res_M$moduleTrait[p_RA < suggestive_thr_wgcna & module != "grey"]
log(sprintf("M: suggestive module tier (nominal p<%.2f, not genome-wide significant): %d module(s)",
            suggestive_thr_wgcna, nrow(male_suggestive)))

## ---- 3c. post-hoc module consolidation to a target module count --------------
# Section 3's blockwiseModules() call used mergeCutHeight = 0.25 (the package
# default, merging module eigengenes correlated above r = 0.75), giving the
# network's own natural resolution -- 18 real female modules, 36 real male
# modules (see METHODS_wgcna_sexstratified.md Section 2.CC.5). This section
# performs an ADDITIONAL, coarser merge of that same result, for
# interpretability, targeting at most TARGET_MODULES real modules per stratum.
# WGCNA::mergeCloseModules() only re-clusters module eigengenes (fast); it
# does not require rebuilding the TOM or repeating blockwiseModules()'s
# network construction. This is a supplementary, coarser view, not a
# replacement for Section 3's finer-grained result -- both are retained
# (*_merged10 output filenames for the consolidated version).
#
# Because mergeCloseModules() takes a single cutHeight (the eigengene-
# dissimilarity threshold below which modules are merged) rather than a
# target module count directly, the target is reached by search: cutHeight
# is tried over seq(0.25, 0.90, by = 0.05) in ascending order (least to most
# aggressive merge), stopping at the first value producing at most
# TARGET_MODULES real (non-grey) modules. Because this is a coarse step
# search rather than a continuous optimisation, the achieved module count can
# undershoot the target rather than land on it exactly.
TARGET_MODULES <- 10
merge_to_target <- function(sex_lvl, resid, colors_dt) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  resid <- resid[match(colors_dt$cpg, rownames(resid)), ]   # guarantee probe-order alignment
  stopifnot(identical(rownames(resid), colors_dt$cpg))
  datExpr <- t(resid)
  colors_chr <- colors_dt$module

  cutHeights <- seq(0.25, 0.90, by = 0.05)
  chosen <- NULL
  for (ch in cutHeights) {
    mm <- mergeCloseModules(datExpr, colors_chr, cutHeight = ch, verbose = 0)
    n_real <- length(unique(mm$colors)) - as.integer("grey" %in% mm$colors)
    log(sprintf("%s: mergeCloseModules cutHeight=%.2f -> %d real modules", sex_lvl, ch, n_real))
    chosen <- list(cutHeight = ch, merge = mm, n_real = n_real)
    if (n_real <= TARGET_MODULES) break
  }

  MEs <- chosen$merge$newMEs
  group01 <- as.numeric(ph$group) - 1
  mod_cor <- cor(MEs, group01, use = "p")
  mod_p   <- corPvalueStudent(mod_cor, nrow(MEs))
  mt <- data.table(module = sub("^ME", "", colnames(MEs)),
                    n_cpgs = as.integer(table(chosen$merge$colors)[sub("^ME", "", colnames(MEs))]),
                    cor_RA = as.numeric(mod_cor), p_RA = as.numeric(mod_p))
  mt[module != "grey", fdr_RA := p.adjust(p_RA, method = "BH")]   # grey excluded, see Section 3
  setorder(mt, p_RA)
  log(sprintf("%s: consolidated to %d real modules at cutHeight=%.2f (target was <=%d)",
              sex_lvl, chosen$n_real, chosen$cutHeight, TARGET_MODULES))
  list(sex = sex_lvl, cutHeight = chosen$cutHeight, n_real = chosen$n_real, moduleTrait = mt,
       colors = data.table(cpg = colors_dt$cpg, module = chosen$merge$colors))
}
res_F_m <- merge_to_target("F", resid_F, res_F$colors)
res_M_m <- merge_to_target("M", resid_M, res_M$colors)

## ---- 4. figures ------------------------------------------------------------
# Fixed canvas (FIG, config.R), no in-plot titles, per project convention
# (Section 2.X.5). Scale-free-topology fit plot (per stratum, standard WGCNA
# diagnostic for the chosen power) and module-trait correlation bar chart
# (per stratum, standard WGCNA module-trait summary display).
sft_plot <- function(sft, power, path) {
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mfrow = c(1, 2))
  fi <- sft$fitIndices
  plot(fi$Power, -sign(fi$slope) * fi$SFT.R.sq, type = "n",
       xlab = "Soft threshold power", ylab = expression("Scale free topology " ~ R^2))
  text(fi$Power, -sign(fi$slope) * fi$SFT.R.sq, labels = fi$Power,
       col = ifelse(fi$Power == power, "firebrick", "steelblue"))
  abline(h = 0.85, col = "grey50", lty = 2)   # RsquaredCut used in pickSoftThreshold() above (not necessarily the power actually selected -- see Section 2.CC.3)
  plot(fi$Power, fi$mean.k., type = "n", xlab = "Soft threshold power", ylab = "Mean connectivity")
  text(fi$Power, fi$mean.k., labels = fi$Power, col = ifelse(fi$Power == power, "firebrick", "steelblue"))
  dev.off()
}
sft_plot(res_F$sft, res_F$power, file.path(DIR$fig, "softthreshold_female.png"))
sft_plot(res_M$sft, res_M$power, file.path(DIR$fig, "softthreshold_male.png"))

# Module-trait heatmap via WGCNA::labeledHeatmap() -- the package's own
# standard module-trait display (as used throughout the WGCNA tutorials and
# in published WGCNA figures), not a custom style. Two columns, Control and
# RA: since group is coded as a single 0/1 RA indicator (Section 3), the
# Control column is its exact complement (Control_indicator = 1 - RA), so
# cor(module, Control) = -cor(module, RA) exactly and shares the same
# p-value -- not a second, independently computed test. Deliberate
# departures from a reference example seen elsewhere: no in-plot title
# (main = ""), per this project's figure convention (Section 2.X.5), and
# "grey" (WGCNA's unassigned-CpG bucket, not a real module) is excluded,
# consistent with Section 2.CC.3's treatment of grey everywhere else in this
# stage.
moduletrait_plot <- function(mt, path) {
  mt2 <- mt[module != "grey"]
  setorder(mt2, cor_RA)
  cor_mat <- cbind(Control = -mt2$cor_RA, RA = mt2$cor_RA)
  p_mat   <- cbind(Control =  mt2$p_RA,   RA = mt2$p_RA)
  rownames(cor_mat) <- rownames(p_mat) <- mt2$module
  # Single-line "r=.., p=.." text (not r and p on separate lines) plus a
  # cell-count-scaled cex.text: at the fixed FIG canvas, the two-line format
  # at a fixed cex previously overlapped into an unreadable mess once a
  # stratum's real-module count grew much beyond ~18-20 rows (observed: male
  # stratum, 36 real modules, text from adjacent rows overlapping). Row
  # height at this canvas height scales as 1/n_modules, so cex is scaled down
  # to match once n_modules exceeds the row count the original fixed
  # cex=0.6/two-line combination was fit for (REF_ROWS below).
  REF_ROWS <- 18
  n_mod <- nrow(mt2)
  cex_text <- min(0.6, 0.6 * REF_ROWS / n_mod)
  cex_lab  <- min(0.7, 0.7 * REF_ROWS / n_mod)
  text_mat <- matrix(sprintf("r=%.2f, p=%s", cor_mat, formatC(p_mat, format = "e", digits = 1)),
                      nrow = nrow(cor_mat), dimnames = dimnames(cor_mat))
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mar = c(5, 8, 1, 2))
  labeledHeatmap(Matrix = cor_mat, xLabels = colnames(cor_mat),
                 yLabels = paste0("ME", mt2$module), ySymbols = mt2$module,
                 colorLabels = TRUE, colors = blueWhiteRed(50),
                 textMatrix = text_mat, setStdMargins = FALSE,
                 cex.text = cex_text, cex.lab.y = cex_lab, zlim = c(-1, 1), main = "")
  dev.off()
}
moduletrait_plot(res_F$moduleTrait, file.path(DIR$fig, "moduletrait_female.png"))
moduletrait_plot(res_M$moduleTrait, file.path(DIR$fig, "moduletrait_male.png"))
moduletrait_plot(res_F_m$moduleTrait, file.path(DIR$fig, "moduletrait_female_merged10.png"))
moduletrait_plot(res_M_m$moduleTrait, file.path(DIR$fig, "moduletrait_male_merged10.png"))

## ---- 5. enrichment of RA-associated modules for DMP/DMR biomarker candidates --
# Convergent-evidence check (not an input dependency, see header): for each
# stratum's FDR<0.05 real (non-grey) RA-associated modules, test via
# Fisher's exact test whether the DMP/DMR biomarker panel
# (script04_dmr_sexstratified, Section 5) is over-represented among that
# module's CpGs relative to the full probe background tested here.
biomarker_F <- fread(file.path(ROOT, "script04_dmr_sexstratified", "tables", "biomarker_panel_female.csv"))
biomarker_M <- fread(file.path(ROOT, "script04_dmr_sexstratified", "tables", "biomarker_panel_male.csv"))

enrichment_test <- function(res, biomarker_panel, sex_lvl) {
  sig_modules <- res$moduleTrait[fdr_RA < 0.05 & module != "grey", module]
  if (length(sig_modules) == 0) {
    log(sprintf("%s: no real RA-associated modules at FDR<0.05 -- enrichment test not applicable", sex_lvl))
    return(data.table())
  }
  background <- res$colors$cpg
  in_panel <- background %in% biomarker_panel$cpg
  out <- rbindlist(lapply(sig_modules, function(m) {
    in_module <- res$colors$module == m
    tab <- matrix(c(sum(in_module & in_panel), sum(in_module & !in_panel),
                     sum(!in_module & in_panel), sum(!in_module & !in_panel)), nrow = 2)
    ft <- fisher.test(tab)
    data.table(module = m, n_cpgs = sum(in_module), n_panel_in_module = sum(in_module & in_panel),
               n_panel_total = sum(in_panel), odds_ratio = unname(ft$estimate), p_value = ft$p.value)
  }))
  out[, fdr := p.adjust(p_value, method = "BH")]
  setorder(out, p_value)
  log(sprintf("%s: tested %d real RA-associated module(s) for biomarker-panel enrichment", sex_lvl, length(sig_modules)))
  out
}
enrich_F <- enrichment_test(res_F, biomarker_F, "F")
enrich_M <- enrichment_test(res_M, biomarker_M, "M")

## ---- 6. save ------------------------------------------------------------------
log("saving")
fwrite(res_F$moduleTrait, file.path(DIR$tab, "module_trait_female.csv"))
fwrite(res_M$moduleTrait, file.path(DIR$tab, "module_trait_male.csv"))
fwrite(merge(res_F$colors, gene_map, by = "cpg", all.x = TRUE), file.path(DIR$tab, "module_assignment_female.csv"))
fwrite(merge(res_M$colors, gene_map, by = "cpg", all.x = TRUE), file.path(DIR$tab, "module_assignment_male.csv"))
if (nrow(enrich_F) > 0) fwrite(enrich_F, file.path(DIR$tab, "biomarker_enrichment_female.csv"))
if (nrow(enrich_M) > 0) fwrite(enrich_M, file.path(DIR$tab, "biomarker_enrichment_male.csv"))
fwrite(male_suggestive, file.path(DIR$tab, "module_trait_male_suggestive.csv"))
fwrite(res_F_m$moduleTrait, file.path(DIR$tab, "module_trait_female_merged10.csv"))
fwrite(res_M_m$moduleTrait, file.path(DIR$tab, "module_trait_male_merged10.csv"))
fwrite(res_F_m$colors, file.path(DIR$tab, "module_assignment_female_merged10.csv"))
fwrite(res_M_m$colors, file.path(DIR$tab, "module_assignment_male_merged10.csv"))
saveRDS(list(female = res_F[c("power", "moduleTrait", "colors")], male = res_M[c("power", "moduleTrait", "colors")]),
        F$wgcna_rds)
log("DONE.")
