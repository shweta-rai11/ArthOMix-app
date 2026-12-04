#!/usr/bin/env Rscript
# =============================================================================
# 02_celltype.R — whole-blood cell-type deconvolution (EpiDISH)
# Confounder-handling step: estimates per-sample cell-type proportions from
# the QC-filtered beta matrix, so that the sex-stratified differential
# methylation models in script03_dmp_sexstratified can adjust for cell
# composition rather than risk RA-vs-Control "hits" that are really
# RA-associated shifts in blood cell mix.
# REFS: Houseman et al. 2012, BMC Bioinformatics 13:86 (constrained-projection
#   deconvolution this builds on); Reinius et al. 2012, PLoS ONE 7:e41361
#   (purified whole-blood reference panel, 7 cell types: B, NK, CD4T, CD8T,
#   Mono, Neutro, Eosino -- confirmed by direct inspection of the installed
#   EpiDISH::centDHSbloodDMC.m object, 333 probes x 7 cell types); Teschendorff,
#   Breeze, Zheng & Beck 2017, BMC Bioinformatics 18:105 (RPC algorithm,
#   introduced and benchmarked against CP/CBS specifically for this use case).
# Run after script01_dataload_QC/01_loadandQC.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(EpiDISH)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

## This stage's own output folders.
STAGE_DIR <- file.path(ROOT, "script02_celltype")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load QC-filtered data from script01 --------------------------------
log("loading beta_raw.rds / pheno.rds from script01")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

## ---- 2. reference-based deconvolution (EpiDISH, Reinius 7-cell-type) -------
# APPROACH: robust partial correlations (RPC) against the Reinius et al.
# (2012) purified whole-blood reference bundled with EpiDISH
# (centDHSbloodDMC.m: B, NK, CD4T, CD8T, Mono, Neutro, Eosino), applied
# directly to the beta matrix -- no raw IDATs required. RPC (not
# CIBERSORT/constrained-projection) is used as EpiDISH's documented default
# for blood (Zheng et al. 2018).
log("EpiDISH cell-type deconvolution (RPC, Reinius 7-cell-type reference)")
data("centDHSbloodDMC.m", package = "EpiDISH", envir = environment())
ref <- centDHSbloodDMC.m
common <- intersect(rownames(beta), rownames(ref))
log(sprintf("%d of %d reference probes present in the QC-filtered beta matrix", length(common), nrow(ref)))
# hard requirement: RPC needs a non-trivial number of reference probes actually
# present post-filtering to estimate 7 fractions reliably; fail loudly rather
# than silently return unstable estimates from too few probes.
stopifnot(length(common) >= 100)

frac <- epidish(beta.m = beta[common, ], ref.m = ref[common, ], method = "RPC")$estF
stopifnot(identical(rownames(frac), pheno$gsm))
celltypes <- colnames(frac)
log("estimated cell-type fractions (cohort column means):")
print(round(colMeans(frac), 3))
# fractions should be non-negative and each sample should sum close to 1
# (RPC is not hard-constrained to the simplex the way constrained projection
# is, so this is a diagnostic check, not an assertion of exact identity).
row_sums <- rowSums(frac)
log(sprintf("per-sample fraction sums: median=%.3f, range=[%.3f, %.3f]",
            median(row_sums), min(row_sums), max(row_sums)))

pheno_ct <- copy(pheno)
pheno_ct[, (celltypes) := as.data.table(frac)]

## ---- 3. diagnostic figure: cell fractions by group, within sex -------------
# Fixed canvas (FIG, from config.R); no in-plot title (caption written
# separately, per project convention). One panel per estimated cell type,
# boxplots split by RA/Control within each sex, since whole-blood composition
# differs by both (Teschendorff & Relton 2018, Nat Rev Genet 19:129-47) and
# this plot is the human-checkable confirmation that composition needs
# adjusting for in script03.
grp_sex <- interaction(pheno_ct$group, pheno_ct$sex, sep = "-", lex.order = TRUE)
lvls <- levels(grp_sex)
box_cols <- ifelse(startsWith(lvls, "RA"), "firebrick", "steelblue")

png(file.path(DIR$fig, "celltype_fractions.png"), FIG$w, FIG$h, res = FIG$res)
par(mfrow = c(3, 3), mar = c(4, 4, 1, 1))
for (ct in celltypes) {
  boxplot(pheno_ct[[ct]] ~ grp_sex, xlab = "", ylab = sprintf("%s fraction", ct),
          col = box_cols, las = 2, cex.axis = .7)
}
plot.new()
legend("center", c("Control", "RA"), fill = c("steelblue", "firebrick"), bty = "n", cex = 1.1)
dev.off()

## ---- 4. save -----------------------------------------------------------------
log("saving")
saveRDS(pheno_ct, F$pheno_celltype_rds)
fwrite(pheno_ct[, c("gsm", "group", "sex", celltypes), with = FALSE],
       file.path(DIR$tab, "celltype_fractions.csv"))
log(sprintf("DONE. cell-type fractions estimated for %d samples across %d cell types",
            nrow(pheno_ct), length(celltypes)))
