#!/usr/bin/env Rscript
# =============================================================================
# 04_dmr_sexstratified.R — sex-stratified differentially methylated REGION
# (DMR) analysis, run independently in females and in males, using DMRcate's
# kernel-smoothed region-calling on top of the surrogate-variable-adjusted,
# bacon-corrected per-CpG statistics from script03_dmp_sva_sexstratified.
#
# Motivation: single-CpG sex-stratified testing (script03_dmp_sexstratified,
# without SVA) found 0 CpGs at genome-wide bacon-corrected FDR<0.05 in either
# sex; adding surrogate variables (script03_dmp_sva_sexstratified) resolved
# most of that inflation and recovered 18 significant CpGs in females, but
# the male stratum (n=196) remained at 0 even once properly calibrated,
# consistent with limited power rather than unresolved confounding (see
# script03_dmp_sva_sexstratified/METHODS_dmp_sva_sexstratified.md, Section
# 2.AA.8). Region-based testing (Peters et al. 2015, 2021) aggregates
# spatially adjacent, correlated CpGs into one region-level statistic,
# reducing the effective number of independent tests relative to 412,492
# single CpGs and gaining power specifically when the true effect is
# distributed and locally coherent rather than concentrated at individual
# loci, which is expected to matter most for the underpowered male stratum.
#
# An earlier version of this script was run on the UNADJUSTED statistics
# from script03_dmp_sexstratified (no SVA) and returned an implausibly large
# fraction of candidate regions as "significant" in both sexes (a symptom of
# the same unresolved inflation, propagated and amplified by region
# aggregation); that run's output was not adopted and is superseded by this
# version, which uses the calibrated, surrogate-variable-adjusted statistics
# instead (see script03_dmp_sva_sexstratified/METHODS_dmp_sva_sexstratified.md,
# Section 2.AA.8, "Relevance of region-level analysis to the planned mQTL
# stage").
#
# Run after script03_dmp_sva_sexstratified/03_dmp_sva_sexstratified.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({
  library(data.table); library(DMRcate); library(ChAMPdata); library(GenomicRanges)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

STAGE_DIR <- file.path(ROOT, "script04_dmr_sexstratified")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load already-fitted, SVA-adjusted per-CpG statistics + position ---
log("loading SVA-adjusted per-CpG statistics (script03_dmp_sva_sexstratified) and genomic position annotation")
dmp <- readRDS(F$dmp_sva_rds)   # list(female=, male=, n_sv_female=, n_sv_male=): cpg, dbeta, t, p_raw, p_bacon, fdr_bacon
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO)
pos <- pos[!is.na(pos)]

## ---- 2. build a CpGannotated object from the SVA-adjusted, bacon-corrected stats --
# APPROACH: DMRcate's CpGannotated-class (?CpGannotated) is a GRanges of
# per-CpG stat/rawpval/diff/ind.fdr/is.sig; its own documented examples
# (?changeFDR, ?extractRanges) construct this object directly via GRanges()
# rather than exclusively through cpg.annotate(), which is the route used
# here so that the region-level test operates on the calibrated,
# surrogate-variable-adjusted statistics already established as necessary
# (script03_dmp_sva_sexstratified, Section 2.AA.8), rather than
# cpg.annotate()'s own internal, unadjusted limma refit.
#
# `is.sig` (which CpGs seed a candidate region) is set from bacon-corrected
# p_bacon < 0.05 -- NOMINAL, not genome-wide FDR. Genome-wide bacon-corrected
# FDR<0.05 is 18 CpGs in the female stratum but 0 in the male stratum even
# after SVA adjustment (script03_dmp_sva_sexstratified, Section 2.AA.8);
# using FDR<0.05 as the seeding threshold would trivially yield 0 male DMRs,
# defeating the purpose of moving to a region-level test for the stratum it
# is most intended to help. This is a documented DMRcate tuning parameter
# (?dmrcate, ?cpg.annotate: "fdr ... Highly recommended as the primary
# thresholding parameter for calling DMRs"), not an ad hoc relaxation
# invented for this analysis: the actual claim of DMR significance (Section
# 4 below) is the region-level, FDR-corrected Stouffer statistic DMRcate
# computes across candidate regions, a different multiple-testing unit
# (number of regions, not number of CpGs) to the one single-CpG testing
# already exhausted. `ind.fdr` itself still stores the true, unmodified
# genome-wide bacon-corrected FDR, so the object remains internally honest
# about both quantities. Unlike the earlier, unadjusted attempt at this
# script (see header), the nominal p<0.05 seeding rate here is close to the
# 5% expected under a calibrated null (8.0% female, 5.6% male; Section
# 2.AA.8), so seeding is no longer itself a symptom of unresolved inflation.
build_annot <- function(tt) {
  d <- merge(tt, pos, by = "cpg")
  gr <- GRanges(seqnames = d$chr, ranges = IRanges(d$pos, d$pos),
                stat = d$t, rawpval = d$p_bacon, diff = d$dbeta,
                ind.fdr = d$fdr_bacon, is.sig = d$p_bacon < 0.05)
  names(gr) <- d$cpg
  new("CpGannotated", ranges = gr)
}
annot_F <- build_annot(dmp$female)
annot_M <- build_annot(dmp$male)
log(sprintf("female: %d CpGs annotated, %d seed CpGs (bacon p<0.05)", length(annot_F@ranges), sum(annot_F@ranges$is.sig)))
log(sprintf("male: %d CpGs annotated, %d seed CpGs (bacon p<0.05)", length(annot_M@ranges), sum(annot_M@ranges$is.sig)))

## ---- 3. DMR calling ---------------------------------------------------------
# lambda=1000, C=2: DMRcate's own stated recommendation for 450K/EPIC array
# data (half a kilobase = 1 SD of Gaussian kernel support; see ?dmrcate
# Details).
log("calling DMRs (female)")
dmr_F <- dmrcate(annot_F, lambda = 1000, C = 2)
log("calling DMRs (male)")
dmr_M <- dmrcate(annot_M, lambda = 1000, C = 2)

ranges_F <- extractRanges(dmr_F, genome = "hg19")
ranges_M <- extractRanges(dmr_M, genome = "hg19")
log(sprintf("female: %d candidate DMRs | male: %d candidate DMRs", length(ranges_F), length(ranges_M)))

## ---- 4. tabulate + significance call ----------------------------------------
# `dmr_fdr` is an explicit Benjamini-Hochberg correction of `Stouffer` across
# all candidate DMRs in a stratum (one test per region), applied here in
# addition to DMRcate's own Stouffer statistic (itself already a combination
# of FDR-corrected individual-CpG p-values, per ?DMResults-class) because the
# raw Stouffer<0.05 rule alone does not correct for the number of regions
# tested. This is a stricter, more explicit standard than Stouffer<0.05, and
# is the threshold used for the biomarker candidate panel in Section 5 below.
to_dt <- function(gr, tag) {
  dt <- as.data.table(as.data.frame(gr))
  dt[, sex := tag]
  dt[, dmr_fdr := p.adjust(Stouffer, method = "BH")]
  setorder(dt, dmr_fdr)
  dt
}
dt_F <- to_dt(ranges_F, "F")
dt_M <- to_dt(ranges_M, "M")
log(sprintf("female DMRs: Stouffer<0.05: %d | region-level BH-FDR<0.05: %d of %d", sum(dt_F$Stouffer < 0.05), sum(dt_F$dmr_fdr < 0.05), nrow(dt_F)))
log(sprintf("male DMRs: Stouffer<0.05: %d | region-level BH-FDR<0.05: %d of %d", sum(dt_M$Stouffer < 0.05), sum(dt_M$dmr_fdr < 0.05), nrow(dt_M)))

## ---- 5. figures ---------------------------------------------------------------
# Fixed canvas (FIG, config.R), no in-plot titles, per project convention
# (Section 2.X.5). Region-level volcano (mean Delta-beta against -log10
# region-level FDR) and region-level Manhattan (genomic position against
# -log10 region-level FDR) plots, in the same visual format as the
# single-CpG figures in script03_dmp_sva_sexstratified but at the region
# rather than the CpG level; the region-level FDR<0.05 threshold (Section 4)
# is highlighted in both.
dmr_volcano <- function(dt, path) {
  png(path, FIG$w, FIG$h, res = FIG$res)
  sig <- dt$dmr_fdr < 0.05
  plot(dt$meandiff, -log10(dt$dmr_fdr), pch = 16, cex = .5,
       col = ifelse(sig, alpha("firebrick", .6), alpha("grey40", .3)),
       xlab = expression(paste("mean ", Delta, beta, " (RA - Control)")),
       ylab = expression(-log[10] ~ "(region-level FDR)"))
  abline(h = -log10(0.05), lty = 2, col = "grey50")
  legend("topright", c("region FDR<0.05", "not significant"), col = c("firebrick", "grey40"), pch = 16, bty = "n", cex = .8)
  dev.off()
}
dmr_volcano(dt_F, file.path(DIR$fig, "dmr_volcano_female.png"))
dmr_volcano(dt_M, file.path(DIR$fig, "dmr_volcano_male.png"))

dmr_manhattan <- function(dt, path) {
  d <- copy(dt)
  d[, chr_num := suppressWarnings(as.integer(gsub("chr", "", as.character(seqnames))))]
  d <- d[!is.na(chr_num)]
  setorder(d, chr_num, start)
  d[, idx := .I]
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mar = c(6, 4, 1, 1) + 0.1)
  cols <- ifelse(d$chr_num %% 2 == 0, "steelblue", "grey40")
  sig <- d$dmr_fdr < 0.05
  plot(d$idx, -log10(d$dmr_fdr), pch = 16, cex = .5,
       col = ifelse(sig, alpha(cols, .8), alpha(cols, .25)),
       xlab = "", ylab = expression(-log[10] ~ "(region-level FDR)"), xaxt = "n")
  ax <- d[, .(mid = mean(idx)), by = chr_num]
  # las=2 (vertical labels): with 22 autosome labels crammed into one axis,
  # horizontal labels at readable size overlap and some become illegible
  # (e.g. chr14/chr21 obscured by neighbours); vertical labels avoid this.
  axis(1, at = ax$mid, labels = ax$chr_num, cex.axis = .75, las = 2)
  mtext("Chromosome (autosomes)", side = 1, line = 4.5)
  abline(h = -log10(0.05), lty = 2, col = "firebrick")
  dev.off()
}
dmr_manhattan(dt_F, file.path(DIR$fig, "dmr_manhattan_female.png"))
dmr_manhattan(dt_M, file.path(DIR$fig, "dmr_manhattan_male.png"))

## ---- 6. sex-stratified biomarker candidate panel -----------------------------
# Two evidence tiers, kept explicit rather than pooled into one
# undifferentiated list. Tier 1 (DMP): genome-wide bacon-corrected FDR<0.05
# single CpGs from script03_dmp_sva_sexstratified -- the strongest evidence,
# available only in the female stratum (18 CpGs; 0 in males). Tier 2 (DMR):
# CpGs within the top 50 DMRs by region-level BH-FDR (Section 4) in each
# stratum. The DMR tier is restricted to a top-N cut rather than the full
# region-level-FDR<0.05 set (3,792 female / 2,182 male regions) because a
# list that large is not a usable candidate panel for downstream feature
# selection, and because the full candidate set's Stouffer distribution is
# shifted well below the null expectation across nearly its entire range
# (median Stouffer 0.011 female, 0.022 male), meaning "FDR<0.05" alone does
# not sharply separate strong from marginal regions in this dataset the way
# it would under a more sparse true-positive regime; a top-N cut is an
# explicit, stated compromise on panel size, not a claim that regions beyond
# rank 50 are false. Top 50 was chosen as a size tractable for downstream
# feature selection while retaining regions with a wide spread of FDR
# strength (female: 1.8x10^-6 to 6.5x10^-3; male: 9.4x10^-6 to 4.4x10^-2).
dmp_panel_F <- fread(file.path(ROOT, "script03_dmp_sva_sexstratified", "tables", "gene_panel_female.csv"))

build_biomarker_panel <- function(dt, dmp_panel, sex_lvl, top_n = 50) {
  dmr_top <- head(dt, top_n)
  # constituent CpGs of the top-N DMRs: re-derive from the annotated GRanges
  # object for this sex (script section 2), since dt itself is region-level
  gr <- if (sex_lvl == "F") annot_F@ranges else annot_M@ranges
  hits <- GenomicRanges::findOverlaps(gr, GenomicRanges::GRanges(dmr_top$seqnames, IRanges::IRanges(dmr_top$start, dmr_top$end)))
  dmr_cpgs <- data.table(
    cpg = names(gr)[S4Vectors::queryHits(hits)],
    dmr_fdr = dmr_top$dmr_fdr[S4Vectors::subjectHits(hits)],
    dmr_gene = dmr_top$overlapping.genes[S4Vectors::subjectHits(hits)],
    tier = "DMR_top50"
  )
  dmr_cpgs <- unique(dmr_cpgs, by = "cpg")

  dmp_cpgs <- data.table(cpg = character(0), gene = character(0), tier = character(0))
  if (nrow(dmp_panel) > 0) {
    dmp_cpgs <- data.table(cpg = dmp_panel$cpg, gene = dmp_panel$gene, tier = "DMP_significant")
  }

  panel <- merge(dmp_cpgs, dmr_cpgs, by = "cpg", all = TRUE, suffixes = c("_dmp", "_dmr"))
  panel[, tier := ifelse(!is.na(tier_dmp) & !is.na(tier_dmr), "DMP_significant+DMR_top50",
                   ifelse(!is.na(tier_dmp), "DMP_significant", "DMR_top50"))]
  panel[, gene := ifelse(!is.na(gene) & gene != "", gene, dmr_gene)]
  panel[, c("tier_dmp", "tier_dmr", "dmr_gene") := NULL]
  setorder(panel, tier, dmr_fdr, na.last = TRUE)
  log(sprintf("%s biomarker panel: %d CpGs total (%d DMP_significant, %d DMR_top50-only, %d both)",
              sex_lvl, nrow(panel), sum(panel$tier == "DMP_significant"), sum(panel$tier == "DMR_top50"),
              sum(panel$tier == "DMP_significant+DMR_top50")))
  panel
}
biomarker_F <- build_biomarker_panel(dt_F, dmp_panel_F, "F")
biomarker_M <- build_biomarker_panel(dt_M, data.table(cpg = character(0), gene = character(0)), "M")

## ---- 7. save -----------------------------------------------------------------
log("saving")
fwrite(dt_F, file.path(DIR$tab, "dmr_female_full.csv"))
fwrite(dt_M, file.path(DIR$tab, "dmr_male_full.csv"))
fwrite(biomarker_F, file.path(DIR$tab, "biomarker_panel_female.csv"))
fwrite(biomarker_M, file.path(DIR$tab, "biomarker_panel_male.csv"))
saveRDS(list(female = ranges_F, male = ranges_M), F$dmr_rds)
log("DONE.")
