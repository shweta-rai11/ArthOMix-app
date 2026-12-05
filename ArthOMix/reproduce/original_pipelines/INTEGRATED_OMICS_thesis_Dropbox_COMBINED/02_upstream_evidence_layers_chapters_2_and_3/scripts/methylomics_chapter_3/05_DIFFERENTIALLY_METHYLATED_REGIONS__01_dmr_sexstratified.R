#!/usr/bin/env Rscript
# 01_dmr_sexstratified.R — sex-stratified differentially methylated REGION
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(DMRcate); library(ChAMPdata); library(GenomicRanges)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load already-fitted, SVA-adjusted per-CpG statistics + position ---
log("loading SVA-adjusted per-CpG statistics (04_DIFFERENTIAL_METHYLATION_SVA) and genomic position annotation")
dmp <- readRDS(F$dmp_sva_rds)
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO)
pos <- pos[!is.na(pos)]

## ---- 2. build a CpGannotated object from the SVA-adjusted, bacon-corrected stats --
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
log("calling DMRs (female)")
dmr_F <- dmrcate(annot_F, lambda = 1000, C = 2)
log("calling DMRs (male)")
dmr_M <- dmrcate(annot_M, lambda = 1000, C = 2)

ranges_F <- extractRanges(dmr_F, genome = "hg19")
ranges_M <- extractRanges(dmr_M, genome = "hg19")
log(sprintf("female: %d candidate DMRs | male: %d candidate DMRs", length(ranges_F), length(ranges_M)))

## ---- 4. tabulate + significance call ----------------------------------------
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
  axis(1, at = ax$mid, labels = ax$chr_num, cex.axis = .75, las = 2)
  mtext("Chromosome (autosomes)", side = 1, line = 4.5)
  abline(h = -log10(0.05), lty = 2, col = "firebrick")
  dev.off()
}
dmr_manhattan(dt_F, file.path(DIR$fig, "dmr_manhattan_female.png"))
dmr_manhattan(dt_M, file.path(DIR$fig, "dmr_manhattan_male.png"))

## ---- 6. sex-stratified biomarker candidate panel -----------------------------
dmp_panel_F <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))

build_biomarker_panel <- function(dt, dmp_panel, sex_lvl, top_n = 50) {
  dmr_top <- head(dt, top_n)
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
