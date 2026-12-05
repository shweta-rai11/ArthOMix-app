#!/usr/bin/env Rscript
# 06_dmr_composite_figure.R -- seven-panel summary of the sex-stratified region
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(ggplot2); library(grid); library(circlize); library(ComplexHeatmap)
  library(ChAMPdata); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene)
})
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

P_SUGGESTIVE <- 1e-3
COL_SEX   <- c(Female = "#8E4BA8", Male = "#2E9D5B")     # checked for colour-vision-deficiency separation
COL_GROUP <- c(Control = "#0072B2", RA = "#D55E00")      # the chapter's group colours
INK <- "#1a1a1a"; INK2 <- "#52514e"
PROMOTER <- c("TSS1500", "TSS200", "5'UTR", "1stExon"); GENEBODY <- c("Body", "3'UTR")

## ---- 1. regions ---------------------------------------------------------------------
reg <- rbindlist(lapply(c(Female = "female", Male = "male"), function(s)
  fread(file.path(DIR$tab, sprintf("dmrff_%s_full.csv", s)))), idcol = "Sex")
reg <- reg[n_cpgs >= 2 & p_region < P_SUGGESTIVE]
reg[, `:=`(direction = ifelse(z > 0, "Hyper in RA", "Hypo in RA"), is_dmr = q_bh_alltests < 0.05,
           id = sprintf("%s:%s:%d-%d", Sex, chr, start, end))]
logmsg(sprintf("suggestive regions (p<%.0e): female %d (%d hyper, %d hypo; %d DMRs) | male %d (%d hyper, %d hypo; %d DMRs)",
               P_SUGGESTIVE, reg[Sex == "Female", .N], reg[Sex == "Female" & z > 0, .N], reg[Sex == "Female" & z < 0, .N], reg[Sex == "Female" & is_dmr, .N],
               reg[Sex == "Male", .N], reg[Sex == "Male" & z > 0, .N], reg[Sex == "Male" & z < 0, .N], reg[Sex == "Male" & is_dmr, .N]))

## ---- 2. per-sample region means (cached) -------------------------------------------------
cache <- file.path(DIR$proc, "dmrff_region_beta.rds")
rb <- if (file.exists(cache)) readRDS(cache) else NULL
if (is.null(rb) || !setequal(rb$ids, reg$id)) {
  logmsg("building per-sample region means from beta_raw.rds (cached afterwards)")
  beta  <- readRDS(F$beta_rds)
  pheno <- readRDS(F$pheno_celltype_rds)
  pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]   # 03's samples
  rb <- list(ids = reg$id, pheno = pheno[, .(gsm, sex, group)], mat = list())
  for (sx in c("Female", "Male")) {
    ph <- pheno[sex == substr(sx, 1, 1)]
    r  <- reg[Sex == sx]
    m  <- t(vapply(strsplit(r$cpgs, ";"), function(k) colMeans(beta[k, ph$gsm, drop = FALSE]), numeric(nrow(ph))))
    dimnames(m) <- list(r$id, ph$gsm)
    rb$mat[[sx]] <- m
  }
  rm(beta); gc()
  saveRDS(rb, cache)
}

## ---- 3. panels A, B: violins ---------------------------------------------------------------
theme_panel <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
        axis.line = element_line(colour = "grey40", linewidth = 0.3), axis.ticks = element_line(colour = "grey40", linewidth = 0.3),
        legend.position = "none", plot.margin = margin(16, 8, 4, 22))
violin_panel <- function(sx) {
  ph <- rb$pheno[sex == substr(sx, 1, 1)]; m <- rb$mat[[sx]]
  d <- rbind(data.table(group = "Control", beta = rowMeans(m[, ph[group == "Control", gsm]])),
             data.table(group = "RA",      beta = rowMeans(m[, ph[group == "RA", gsm]])))
  ggplot(d, aes(group, beta, fill = group)) +
    geom_violin(colour = NA, alpha = 0.85, width = 0.9, trim = TRUE) +
    geom_boxplot(width = 0.12, fill = "white", colour = INK, outlier.shape = NA, linewidth = 0.3) +
    scale_fill_manual(values = COL_GROUP) + scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
    labs(x = sprintf("%s stratum (%d regions)", sx, nrow(m)), y = "Region methylation (mean beta)") + theme_panel
}

## ---- 4. panels C, D: gene overlap between the sexes ---------------------------------------------
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
cpg_long <- reg[, .(cpg = unlist(strsplit(cpgs, ";"))), by = .(Sex, id)]
cpg_long[, `:=`(gene = as.character(pf[cpg, "gene"]), feature = as.character(pf[cpg, "feature"]))]
cpg_long <- cpg_long[!is.na(gene) & gene != ""]
cpg_long[, context := fifelse(feature %in% PROMOTER, "promoter", fifelse(feature %in% GENEBODY, "gene body", NA_character_))]
fwrite(unique(cpg_long[!is.na(context), .(Sex, region = id, gene, context)]), file.path(DIR$tab, "dmrff_suggestive_region_genes.csv"))

venn_panel <- function(ctx) {
  a <- unique(cpg_long[context == ctx & Sex == "Female", gene]); b <- unique(cpg_long[context == ctx & Sex == "Male", gene])
  logmsg(sprintf("%s genes: female only %d, shared %d, male only %d%s", ctx, length(setdiff(a, b)), length(intersect(a, b)), length(setdiff(b, a)),
                 if (length(intersect(a, b))) paste0(" (", paste(head(sort(intersect(a, b)), 12), collapse = ", "), ")") else ""))
  th <- seq(0, 2 * pi, length.out = 200)
  circ <- rbind(data.table(set = "Female", x = -0.55 + cos(th), y = sin(th)), data.table(set = "Male", x = 0.55 + cos(th), y = sin(th)))
  ggplot(circ, aes(x, y)) + geom_polygon(aes(fill = set, group = set), alpha = 0.45, colour = "white", linewidth = 0.6) +
    scale_fill_manual(values = COL_SEX) + coord_equal(xlim = c(-1.7, 1.7), ylim = c(-1.55, 1.3), expand = FALSE) +
    annotate("text", x = c(-1.0, 0, 1.0), y = 0, label = c(length(setdiff(a, b)), length(intersect(a, b)), length(setdiff(b, a))), size = 3.4, colour = INK) +
    annotate("text", x = c(-0.95, 0.95), y = 1.17, label = c("Female", "Male"), size = 2.9, colour = INK) +
    annotate("text", x = 0, y = -1.38, label = sprintf("Genes with a %s region", ctx), size = 3.1, colour = INK) +
    theme_void() + theme(legend.position = "none", plot.margin = margin(14, 2, 4, 2))
}

## ---- 5. panels E, F: per-sample heatmaps ----------------------------------------------------------
cap <- 0.06
col_div <- colorRamp2(c(-cap, 0, cap), c("#2166AC", "#F2F2F2", "#B2182B"))   # two hues, neutral midpoint
heat_panel <- function(sx, show_legend) {
  ph <- rb$pheno[sex == substr(sx, 1, 1)]; m <- rb$mat[[sx]]
  m <- m - rowMeans(m)
  ht <- Heatmap(m, name = "centred", col = col_div, show_row_names = FALSE, show_column_names = FALSE,
                column_split = factor(ph$group, levels = c("Control", "RA")), cluster_column_slices = FALSE, show_column_dend = FALSE,
                row_split = factor(reg[match(rownames(m), id), direction], levels = c("Hyper in RA", "Hypo in RA")), cluster_row_slices = FALSE,
                show_row_dend = TRUE, row_dend_width = unit(6, "mm"), row_dend_gp = gpar(lwd = 0.25, col = "grey35"), row_title_gp = gpar(fontsize = 7, col = INK2), row_title_rot = 90,
                column_title_gp = gpar(fontsize = 8, col = INK), border = FALSE, use_raster = TRUE, raster_quality = 4,
                top_annotation = HeatmapAnnotation(group = ph$group, col = list(group = COL_GROUP), show_legend = FALSE,
                                                   show_annotation_name = FALSE, simple_anno_size = unit(2, "mm")),
                heatmap_legend_param = list(title = "Methylation relative\nto region mean (beta)", at = c(-cap, 0, cap), direction = "horizontal",
                                            title_gp = gpar(fontsize = 7, col = INK), labels_gp = gpar(fontsize = 7, col = INK2),
                                            legend_width = unit(28, "mm"), title_position = "lefttop"),
                show_heatmap_legend = show_legend)
  grid.grabExpr(draw(ht, heatmap_legend_side = "bottom", padding = unit(c(1, 1, 5, 1), "mm"),
                     column_title = sprintf("%s: %d regions x %d samples", sx, nrow(m), ncol(m)), column_title_gp = gpar(fontsize = 8, col = INK)))
}

## ---- 6. panel G: circos (base graphics, rendered to a raster of the exact panel size) --------------------
circos_png <- function(path, w_px, h_px) {
  win <- 2e6
  chrs <- paste0("chr", 1:22)
  cyto <- read.cytoband(species = "hg19", chromosome.index = chrs)
  tiles <- tileGenome(setNames(cyto$chr.len, chrs), tilewidth = win, cut.last.tile.in.chrom = TRUE)
  pp <- pf[!is.na(pf$MAPINFO) & paste0("chr", pf$CHR) %in% chrs, ]
  probes <- GRanges(paste0("chr", pp$CHR), IRanges(pp$MAPINFO, pp$MAPINFO))
  gn <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); gn <- gn[seqnames(gn) %in% chrs]
  dens <- data.frame(chr = as.character(seqnames(tiles)), start = start(tiles), end = end(tiles),
                     probes = countOverlaps(tiles, probes), genes = countOverlaps(tiles, resize(gn, 1, fix = "start")))
  col_probe <- colorRamp2(c(0, quantile(dens$probes, 0.98)), c("#FFFFFF", "#2B2B2B"))
  col_gene  <- colorRamp2(c(0, quantile(dens$genes, 0.98)),  c("#FFFFFF", "#8C510A"))
  pts <- reg[, .(chr, start, end, y = -log10(p_region), Sex, is_dmr, direction, gene = sub(";.*$", "", genes))]
  ymax <- ceiling(max(pts$y))

  png(path, w_px, h_px, res = FIG$res, bg = "white")
  par(mar = c(0, 0, 0, 0))
  circos.clear()
  circos.par(start.degree = 90, gap.after = c(rep(1.2, 21), 12), canvas.xlim = c(-0.98, 0.98), canvas.ylim = c(-0.98, 0.98), cell.padding = c(0, 0, 0, 0), track.margin = c(0.004, 0.004), points.overflow.warning = FALSE)
  circos.initializeWithIdeogram(species = "hg19", chromosome.index = chrs, plotType = NULL)
  lab <- pts[is_dmr == TRUE & gene != ""]
  circos.genomicLabels(as.data.frame(lab[, .(chr, start, end, gene)]), labels.column = 4, side = "outside", cex = 0.62, font = 3,
                       col = INK, line_col = "grey45", connection_height = mm_h(3), labels_height = mm_h(9))
  circos.track(ylim = c(0, 1), track.height = 0.035, bg.border = NA, panel.fun = function(x, y) {
    circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1, col = "grey88", border = NA)
    circos.text(CELL_META$xcenter, 0.5, sub("chr", "", CELL_META$sector.index), cex = 0.55, col = INK, niceFacing = TRUE)
  })
  dot_track <- function(dir, inward) {
    d <- pts[direction == dir]
    circos.genomicTrack(as.data.frame(d[, .(chr, start, end, y, Sex, is_dmr)]), ylim = c(3, ymax), track.height = 0.19,
                        bg.border = "grey80", bg.lwd = 0.4, panel.fun = function(region, value, ...) {
      for (h in 4:(ymax - 1)) circos.lines(CELL_META$xlim, c(h, h), col = "grey92", lwd = 0.4)
      o <- order(value$is_dmr)
      if (inward) value$y <- 3 + ymax - value$y
      circos.genomicPoints(region[o, ], value[o, "y", drop = FALSE], pch = ifelse(value$is_dmr[o], 21, 16),
                           cex = ifelse(value$is_dmr[o], 1.05, 0.42), col = ifelse(value$is_dmr[o], INK, adjustcolor(COL_SEX[value$Sex[o]], 0.75)),
                           bg = COL_SEX[value$Sex[o]], lwd = 0.8)
    })
  }
  heat_track <- function(v, colf) circos.genomicTrack(dens[, c("chr", "start", "end", v)], ylim = c(0, 1), track.height = 0.05, bg.border = NA,
    panel.fun = function(region, value, ...) circos.genomicRect(region, value, ytop = 1, ybottom = 0, col = colf(value[[1]]), border = NA))
  trk <- list()
  dot_track("Hyper in RA", inward = FALSE); trk$Hyper  <- get.current.track.index()
  heat_track("probes", col_probe);          trk$Probes <- get.current.track.index()
  heat_track("genes", col_gene);            trk$Genes  <- get.current.track.index()
  dot_track("Hypo in RA", inward = TRUE);   trk$Hypo   <- get.current.track.index()
  # track names, written into the gap between chr22 and chr1
  for (nm in names(trk)) {
    yl <- get.cell.meta.data("ylim", "chr22", trk[[nm]])
    circos.text(get.cell.meta.data("xlim", "chr22", trk[[nm]])[2], mean(yl), nm, sector.index = "chr22", track.index = trk[[nm]],
                facing = "downward", adj = c(-0.12, 0.5), cex = 0.5, col = INK2)
  }
  circos.clear()

  text(0, 0.19, "RA vs Control", cex = 0.75, col = INK, font = 2)
  legend(x = -0.22, y = 0.165, legend = c("Female region", "Male region", "DMR (BH q < 0.05), named"), pch = c(16, 16, 21), pt.cex = c(0.9, 0.9, 1.1),
         col = c(COL_SEX, INK), pt.bg = c(NA, NA, "grey85"), bty = "n", cex = 0.55, text.col = INK, y.intersp = 1.1, x.intersp = 0.8)
  bar <- function(y, colf, mx, lab) {
    xs <- seq(-0.09, 0.15, length.out = 60)
    rect(head(xs, -1), y, tail(xs, -1), y + 0.028, col = colf(seq(0, mx, length.out = 59)), border = NA)
    rect(-0.09, y, 0.15, y + 0.028, border = "grey60", lwd = 0.4)
    text(-0.105, y + 0.014, lab, adj = 1, cex = 0.5, col = INK)
    text(-0.09, y - 0.018, "0", cex = 0.42, col = INK2); text(0.15, y - 0.018, sprintf("%d+", round(mx)), cex = 0.42, col = INK2)
  }
  bar(-0.075, col_probe, quantile(dens$probes, 0.98), "Probes"); bar(-0.15, col_gene, quantile(dens$genes, 0.98), "Genes")
  text(0.03, -0.20, "per 2 Mb window", cex = 0.45, col = INK2)
  dev.off()
}

## ---- 7. assemble on the fixed canvas -----------------------------------------------------------------------
top_h <- 0.25; g_w <- 0.63
tmp <- tempfile(fileext = ".png")
circos_png(tmp, round(FIG$w * g_w), round(FIG$h * (1 - top_h)))
gG <- rasterGrob(png::readPNG(tmp), interpolate = TRUE)
panels <- list(A = ggplotGrob(violin_panel("Female")), B = ggplotGrob(violin_panel("Male")),
               C = ggplotGrob(venn_panel("gene body")), D = ggplotGrob(venn_panel("promoter")),
               E = heat_panel("Female", FALSE), F = heat_panel("Male", TRUE), G = gG)
# x, y (bottom-left), width, height in canvas fractions
box <- list(A = c(0.00, 1 - top_h, 0.25, top_h), B = c(0.25, 1 - top_h, 0.25, top_h), C = c(0.50, 1 - top_h, 0.25, top_h), D = c(0.75, 1 - top_h, 0.25, top_h),
            G = c(0.00, 0, g_w, 1 - top_h), E = c(g_w, (1 - top_h) * 0.53, 1 - g_w, (1 - top_h) * 0.47), F = c(g_w, 0, 1 - g_w, (1 - top_h) * 0.53))
png(file.path(DIR$fig, "fig_dmr_composite.png"), FIG$w, FIG$h, res = FIG$res)
grid.newpage()
for (k in names(box)) {
  b <- box[[k]]
  pushViewport(viewport(x = b[1], y = b[2], width = b[3], height = b[4], just = c("left", "bottom")))
  grid.draw(panels[[k]])
  grid.text(k, x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"), just = c("left", "top"), gp = gpar(fontsize = 12, fontface = "bold", col = INK))
  popViewport()
}
dev.off()
logmsg("wrote FIGURE/fig_dmr_composite.png")
