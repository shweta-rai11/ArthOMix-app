#!/usr/bin/env Rscript
# 10_interaction_region_direction_figure.R -- where the sex x group interaction
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(GenomicRanges)})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

tab <- fread(file.path(DIR$tab, "DMP_sex_x_group_interaction.csv"))[adj_p < 0.05]
setorder(tab, p_value)
tab[is.na(gene), gene := ""]; tab[is.na(gene_region), gene_region := ""]
tab[, pos_mb := position / 1e6]

## ---- cytobands (hg19, autosomes; Mb) ---------------------------------------------------
data("hg19IdeogramCyto", package = "biovizBase", envir = environment())
cyto <- as.data.table(as.data.frame(hg19IdeogramCyto))[seqnames %in% paste0("chr", 1:22)]
cyto[, chr := as.integer(sub("chr", "", seqnames))]
cyto[, `:=`(start = start / 1e6, end = end / 1e6, gieStain = as.character(gieStain), name = as.character(name))]
stain_fill <- c(gneg = "white", gpos25 = "grey82", gpos50 = "grey58", gpos75 = "grey32", gpos100 = "black",
                gvar = "grey70", stalk = "grey88")
stopifnot(all(cyto[gieStain != "acen", gieStain] %in% names(stain_fill)))
tab[, cytoband := mapply(function(c, p) cyto[chr == c & start <= p & end >= p, name][1], chr, pos_mb)]
stopifnot(!anyNA(tab$cytoband))
tab[, cytoband := paste0(chr, cytoband)]

## ---- gene-region class ------------------------------------------------------------
REGION_LEV <- c("Promoter (TSS1500, TSS200, 5'UTR, 1st exon)", "Gene body", "3'UTR", "Intergenic")
region_col <- setNames(c("#009E73", "#E69F00", "#CC79A7", "grey65"), REGION_LEV)
tab[, first_region := sub(";.*", "", gene_region)]
tab[, region_class := fifelse(gene_region == "", REGION_LEV[4],
                      fifelse(first_region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"), REGION_LEV[1],
                      fifelse(first_region == "Body", REGION_LEV[2],
                      fifelse(first_region == "3'UTR", REGION_LEV[3], NA_character_))))]
stopifnot(!anyNA(tab$region_class))
tab[, region_class := factor(region_class, levels = REGION_LEV)]
tab[, region_text := ifelse(gene_region == "", "Intergenic", gsub(";", "; ", gene_region, fixed = TRUE))]

tab[, short := ifelse(gene == "", probe_id, sub(";.*", "", gene))]
tab[, row_lab := sprintf("%s\nchr%s:%s (%s)", ifelse(gene == "", probe_id, paste(sub(";.*", "", gene), probe_id)),
                         chr, format(position, big.mark = ",", trim = TRUE), cytoband)]
tab[, row_lab := factor(row_lab, levels = rev(row_lab))]              # strongest CpG on top

## ---- ideogram layers for a given placement of the chromosomes ---------------------------
ideogram_layers <- function(place, W, outline = .4) {
  cy <- copy(cyto); cy[, c("x", "yoff") := place(chr)]
  bands <- cy[gieStain != "acen"]
  ## centromere: the two acen bands as triangles meeting at their shared boundary
  ac <- cy[gieStain == "acen", .(a1 = min(start), mid = min(end), a2 = max(end), x = x[1], yoff = yoff[1]), by = chr]
  tri <- rbind(ac[, .(part = 1, px = c(x - W, x + W, x), py = c(a1, a1, mid) + yoff), by = chr],
               ac[, .(part = 2, px = c(x, x + W, x - W), py = c(mid, a2, a2) + yoff), by = chr])
  tri[, grp := paste(chr, part)]
  ## arm outlines (p arm above the centromere, q arm below)
  ends <- cy[, .(y0 = min(start), y1 = max(end), x = x[1], yoff = yoff[1]), by = chr]
  arms <- merge(ends, ac[, .(chr, a1, a2)], by = "chr")
  arms <- rbind(arms[, .(x, ymin = y0 + yoff, ymax = a1 + yoff)], arms[, .(x, ymin = a2 + yoff, ymax = y1 + yoff)])
  list(ends = ends, layers = list(
    geom_rect(data = bands, aes(xmin = x - W, xmax = x + W, ymin = start + yoff, ymax = end + yoff), fill = stain_fill[bands$gieStain], colour = NA),
    geom_polygon(data = tri, aes(px, py, group = grp), fill = "grey45", colour = "black", linewidth = outline * .75),
    geom_rect(data = arms, aes(xmin = x - W, xmax = x + W, ymin = ymin, ymax = ymax), fill = NA, colour = "black", linewidth = outline)))
}
## a CpG position: a line across the chromosome (white under black, so it shows on dark bands too)
cpg_lines <- function(d, W, over = .05) list(
  geom_segment(data = d, aes(x = x - W - over, xend = x + W + over, y = pos_mb + yoff, yend = pos_mb + yoff), colour = "white", linewidth = 1.5),
  geom_segment(data = d, aes(x = x - W - over, xend = x + W + over, y = pos_mb + yoff, yend = pos_mb + yoff), colour = "black", linewidth = .6))

## ---- a) ideogram, one row ---------------------------------------------------------------------
WA <- .14
placeA <- function(chr) list(x = chr, yoff = 0)
idA <- ideogram_layers(placeA, WA, outline = .3)
a <- copy(tab); a[, c("x", "yoff") := placeA(chr)]
a[, up := .N > 1 & pos_mb == min(pos_mb), by = chr]
pA <- ggplot() + idA$layers + cpg_lines(a, WA, over = .06) +
  # no legend here: panel b's tile legend carries the same gene-region colours
  geom_point(data = a, aes(x + WA + .17, pos_mb, fill = region_class), shape = 21, size = 2.3, colour = "black", stroke = .35, show.legend = FALSE) +
  geom_text(data = a[up == FALSE], aes(x + WA + .40, pos_mb - 4, label = short), angle = 90, hjust = 1, vjust = .5, size = 2.55) +
  geom_text(data = a[up == TRUE],  aes(x + WA + .40, pos_mb + 4, label = short), angle = 90, hjust = 0, vjust = .5, size = 2.55) +
  geom_text(data = idA$ends, aes(x, -9, label = chr), fontface = "bold", size = 3) +
  scale_fill_manual(values = region_col, drop = FALSE, name = "Gene region") +
  scale_x_continuous(limits = c(.4, 22.9), expand = c(0, 0)) +
  scale_y_reverse(breaks = seq(0, 250, 50), expand = expansion(mult = c(.03, .02))) +
  labs(x = NULL, y = "Position (Mb, hg19)") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.line.y = element_line(linewidth = .35),
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

## ---- b) gene region per CpG -------------------------------------------------------------
pB <- ggplot(tab, aes(1, row_lab, fill = region_class)) +
  geom_tile(colour = "white", linewidth = .8) +
  geom_text(aes(label = region_text), size = 2.6) +
  scale_fill_manual(values = region_col, drop = FALSE, name = "Gene region") +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Gene region", y = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
        axis.text.y = element_text(size = 7.5, lineheight = .9, colour = "grey10"))

## ---- c) Delta-beta within each sex, coloured by direction ------------------------------
long <- melt(tab, id.vars = c("row_lab"), measure.vars = c("delta_beta_females", "delta_beta_males"),
             variable.name = "sex", value.name = "dbeta")
long[, sex := factor(ifelse(sex == "delta_beta_females", "Females", "Males"), levels = c("Females", "Males"))]
long[, direction := factor(ifelse(dbeta > 0, "Hypermethylated in RA", "Hypomethylated in RA"),
                           levels = c("Hypermethylated in RA", "Hypomethylated in RA"))]
dir_col <- c("Hypermethylated in RA" = "#B2182B", "Hypomethylated in RA" = "#2166AC")
pC <- ggplot(long, aes(dbeta, row_lab)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = .4) +
  geom_segment(data = tab, aes(x = delta_beta_females, xend = delta_beta_males, y = row_lab, yend = row_lab), colour = "grey70", linewidth = .6) +
  geom_point(aes(shape = sex, fill = direction), size = 2.8, colour = "grey15", stroke = .3) +
  scale_shape_manual(values = c(Females = 21, Males = 24), name = NULL) +
  scale_fill_manual(values = dir_col, name = NULL, guide = guide_legend(override.aes = list(shape = 22, size = 3.5))) +
  labs(x = expression(Delta * beta ~ "(RA - Control) within each sex"), y = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.minor = element_blank())

## ---- d) interaction P value ------------------------------------------------------------------
pD <- ggplot(tab, aes(-log10(p_value), row_lab)) +
  geom_col(fill = "grey55", width = .62) +
  geom_text(aes(label = sprintf("%.2E", adj_p)), hjust = -.12, size = 2.5) +
  scale_x_continuous(expand = expansion(mult = c(0, .32))) +
  labs(x = expression(-log[10] ~ "(interaction P)"), y = NULL) +              # bar labels = adjusted P-value (caption)
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

g <- pA / (pB + pC + pD + plot_layout(widths = c(.9, 3, 2.2))) +
  plot_layout(heights = c(1.15, 1.7), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 12), legend.position = "bottom", legend.box = "vertical",
        legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 8.5), legend.title = element_text(size = 9))
out <- file.path(DIR$fig, "fig_interaction_region_direction_summary.png")
ggsave(out, g, width = 11, height = 11.6, dpi = 300, bg = "white")

## ---- stand-alone black-and-white ideogram, three rows -------------------------------------
Y_OFF <- c(0, 278, 448); WI <- .13
placeI <- function(chr) { r <- ifelse(chr <= 8, 1, ifelse(chr <= 16, 2, 3))
  list(x = ifelse(r == 1, chr, ifelse(r == 2, chr - 8, chr - 15)), yoff = Y_OFF[r]) }
idI <- ideogram_layers(placeI, WI)
ideo <- copy(tab); ideo[, c("x", "yoff") := placeI(chr)]
ideo[, region_short := factor(sub(" \\(.*", "", as.character(region_class)), levels = c("Promoter", "Gene body", "3'UTR", "Intergenic"))]
ideo[, lab := paste0(short, "\n", cytoband)]
shape_val <- c(Promoter = 17, `Gene body` = 16, `3'UTR` = 15, Intergenic = 1)

gI <- ggplot() + idI$layers + cpg_lines(ideo, WI) +
  geom_point(data = ideo, aes(x + WI + .11, pos_mb + yoff, shape = region_short), size = 2.6, colour = "black", stroke = .6) +
  geom_text_repel(data = ideo, aes(x + WI + .19, pos_mb + yoff, label = lab), seed = 1, size = 2.7, lineheight = .85, hjust = 0,
                  direction = "y", nudge_x = .02, segment.colour = "grey40", segment.size = .2, min.segment.length = .4,
                  box.padding = .12, point.padding = 0) +
  geom_text(data = idI$ends, aes(x, yoff - 8, label = chr), fontface = "bold", size = 3.4) +
  ## scale bar
  annotate("segment", x = 8.2, xend = 8.2, y = Y_OFF[3], yend = Y_OFF[3] + 50, linewidth = .5) +
  annotate("segment", x = 8.14, xend = 8.26, y = c(Y_OFF[3], Y_OFF[3] + 50), yend = c(Y_OFF[3], Y_OFF[3] + 50), linewidth = .5) +
  annotate("text", x = 8.32, y = Y_OFF[3] + 25, label = "50 Mb", hjust = 0, size = 3) +
  scale_shape_manual(values = shape_val, drop = FALSE, name = "Location of the CpG") +
  scale_y_reverse(expand = expansion(mult = c(.02, .02))) +
  scale_x_continuous(limits = c(.7, 9.1), expand = c(0, 0)) +
  theme_void(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_text(size = 9.5, face = "bold"), legend.text = element_text(size = 9.5),
        plot.margin = margin(8, 8, 6, 8))
outI <- file.path(DIR$fig, "fig_interaction_chromosome_ideogram.png")
ggsave(outI, gI, width = 10, height = 11.5, dpi = 300, bg = "white")
fwrite(ideo[, .(probe_id, gene, chr, position, cytoband, gene_region, region_class = as.character(region_short),
                delta_beta_females, delta_beta_males, p_value, adj_p)], file.path(DIR$tab, "interaction_cpg_locations.csv"))
log("wrote", basename(outI), "and interaction_cpg_locations.csv")

## ---- counts quoted in the text ------------------------------------------------------------------
cnt <- rbind(
  tab[, .(what = "gene region", level = as.character(region_class))][, .N, by = .(what, level)],
  long[, .(what = paste("direction,", tolower(sex)), level = as.character(direction))][, .N, by = .(what, level)],
  tab[, .(what = "direction, females vs males",
          level = ifelse(sign(delta_beta_females) == sign(delta_beta_males), "same direction in both sexes", "opposite directions"))][, .N, by = .(what, level)])
print(cnt)
fwrite(cnt, file.path(DIR$tab, "interaction_region_direction_counts.csv"))
log("wrote", basename(out), "and interaction_region_direction_counts.csv")
cat("DONE\n")
