#!/usr/bin/env Rscript
# 12_interaction_composite_figure.R -- DMP_interaction.png: genomic location, gene
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick); library(GenomicRanges) })
source(file.path(ROOT, "UTILITIES", "SCRIPT", "panel_cut.R"))   # cut_panels()
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"
update_geom_defaults("text", list(family = FONT))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) if (is.na(lab)) p else p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE)
tag <- function(p, l) p + labs(tag = l)

tab <- fread(file.path(DIR$tab, "DMP_sex_x_group_interaction.csv"))[adj_p < 0.05]
setorder(tab, p_value)
stopifnot(nrow(tab) == 16)
tab[is.na(gene), gene := ""]; tab[is.na(gene_region), gene_region := ""]
tab[, pos_mb := position / 1e6]

## cytobands (hg19, autosomes; Mb), as 10_interaction_region_direction_figure.R
data("hg19IdeogramCyto", package = "biovizBase", envir = environment())
cyto <- as.data.table(as.data.frame(hg19IdeogramCyto))[seqnames %in% paste0("chr", 1:22)]
cyto[, chr := as.integer(sub("chr", "", seqnames))]
cyto[, `:=`(start = start / 1e6, end = end / 1e6, gieStain = as.character(gieStain), name = as.character(name))]
stain_fill <- c(gneg = "white", gpos25 = "grey82", gpos50 = "grey58", gpos75 = "grey32", gpos100 = "black", gvar = "grey70", stalk = "grey88")
stopifnot(all(cyto[gieStain != "acen", gieStain] %in% names(stain_fill)))
tab[, cytoband := mapply(function(c, p) cyto[chr == c & start <= p & end >= p, name][1], chr, pos_mb)]
stopifnot(!anyNA(tab$cytoband))
tab[, cytoband := paste0(chr, cytoband)]
loc <- fread(file.path(DIR$tab, "interaction_cpg_locations.csv"))                       # written by script 10: must agree
stopifnot(identical(loc[match(tab$probe_id, probe_id), cytoband], tab$cytoband))

REGION_LEV <- c("Promoter (TSS1500, TSS200, 5'UTR, 1st exon)", "Gene body", "3'UTR", "Intergenic")
region_col <- setNames(c("#009E73", "#E69F00", "#CC79A7", "grey65"), REGION_LEV)
tab[, first_region := sub(";.*", "", gene_region)]
tab[, region_class := fifelse(gene_region == "", REGION_LEV[4], fifelse(first_region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"), REGION_LEV[1],
                      fifelse(first_region == "Body", REGION_LEV[2], fifelse(first_region == "3'UTR", REGION_LEV[3], NA_character_))))]
stopifnot(!anyNA(tab$region_class))
tab[, region_class := factor(region_class, levels = REGION_LEV)]
tab[, region_text := ifelse(gene_region == "", "Intergenic", gsub(";", "; ", gene_region, fixed = TRUE))]
tab[, short := ifelse(gene == "", probe_id, sub(";.*", "", gene))]
tab[, row_lab := short]                                                                # gene symbol, probe ID if intergenic (the table has both)
tab[, row_lab := factor(row_lab, levels = rev(row_lab))]                                # strongest CpG on top of c, d, e
dir_col <- c("Hypermethylated in RA" = "#B2182B", "Hypomethylated in RA" = "#2166AC")

TABLE_W_PT <- 590; TABLE_PT <- 7; TABLE_PAD_PT <- 9
table_panel <- function() {
  n <- nrow(tab); blank <- function(x) ifelse(is.na(x) | x == "", "-", x)
  cols <- list(probe = c("Probe ID", tab$probe_id), chr = c("Chr", as.character(tab$chr)), position = c("Position", fmt(tab$position)), cyto = c("Cytoband", tab$cytoband),
               gene = c("Gene", blank(tab$gene)), region = c("Gene region", blank(tab$gene_region)),
               dbf = c("Δβ Females", sprintf("%.3f", tab$delta_beta_females)), dbm = c("Δβ Males", sprintf("%.3f", tab$delta_beta_males)),
               dbmf = c("Δβ Males vs Females", sprintf("%.3f", tab$delta_beta_males_vs_females)),
               p = c("P", sprintf("%.2E", tab$p_value)), adj = c("Adj.P", sprintf("%.2E", tab$adj_p)), dom = c("Dominant sex", tab$dominant_sex))
  right <- names(cols) %in% c("dbf", "dbm", "dbmf", "p", "adj")                            # numeric columns are right-aligned
  tw <- function(x, bold = FALSE) systemfonts::shape_string(x, family = FONT, weight = if (bold) "bold" else "normal", size = TABLE_PT, res = 72)$metrics$width
  w  <- vapply(cols, function(v) max(tw(v[-1]), tw(v[1], TRUE)), 1)
  gap <- (TABLE_W_PT - 2 * TABLE_PAD_PT - sum(w)) / (length(w) - 1); stopifnot(gap > 6)     # 6 pt: below this the columns would touch
  x0 <- TABLE_PAD_PT + c(0, cumsum(w[-length(w)] + gap))
  ax <- ifelse(right, x0 + w, x0) / TABLE_W_PT; hj <- as.numeric(right)
  long <- rbindlist(lapply(seq_along(cols), function(k) data.table(x = ax[k], hjust = hj[k], y = n:1, lab = cols[[k]][-1])))
  head <- data.table(x = ax, hjust = hj, y = n + 1, lab = vapply(cols, `[`, "", 1))
  d <- data.table(y = n:1)
  ggplot() +
    geom_rect(data = d[seq(2, n, by = 2)], aes(ymin = y - 0.5, ymax = y + 0.5), xmin = 0, xmax = 1, fill = "grey96") +
    annotate("segment", x = 0, xend = 1, y = n + 0.5, yend = n + 0.5, linewidth = 0.4, colour = "grey35") +
    geom_text(data = long, aes(x = x, y = y, label = lab, hjust = hjust), size = TABLE_PT / .pt, colour = INK) +
    geom_text(data = head, aes(x = x, y = y, label = lab, hjust = hjust), size = TABLE_PT / .pt, fontface = "bold", colour = INK) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, n + 1.6), expand = c(0, 0)) +
    th + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
}

ideogram_layers <- function(place, W, outline = .4) {
  cy <- copy(cyto); cy[, c("x", "yoff") := place(chr)]
  bands <- cy[gieStain != "acen"]
  ac <- cy[gieStain == "acen", .(a1 = min(start), mid = min(end), a2 = max(end), x = x[1], yoff = yoff[1]), by = chr]     # centromere: two triangles meeting at their boundary
  tri <- rbind(ac[, .(part = 1, px = c(x - W, x + W, x), py = c(a1, a1, mid) + yoff), by = chr], ac[, .(part = 2, px = c(x, x + W, x - W), py = c(mid, a2, a2) + yoff), by = chr])
  tri[, grp := paste(chr, part)]
  ends <- cy[, .(y0 = min(start), y1 = max(end), x = x[1], yoff = yoff[1]), by = chr]
  arms <- merge(ends, ac[, .(chr, a1, a2)], by = "chr")
  arms <- rbind(arms[, .(x, ymin = y0 + yoff, ymax = a1 + yoff)], arms[, .(x, ymin = a2 + yoff, ymax = y1 + yoff)])
  list(ends = ends, layers = list(
    geom_rect(data = bands, aes(xmin = x - W, xmax = x + W, ymin = start + yoff, ymax = end + yoff), fill = stain_fill[bands$gieStain], colour = NA),
    geom_polygon(data = tri, aes(px, py, group = grp), fill = "grey45", colour = "black", linewidth = outline * .75),
    geom_rect(data = arms, aes(xmin = x - W, xmax = x + W, ymin = ymin, ymax = ymax), fill = NA, colour = "black", linewidth = outline)))
}
cpg_lines <- function(d, W, over = .05) list(
  geom_segment(data = d, aes(x = x - W - over, xend = x + W + over, y = pos_mb + yoff, yend = pos_mb + yoff), colour = "white", linewidth = 1.5),
  geom_segment(data = d, aes(x = x - W - over, xend = x + W + over, y = pos_mb + yoff, yend = pos_mb + yoff), colour = "black", linewidth = .6))
ideogram_panel <- function() {
  WA <- .14; placeA <- function(chr) list(x = chr, yoff = 0)
  idA <- ideogram_layers(placeA, WA, outline = .3)
  a <- copy(tab); a[, c("x", "yoff") := placeA(chr)]
  a[, up := .N > 1 & pos_mb == min(pos_mb), by = chr]                                        # two CpGs on a chromosome: the upper label runs upwards
  kx <- 13.5; kx2 <- 18.9; ty <- 134
  key_r <- data.table(y = c(156, 178, 196, 214), lab = c("Promoter (TSS1500, TSS200,\n5'UTR, 1st exon)", "Gene body", "3'UTR", "Intergenic"), fill = unname(region_col))
  key_d <- data.table(y = c(156, 174), lab = names(dir_col), fill = unname(dir_col))
  key_s <- data.table(y = c(214, 232), lab = c("Females", "Males"), shape = c(21, 24))
  ggplot() + idA$layers + cpg_lines(a, WA, over = .06) +
    geom_point(data = a, aes(x + WA + .17, pos_mb, fill = region_class), shape = 21, size = 2.3, colour = "black", stroke = .35, show.legend = FALSE) +
    geom_text(data = a[up == FALSE], aes(x + WA + .40, pos_mb - 4, label = short), angle = 90, hjust = 1, vjust = .5, size = TXT * 0.82) +
    geom_text(data = a[up == TRUE],  aes(x + WA + .40, pos_mb + 4, label = short), angle = 90, hjust = 0, vjust = .5, size = TXT * 0.82) +
    geom_text(data = idA$ends, aes(x, -9, label = chr), fontface = "bold", size = TXT * 0.95) +
    annotate("text", x = kx - .1, y = ty, label = "Gene region (marker and c)", hjust = 0, fontface = "bold", size = TXT * 0.85) +
    geom_point(data = key_r, aes(kx, y), shape = 21, fill = key_r$fill, colour = "black", stroke = .35, size = 2.3) +
    geom_text(data = key_r, aes(kx + .3, y, label = lab), hjust = 0, lineheight = .85, size = TXT * 0.85) +
    annotate("text", x = kx2 - .1, y = ty, label = "Direction in RA (fill in d)", hjust = 0, fontface = "bold", size = TXT * 0.85) +
    geom_point(data = key_d, aes(kx2, y), shape = 22, fill = key_d$fill, colour = "grey15", stroke = .3, size = 2.6) +
    geom_text(data = key_d, aes(kx2 + .3, y, label = lab), hjust = 0, size = TXT * 0.85) +
    annotate("text", x = kx2 - .1, y = 195, label = "Sex (shape in d)", hjust = 0, fontface = "bold", size = TXT * 0.85) +
    geom_point(data = key_s, aes(kx2, y), shape = key_s$shape, fill = "white", colour = "grey15", stroke = .4, size = 2.4) +
    geom_text(data = key_s, aes(kx2 + .3, y, label = lab), hjust = 0, size = TXT * 0.85) +
    scale_fill_manual(values = region_col, drop = FALSE) +
    scale_x_continuous(limits = c(.4, 22.9), expand = c(0, 0)) +
    scale_y_reverse(breaks = seq(0, 250, 50), expand = expansion(mult = c(.03, .02))) +
    labs(x = NULL, y = "Position (Mb, hg19)") + th +
    theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
}

no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
p_tiles <- ggplot(tab, aes(1, row_lab, fill = region_class)) +
  geom_tile(colour = "white", linewidth = .8) + geom_text(aes(label = region_text), size = TXT * 0.85) +
  scale_fill_manual(values = region_col, drop = FALSE, guide = "none") + scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text.y = element_text(size = BASE - 2, colour = "grey10"))
long <- melt(tab, id.vars = "row_lab", measure.vars = c("delta_beta_females", "delta_beta_males"), variable.name = "sex", value.name = "dbeta")
long[, sex := factor(ifelse(sex == "delta_beta_females", "Females", "Males"), levels = c("Females", "Males"))]
long[, direction := factor(ifelse(dbeta > 0, "Hypermethylated in RA", "Hypomethylated in RA"), levels = names(dir_col))]
p_dumb <- ggplot(long, aes(dbeta, row_lab)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = .4) +
  geom_segment(data = tab, aes(x = delta_beta_females, xend = delta_beta_males, y = row_lab, yend = row_lab), colour = "grey70", linewidth = .6) +
  geom_point(aes(shape = sex, fill = direction), size = 2.6, colour = "grey15", stroke = .3) +
  scale_shape_manual(values = c(Females = 21, Males = 24), guide = "none") + scale_fill_manual(values = dir_col, guide = "none") +
  labs(x = expression(Delta * beta ~ "(RA - Control)"), y = NULL) + th + no_y
p_bar <- ggplot(tab, aes(-log10(p_value), row_lab)) +
  geom_col(fill = "grey55", width = .62) + geom_text(aes(label = sprintf("%.2E", adj_p)), hjust = -.12, size = TXT * 0.85) +
  scale_x_continuous(expand = expansion(mult = c(0, .34))) +
  labs(x = expression(-log[10] ~ "(interaction P)"), y = NULL) + th + no_y + theme(panel.grid.major.y = element_blank())

STRIP <- c(NA_character_, "Genomic location (hg19) and gene region of each CpG",
           "Gene region", "Δβ (RA - Control) within each sex", "Interaction P (bar label: adjusted P)")
ttl_theme <- theme(plot.margin = margin(2, 2, 2, 2))            # no figure title: the caption carries it
DESIGN <- "AAA\nBBB\nCDE"
build_figure <- function() {
  pn <- Map(function(p, s, l) tag(boxed(p, s), l), list(table_panel(), ideogram_panel(), p_tiles, p_dumb, p_bar), STRIP, letters[1:5]); names(pn) <- LETTERS[1:5]
  wrap_plots(pn, design = DESIGN, widths = rep(1, 3), heights = rep(1, 3)) + plot_annotation(theme = ttl_theme)
}

render <- function(fig, w_px, h_px) {
  f <- tempfile(fileext = ".png")
  ggsave(f, fig, width = w_px / FIG$res, height = h_px / FIG$res, dpi = FIG$res, bg = "white", device = ragg::agg_png)
  image_trim(image_read(f))
}
box_edges <- function(im) {
  r <- image_data(image_convert(im, colorspace = "gray"), "gray")
  a <- matrix(as.integer(r[1, , ]), nrow = dim(r)[2]) < 140
  run <- apply(a, 1, function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L })
  x <- which(run > 0.5 * max(run)); c(left = min(x), right = max(x), width = nrow(a))   # box borders are the longest dark vertical runs
}
w0 <- FIG$w - 2 * MARGIN_PX; h0 <- FIG$h - 2 * MARGIN_PX
for (outer in 1:4) {
  fig <- build_figure(); dw <- w0; dh <- h0
  for (pass in 1:4) {
    im <- render(fig, dw, dh); ii <- image_info(im); e <- box_edges(im)
    gut_l <- e[["left"]] - 1; gut_r <- e[["width"]] - e[["right"]]
    tw <- FIG$w - 2 * MARGIN_PX - (gut_l - gut_r)
    if (abs(ii$width - tw) <= 1 && abs(ii$height - h0) <= 1) break
    dw <- dw + (tw - ii$width); dh <- dh + (h0 - ii$height)
  }
  box_pt <- (e[["right"]] - e[["left"]] + 1) * 72 / FIG$res
  log(sprintf("table box %.1f pt wide (layout assumed %.1f pt)", box_pt, TABLE_W_PT))
  if (abs(box_pt - TABLE_W_PT) <= 1.5) break
  TABLE_W_PT <- box_pt
}
stopifnot(abs(ii$width - tw) <= 2, abs(ii$height - h0) <= 2)
off_x <- round((FIG$w - (e[["right"]] - e[["left"]] + 1)) / 2) - e[["left"]] + 1
off_y <- (FIG$h - ii$height) %/% 2
out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
outdir <- file.path(DIR$fig, "DMP_interaction"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
path <- file.path(outdir, "DMP_interaction.png")
image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
            off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
pf <- cut_panels(out, DESIGN, c(A = "DMP_interaction_a_table", B = "DMP_interaction_b_ideogram", C = "DMP_interaction_c_gene_region",
                                D = "DMP_interaction_d_delta_beta", E = "DMP_interaction_e_interaction_p"), outdir, title = FALSE, bare = "A")
log(sprintf("wrote %d panels of DMP_interaction.png to DMP_interaction/: %s", length(pf), paste(sub("\\.png$", "", basename(pf)), collapse = ", ")))
xl <- file.path(DIR$tab, "DMP_sex_x_group_interaction.xlsx")
stopifnot("workbook missing: run 06_dmp_top_probe_tables.R first" = file.exists(xl))
file.copy(xl, outdir, overwrite = TRUE); log("copied DMP_sex_x_group_interaction.xlsx to DMP_interaction/")
cat("DONE\n")
