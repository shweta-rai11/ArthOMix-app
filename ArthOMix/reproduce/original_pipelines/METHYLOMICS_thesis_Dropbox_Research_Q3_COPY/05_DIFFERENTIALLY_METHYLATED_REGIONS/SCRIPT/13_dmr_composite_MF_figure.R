#!/usr/bin/env Rscript
# 13_dmr_composite_MF_figure.R -- Diff_meth_region_M_F.png: the sex-stratified
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(magick); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B"); COL_GROUP <- c(Control = "#0072B2", RA = "#D55E00")
P_SUGGESTIVE <- 1e-3
DIRS <- c("Hyper in RA", "Hypo in RA"); DIR_LAB <- c("Hyper in RA" = "Hyper\nin RA", "Hypo in RA" = "Hypo\nin RA")
update_geom_defaults("text", list(family = FONT)); update_geom_defaults("text_repel", list(family = FONT))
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

full <- rbindlist(lapply(c(Female = "female", Male = "male"), function(s) fread(file.path(DIR$tab, sprintf("dmrff_%s_full.csv", s)))), idcol = "Sex")
full[, `:=`(direction = factor(ifelse(z > 0, DIRS[1], DIRS[2]), levels = DIRS), is_dmr = q_bh_alltests < 0.05,
            id = sprintf("%s:%s:%d-%d", Sex, chr, start, end))]
n_cand <- full[, .N, by = Sex]; stopifnot(n_cand[Sex == "Female", N] == 1685, n_cand[Sex == "Male", N] == 1614)   # the counts of the caption
N_SAMPLES <- c(Female = 345, Male = 138)
data("probe.features", package = "ChAMPdata", envir = environment()); pf <- get("probe.features")

dmr <- full[is_dmr == TRUE][order(factor(Sex, levels = c("Female", "Male")), p_region)]
stopifnot(nrow(dmr) == 9)
cgi_lab <- c(island = "Island", shore = "Shore", shelf = "Shelf", opensea = "Open sea")
join_unique <- function(x) { u <- unique(x[!is.na(x) & x != ""]); s <- paste(u, collapse = "; "); s }
ann <- rbindlist(lapply(seq_len(nrow(dmr)), function(i) { k <- strsplit(dmr$cpgs[i], ";")[[1]]
  cg <- join_unique(cgi_lab[as.character(pf[k, "cgi"])]); cg <- paste0(toupper(substr(cg, 1, 1)), tolower(substring(cg, 2)))   # "Shore; island", as in Table 3.7b
  data.table(id = dmr$id[i], gene_region = join_unique(as.character(pf[k, "feature"])), cgi = cg) }))
means <- dcast(fread(file.path(DIR$tab, "dmrff_dmr_adjusted_group_means.csv")), panel ~ group, value.var = "mean_adj_beta")
dmr <- merge(dmr, ann, by = "id", sort = FALSE)
dmr[, panel := id]
dmr <- merge(dmr, means, by = "panel", sort = FALSE)
stopifnot(nrow(dmr) == 9, !anyNA(dmr$Control))

TABLE_W_PT <- 600; TABLE_PT <- 6.5; TABLE_PAD_PT <- 9
table_panel <- function() {
  n <- nrow(dmr)
  cols <- list(sex = c("Stratum", dmr$Sex), region = c("Region (hg19)", sprintf("%s:%s-%s", dmr$chr, fmt(dmr$start), fmt(dmr$end))), ncpg = c("CpGs", dmr$n_cpgs),
               gene = c("Gene", sub(";.*", "", dmr$genes)), greg = c("Gene region", dmr$gene_region), cgi = c("CpG-island\ncontext", dmr$cgi),
               mc = c("Adj. meth.\ncontrols", sprintf("%.3f", dmr$Control)), mr = c("Adj. meth.\nRA", sprintf("%.3f", dmr$RA)),
               z = c("z", sprintf("%.2f", dmr$z)), p = c("Region p", sprintf("%.1E", dmr$p_region)), bonf = c("Bonferroni p", sprintf("%.3f", dmr$p_bonferroni)),
               fdr = c("FDR", sprintf("%.3f", dmr$q_bh_alltests)))
  right <- names(cols) %in% c("mc", "mr", "z", "p", "bonf", "fdr")                        # numeric columns are right-aligned
  tw <- function(x, bold = FALSE) max(systemfonts::shape_string(unlist(strsplit(x, "\n")), family = FONT, weight = if (bold) "bold" else "normal", size = TABLE_PT, res = 72)$metrics$width)
  w  <- vapply(cols, function(v) max(tw(as.character(v[-1])), tw(v[1], TRUE)), 1)
  gap <- (TABLE_W_PT - 2 * TABLE_PAD_PT - sum(w)) / (length(w) - 1); stopifnot(gap > 6)     # 6 pt: below this the columns would touch
  x0 <- TABLE_PAD_PT + c(0, cumsum(w[-length(w)] + gap))
  ax <- ifelse(right, x0 + w, x0) / TABLE_W_PT; hj <- as.numeric(right)
  long <- rbindlist(lapply(seq_along(cols), function(k) data.table(x = ax[k], hjust = hj[k], y = n:1, lab = as.character(cols[[k]][-1]))))
  head <- data.table(x = ax, hjust = hj, y = n + 1.35, lab = vapply(cols, `[`, "", 1))
  d <- data.table(y = n:1)
  ggplot() +
    geom_rect(data = d[seq(2, n, by = 2)], aes(ymin = y - 0.5, ymax = y + 0.5), xmin = 0, xmax = 1, fill = "grey96") +
    annotate("segment", x = 0, xend = 1, y = n + 0.55, yend = n + 0.55, linewidth = 0.4, colour = "grey35") +
    geom_text(data = long, aes(x = x, y = y, label = lab, hjust = hjust), size = TABLE_PT / .pt, colour = INK) +
    geom_text(data = head, aes(x = x, y = y, label = lab, hjust = hjust), size = TABLE_PT / .pt, fontface = "bold", colour = INK, lineheight = 0.9) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, n + 2.2), expand = c(0, 0)) +
    th + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
}

HG19 <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431, 135534747,
          135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520, 48129895, 51304566)
OFFSET <- c(0, cumsum(as.numeric(HG19)))[1:22] / 1e6; MB <- HG19 / 1e6; TOTAL <- sum(MB)                         # Mb
MHC <- c(28477797, 33448354) / 1e6
CHR_LAB <- c(1, 3, 5, 7, 9, 11, 14, 17, 21)                                                                       # not every chromosome fits one box
mh <- full[, chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))][!is.na(chr_num) & chr_num >= 1 & chr_num <= 22]
mh[, `:=`(x = OFFSET[chr_num] + (start + end) / 2e6, y = -log10(p_region), cex = pmin(0.35 + 0.16 * log2(pmax(n_cpgs, 1)), 1.4))]
mh[, col := ifelse(chr_num %% 2 == 1, "grey35", "steelblue4")]
thr <- mh[, .(bonf = -log10(0.05 / number.tests[1]), fdr = -log10(max(p_region[is_dmr]))), by = Sex]
YMAX <- max(mh$y, thr$bonf) * 1.95                                                                                # one y-axis for both strata; the top holds the labels
lab_layer <- function(lab, th_) {
  common <- list(fontface = "italic", size = TXT * 0.75, seed = 1, max.overlaps = Inf, bg.colour = "white", bg.r = 0.1, segment.colour = "grey50", segment.size = 0.25,
                 min.segment.length = 0, box.padding = 0.2, max.iter = 50000, ylim = c(th_$fdr + 0.9, YMAX * 0.985))
  if (nrow(lab) > 4) {
    lab <- lab[order(x)]; slots <- YMAX * 0.955 - (seq_len(nrow(lab)) - 1) * 1.12
    do.call(geom_text_repel, c(list(data = lab, mapping = aes(x, y, label = gene), hjust = 1, direction = "both", nudge_x = TOTAL - 12 - lab$x, nudge_y = slots - lab$y,
                                    force = 0, force_pull = 0, xlim = c(NA, TOTAL)), common))
  }
  else do.call(geom_text_repel, c(list(data = lab, mapping = aes(x, y, label = gene), direction = "both", nudge_y = 1.6, force = 6, xlim = c(0, TOTAL)), common))
}
manhattan <- function(sx, key = FALSE) {
  d <- mh[Sex == sx]; th_ <- thr[Sex == sx]
  lab <- d[is_dmr == TRUE][, gene := sub(";.*$", "", genes)][gene != ""]
  p <- ggplot() +
    annotate("rect", xmin = OFFSET[6] + MHC[1], xmax = OFFSET[6] + MHC[2], ymin = 0, ymax = Inf, fill = "goldenrod1", alpha = 0.25) +
    geom_vline(xintercept = OFFSET[-1], colour = "grey85", linewidth = 0.12) +
    geom_point(data = d[is_dmr == FALSE], aes(x, y, size = cex, colour = col), alpha = 0.35, stroke = 0) +
    geom_hline(yintercept = th_$bonf, linetype = 2, colour = "firebrick", linewidth = 0.4) +
    geom_hline(yintercept = th_$fdr, linetype = 3, colour = "grey25", linewidth = 0.5) +
    geom_point(data = d[is_dmr == TRUE], aes(x, y), colour = "firebrick", size = 1.9, stroke = 0) +
    lab_layer(lab, th_) +
    scale_colour_identity() + scale_size_continuous(range = c(0.35, 1.7), guide = "none") +
    scale_x_continuous(breaks = OFFSET[CHR_LAB] + MB[CHR_LAB] / 2, labels = CHR_LAB, expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, TOTAL), ylim = c(0, YMAX), expand = FALSE) +
    scale_y_continuous(breaks = seq(0, 8, 2)) + labs(x = "Chromosome (hg19)", y = expression(-log[10] ~ "(region" ~ italic(p) * ")")) + th +
    theme(panel.grid.major = element_blank(), axis.text.x = element_text(size = BASE - 2.5))
  if (key) {                                                                                                     # key in the empty upper left of the male panel
    ky <- YMAX * c(0.95, 0.86, 0.77, 0.68); kx <- 40; sc <- TOTAL
    p <- p + geom_point(aes(x = kx + 60, y = ky[1]), colour = "firebrick", size = 1.6) + annotate("text", x = kx + 170, y = ky[1], label = "DMR (BH q < 0.05)", hjust = 0, size = TXT * 0.8) +
      annotate("segment", x = kx, xend = kx + 120, y = ky[2], yend = ky[2], linetype = 2, colour = "firebrick", linewidth = 0.4) + annotate("text", x = kx + 170, y = ky[2], label = "Bonferroni p = 0.05", hjust = 0, size = TXT * 0.8) +
      annotate("segment", x = kx, xend = kx + 120, y = ky[3], yend = ky[3], linetype = 3, colour = "grey25", linewidth = 0.5) + annotate("text", x = kx + 170, y = ky[3], label = "BH q = 0.05", hjust = 0, size = TXT * 0.8) +
      annotate("rect", xmin = kx, xmax = kx + 120, ymin = ky[4] - YMAX * 0.025, ymax = ky[4] + YMAX * 0.025, fill = "goldenrod1", alpha = 0.5) + annotate("text", x = kx + 170, y = ky[4], label = "extended MHC", hjust = 0, size = TXT * 0.8)
  }
  p
}

reg <- full[n_cpgs >= 2 & p_region < P_SUGGESTIVE]
cnt <- reg[, .N, by = .(Sex, direction)]
chk <- fread(file.path(DIR$tab, "dmrff_hyper_hypo_summary.csv"))                           # the counts drawn must be those of the saved summary
stopifnot(all(merge(cnt, chk, by.x = c("Sex", "direction"), by.y = c("Sex", "direction"))[, N == n_regions]))
sex_key <- function() list(annotate("rect", xmin = c(2.02, 2.02), xmax = c(2.12, 2.12), ymin = max(cnt$N) * c(0.98, 0.86), ymax = max(cnt$N) * c(1.06, 0.94), fill = COL_SEX, colour = "black", linewidth = 0.25),
                            annotate("text", x = 2.18, y = max(cnt$N) * c(1.02, 0.90), label = c("Female", "Male"), hjust = 0, size = TXT * 0.85))
p_count <- ggplot(cnt, aes(direction, N, fill = Sex)) + geom_col(position = position_dodge(0.72), width = 0.62, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = N), position = position_dodge(0.72), vjust = -0.5, size = TXT * 0.85) + sex_key() +
  scale_fill_manual(values = COL_SEX, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + scale_x_discrete(labels = DIR_LAB) + coord_cartesian(xlim = c(0.5, 2.9)) +
  labs(x = NULL, y = "Number of regions") + th + theme(panel.grid.major.x = element_blank())
whisk <- range(reg[, boxplot.stats(mean_dbeta)$stats[c(1, 5)], by = .(Sex, direction)]$V1) * 1.1        # whisker range; outliers are not drawn
p_dbeta <- ggplot(reg, aes(direction, mean_dbeta, fill = Sex, colour = Sex)) + geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  stat_boxplot(geom = "errorbar", width = 0.27, linewidth = 0.35, position = position_dodge(0.75)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.35, alpha = 0.55, position = position_dodge(0.75)) +
  scale_fill_manual(values = COL_SEX, guide = "none") + scale_colour_manual(values = COL_SEX, guide = "none") + scale_x_discrete(labels = DIR_LAB) + coord_cartesian(ylim = whisk) +
  labs(x = NULL, y = expression(Delta * beta ~ "(RA - Control)")) + th + theme(panel.grid.major.x = element_blank())
cpg_long <- reg[, .(cpg = unlist(strsplit(cpgs, ";"))), by = .(Sex, id, direction)]
cpg_long[, gene := as.character(pf[cpg, "gene"])]
gs <- rbindlist(lapply(DIRS, function(dr) {
  g <- cpg_long[direction == dr & !is.na(gene) & gene != ""]; a <- unique(g[Sex == "Female", gene]); b <- unique(g[Sex == "Male", gene])
  log(sprintf("%s genes: female only %d, both %d, male only %d", dr, length(setdiff(a, b)), length(intersect(a, b)), length(setdiff(b, a))))
  data.table(direction = dr, set = c("Female\nonly", "Both\nsexes", "Male\nonly"), N = c(length(setdiff(a, b)), length(intersect(a, b)), length(setdiff(b, a))))
}))
gs[, set := factor(set, levels = c("Female\nonly", "Both\nsexes", "Male\nonly"))]
genes_panel <- function(dr) ggplot(gs[direction == dr], aes(set, N, fill = set)) + geom_col(width = 0.62, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = N), vjust = -0.5, size = TXT * 0.85) +
  scale_fill_manual(values = c("Female\nonly" = COL_SEX[["Female"]], "Both\nsexes" = "grey55", "Male\nonly" = COL_SEX[["Male"]]), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + labs(x = NULL, y = "Genes with a region") + th + theme(panel.grid.major.x = element_blank())

adj <- readRDS(file.path(DIR$proc, "dmrff_dmr_adjusted.rds"))
stopifnot(setequal(unique(adj$id), dmr$id))
sci <- function(p) { e <- floor(log10(p)); sprintf("italic(P) == \"%.1f\" %%*%% 10^%d", p / 10^e, e) }
box_panel <- function(i) {
  a <- adj[id == dmr$id[i]]; a[, group := factor(group, levels = names(COL_GROUP))]
  stopifnot(abs(a[, mean(beta_adj[group == "RA"])] - dmr$RA[i]) < 1e-9)                      # plotted values reproduce the table
  top <- max(a$beta_adj) + 0.10 * diff(range(a$beta_adj))
  ggplot(a, aes(group, beta_adj, fill = group, colour = group)) +
    geom_point(position = position_jitter(width = 0.17, height = 0, seed = PARAM$seed), size = 0.4, alpha = 0.45, stroke = 0) +
    stat_boxplot(geom = "errorbar", width = 0.25, linewidth = 0.35) + geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.35, alpha = 0.55) +
    annotate("text", x = 1.5, y = top, label = sci(dmr$p_region[i]), parse = TRUE, size = TXT * 0.9, colour = INK) +
    scale_fill_manual(values = COL_GROUP, guide = "none") + scale_colour_manual(values = COL_GROUP, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) + labs(x = NULL, y = expression("Adjusted " * beta)) + th + theme(panel.grid.major.x = element_blank())
}

STRIP <- c(NA_character_,                              # table box: no title, the caption names it
           sprintf("Female: %s candidate regions", fmt(n_cand[Sex == "Female", N])), sprintf("Male: %s candidate regions", fmt(n_cand[Sex == "Male", N])),
           "Regions by direction", "Region Δβ (RA - Control)", "Genes: hyper in RA", "Genes: hypo in RA",
           sprintf("%s (%s, %d CpGs)", sub(";.*", "", dmr$genes), tolower(dmr$Sex), dmr$n_cpgs))
ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
build_figure <- function() {
  panels <- c(list(table_panel(), manhattan("Female"), manhattan("Male", key = TRUE), p_count, p_dbeta, genes_panel(DIRS[1]), genes_panel(DIRS[2])),
              lapply(seq_len(nrow(dmr)), box_panel))
  stopifnot(length(panels) == length(STRIP), length(panels) == 16)
  pn <- Map(function(p, s, l) tag(boxed(p, s), l), panels, STRIP, letters[seq_along(panels)]); names(pn) <- LETTERS[seq_along(pn)]
  wrap_plots(pn, design = "AAAA\nBCDE\nFGHI\nJKLM\nNOP#", widths = rep(1, 4), heights = rep(1, 5)) + plot_annotation(theme = ttl_theme)   # no figure title; the caption names it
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
path <- file.path(DIR$fig, "Diff_meth_region_M_F.png")
image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
            off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
cat("DONE\n")
