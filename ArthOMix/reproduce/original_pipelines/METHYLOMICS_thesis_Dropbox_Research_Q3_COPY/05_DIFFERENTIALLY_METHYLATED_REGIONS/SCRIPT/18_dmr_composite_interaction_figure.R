#!/usr/bin/env Rscript
# 18_dmr_composite_interaction_figure.R -- DMR_interaction.png
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "panel_cut.R"))   # cut_panels(), slug()
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(magick) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"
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

full <- fread(file.path(DIR$tab, "dmrff_interaction_noSV_full.csv")); sig <- fread(file.path(DIR$tab, "dmrff_interaction_noSV_significant_annotated.csv"))
full[, is_dmr := q_bh_alltests < 0.05]
summ <- fread(file.path(DIR$tab, "dmrff_interaction_summary.csv"))[model == "noSV"]
stopifnot(nrow(full) == 4039, nrow(sig) == 1, sum(full$is_dmr) == 1, full$number.tests[1] == 473649, summ$n_candidate_regions == 4039, summ$n_regions_fdr05 == 1)   # the counts of the captions
setorder(sig, p_region)
DIRS <- c("More positive in females", "More positive in males"); DIR_LAB <- c("More positive in females" = "More positive\nin females", "More positive in males" = "More positive\nin males")
reg <- full[n_cpgs >= 2 & p_region < 1e-3][, direction := factor(ifelse(z < 0, DIRS[1], DIRS[2]), levels = DIRS)]      # descriptive tier of the summary table, NOT a significance threshold
stopifnot(nrow(reg) == summ$n_regions_p1e3)
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B"); COL_GROUP <- c(Control = "#0072B2", RA = "#D55E00")

join_unique <- function(x) paste(unique(trimws(strsplit(x, ";")[[1]])), collapse = "; ")
cap <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substring(x, 2)))
cgi_lab <- c(island = "Island", shore = "Shore", shelf = "Shelf", opensea = "Open sea")
also <- ifelse(sig$overlaps_female_dmr & sig$overlaps_male_dmr, "Female and male (Table 7)", ifelse(sig$overlaps_female_dmr, "Female (Table 7)", ifelse(sig$overlaps_male_dmr, "Male (Table 7)", "-")))
TABLE_W_PT <- 600; TABLE_PAD_PT <- 9        # first guess, replaced by the width measured on the render (loop at the end)
table_panel <- function() {
  n <- nrow(sig)
  cols <- list(region = c("Region (hg19)", sprintf("%s:%s-%s", sig$chr, fmt(sig$start), fmt(sig$end))), ncpg = c("CpGs", sig$n_cpgs), gene = c("Gene", sub(";.*", "", sig$genes)),
               greg = c("Gene region", vapply(sig$features, join_unique, "")), cgi = c("CpG-island\ncontext", cgi_lab[sig$cgi]),
               z = c("z", sprintf("%.2f", sig$z)), p = c("Region p", sprintf("%.1E", sig$p_region)), bonf = c("Bonferroni p", sprintf("%.3f", sig$p_bonferroni)),
               fdr = c("FDR", sprintf("%.3f", sig$q_bh_alltests)), dbf = c("\u0394\u03b2 female", sprintf("%+.3f", sig$dbeta_female)), dbm = c("\u0394\u03b2 male", sprintf("%+.3f", sig$dbeta_male)),
               also = c("Also a sex-stratified\nDMR", also))
  right <- names(cols) %in% c("z", "p", "bonf", "fdr", "dbf", "dbm")                                    # numeric columns are right-aligned
  tw <- function(x, sz, bold = FALSE) max(systemfonts::shape_string(unlist(strsplit(x, "\n")), family = FONT, weight = if (bold) "bold" else "normal", size = sz, res = 72)$metrics$width)
  for (sz in seq(11, 6.5, by = -0.5)) {                                                   # the largest font at which the columns keep a gap of at least 12 pt
    w <- vapply(cols, function(v) max(tw(as.character(v[-1]), sz), tw(v[1], sz, TRUE)), 1)
    gap <- (TABLE_W_PT - 2 * TABLE_PAD_PT - sum(w)) / (length(w) - 1)
    if (gap >= 12) break
  }
  stopifnot(gap > 6)
  x0 <- TABLE_PAD_PT + c(0, cumsum(w[-length(w)] + gap))
  ax <- ifelse(right, x0 + w, x0) / TABLE_W_PT; hj <- as.numeric(right)
  long <- rbindlist(lapply(seq_along(cols), function(k) data.table(x = ax[k], hjust = hj[k], y = n:1, lab = as.character(cols[[k]][-1]))))
  head <- data.table(x = ax, hjust = hj, y = n + 1.35, lab = vapply(cols, `[`, "", 1))
  d <- data.table(y = n:1)
  ggplot() +
    { if (n >= 2) geom_rect(data = d[seq(2, n, by = 2)], aes(ymin = y - 0.5, ymax = y + 0.5), xmin = 0, xmax = 1, fill = "grey96") else NULL } +
    annotate("segment", x = 0, xend = 1, y = n + 0.55, yend = n + 0.55, linewidth = 0.4, colour = "grey35") +
    geom_text(data = long, aes(x = x, y = y, label = lab, hjust = hjust), size = sz / .pt, colour = INK) +
    geom_text(data = head, aes(x = x, y = y, label = lab, hjust = hjust), size = sz / .pt, fontface = "bold", colour = INK, lineheight = 0.9) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, n + 2.2), expand = c(0, 0)) +
    th + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
}

HG19 <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431, 135534747,
          135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520, 48129895, 51304566)
OFFSET <- c(0, cumsum(as.numeric(HG19)))[1:22] / 1e6; MB <- HG19 / 1e6; TOTAL <- sum(MB)                         # Mb
MHC <- c(28477797, 33448354) / 1e6
mh <- copy(full)[, chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))][!is.na(chr_num) & chr_num >= 1 & chr_num <= 22]
mh[, `:=`(x = OFFSET[chr_num] + (start + end) / 2e6, y = -log10(p_region), cex = pmin(0.35 + 0.16 * log2(pmax(n_cpgs, 1)), 1.4))]
mh[, col := ifelse(chr_num %% 2 == 1, "grey35", "steelblue4")]
thr_b <- -log10(0.05 / mh$number.tests[1]); thr_f <- -log10(max(mh[is_dmr == TRUE, p_region]))
YMAX <- max(mh$y, thr_b) * 1.55                                                                                   # the top holds the key and the label
LAB_SZ <- TXT * 0.9; MBPP <- 3.95; CHR_LAB <- c(1, 3, 5, 7, 9, 11, 14, 17, 21)                                     # MBPP: megabases per pixel of the box (as the male figure)
manhattan <- function() {
  lab <- mh[is_dmr == TRUE][, gene := sub(";.*$", "", genes)][gene != ""][order(x)]
  slots <- YMAX * 0.955 - (seq_len(nrow(lab)) - 1) * 0.95                                                          # one right-aligned column at fixed, evenly spaced heights (no repulsion)
  lab_layer <- geom_text_repel(data = lab, mapping = aes(x, y, label = gene), hjust = 1, direction = "both", nudge_x = TOTAL - 12 - lab$x, nudge_y = slots - lab$y,
                               force = 0, force_pull = 0, xlim = c(NA, TOTAL), fontface = "italic", size = LAB_SZ, seed = 1, max.overlaps = Inf, bg.colour = "white", bg.r = 0.1,
                               segment.colour = "grey50", segment.size = 0.3, min.segment.length = 0, box.padding = 0.3, max.iter = 50000, ylim = c(thr_b + 0.5, YMAX * 0.985))
  ky <- YMAX * 0.955 - (0:3) * 0.95; kx <- 10 * MBPP; ln <- 26 * MBPP; tx <- 38 * MBPP; ksz <- TXT * 0.85          # key in the empty upper left (sizes given in pixels)
  ggplot() +
    annotate("rect", xmin = OFFSET[6] + MHC[1], xmax = OFFSET[6] + MHC[2], ymin = 0, ymax = Inf, fill = "goldenrod1", alpha = 0.25) +
    geom_vline(xintercept = OFFSET[-1], colour = "grey85", linewidth = 0.12) +
    geom_point(data = mh[is_dmr == FALSE], aes(x, y, size = cex, colour = col), alpha = 0.35, stroke = 0) +
    geom_hline(yintercept = thr_b, linetype = 2, colour = "firebrick", linewidth = 0.4) +
    geom_hline(yintercept = thr_f, linetype = 3, colour = "grey25", linewidth = 0.5) +
    geom_point(data = mh[is_dmr == TRUE], aes(x, y), colour = "firebrick", size = 2.4, stroke = 0) +
    lab_layer +
    geom_point(aes(x = kx + ln / 2, y = ky[1]), colour = "firebrick", size = 2.2) + annotate("text", x = kx + tx, y = ky[1], label = "Interaction DMR (BH q < 0.05)", hjust = 0, size = ksz) +
    annotate("segment", x = kx, xend = kx + ln, y = ky[2], yend = ky[2], linetype = 2, colour = "firebrick", linewidth = 0.4) + annotate("text", x = kx + tx, y = ky[2], label = "Bonferroni p = 0.05", hjust = 0, size = ksz) +
    annotate("segment", x = kx, xend = kx + ln, y = ky[3], yend = ky[3], linetype = 3, colour = "grey25", linewidth = 0.5) + annotate("text", x = kx + tx, y = ky[3], label = "BH q = 0.05", hjust = 0, size = ksz) +
    annotate("rect", xmin = kx, xmax = kx + ln, ymin = ky[4] - 0.22, ymax = ky[4] + 0.22, fill = "goldenrod1", alpha = 0.5) + annotate("text", x = kx + tx, y = ky[4], label = "extended MHC", hjust = 0, size = ksz) +
    scale_colour_identity() + scale_size_continuous(range = c(0.35, 2.0), guide = "none") +
    scale_x_continuous(breaks = OFFSET[CHR_LAB] + MB[CHR_LAB] / 2, labels = CHR_LAB, expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, TOTAL), ylim = c(0, YMAX), expand = FALSE) +
    scale_y_continuous(breaks = seq(0, 8, 2)) + labs(x = "Chromosome (hg19)", y = expression(-log[10] ~ "(region" ~ italic(p) * ")")) + th +
    theme(panel.grid.major = element_blank(), axis.text.x = element_text(size = BASE - 2))
}

COL_ALL <- "grey45"
cnt <- reg[, .N, by = direction]
count_panel <- ggplot(cnt, aes(direction, N)) + geom_col(width = 0.6, colour = "black", linewidth = 0.3, fill = COL_ALL) +
  geom_text(aes(label = N), vjust = -0.5, size = TXT) + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + scale_x_discrete(labels = DIR_LAB) +
  labs(x = NULL, y = "Number of regions") + th + theme(panel.grid.major.x = element_blank())
long <- rbind(reg[, .(direction, Sex = "Female", dbeta = dbeta_female)], reg[, .(direction, Sex = "Male", dbeta = dbeta_male)])[, Sex := factor(Sex, levels = names(COL_SEX))]
whisk <- range(long[, boxplot.stats(dbeta)$stats[c(1, 5)], by = .(direction, Sex)]$V1) * 1.1
dbeta_panel <- ggplot(long, aes(direction, dbeta, fill = Sex, colour = Sex)) + geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  stat_boxplot(geom = "errorbar", width = 0.3, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.4, alpha = 0.55, position = position_dodge(0.6)) +
  scale_fill_manual(values = COL_SEX, name = NULL) + scale_colour_manual(values = COL_SEX, name = NULL) +
  scale_x_discrete(labels = DIR_LAB) + coord_cartesian(ylim = whisk) +
  labs(x = NULL, y = expression(Delta * beta ~ "(RA - Control)")) + th + theme(panel.grid.major.x = element_blank(), legend.position = c(0.88, 0.9), legend.background = element_blank(), legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = BASE - 2))
log(sprintf("tier: %d regions (%d more positive in females, %d in males); DMR: %d", nrow(reg), sum(reg$direction == DIRS[1]), sum(reg$direction == DIRS[2]), sum(full$is_dmr)))

cache <- file.path(DIR$proc, "dmrff_interaction_dmr_adjusted.rds")
if (!file.exists(cache)) stop("run 17_dmrff_interaction_adjusted_methylation.R first (adjusted region methylation of the interaction DMR)")
adj <- readRDS(cache); sig[, id := sprintf("%s:%d-%d", chr, start, end)]; stopifnot(setequal(unique(adj$id), sig$id))
gm <- fread(file.path(DIR$tab, "dmrff_interaction_dmr_adjusted_group_means.csv"))
sci <- function(p) { e <- floor(log10(p)); sprintf("\"Interaction\" ~ italic(P) == \"%.1f\" %%*%% 10^%d", p / 10^e, e) }
X4 <- c(F_Control = "Control\nfemales", F_RA = "RA\nfemales", M_Control = "Control\nmales", M_RA = "RA\nmales")
box_panel <- function(i) {
  a <- adj[id == sig$id[i]]; a[, `:=`(group = factor(group, levels = names(COL_GROUP)), x = factor(paste(sex, group, sep = "_"), levels = names(X4)))]
  stopifnot(abs(a[sex == "M" & group == "RA", mean(beta_adj)] - gm[id == sig$id[i] & sex == "M" & group == "RA", mean_adj_beta]) < 1e-9)          # plotted values reproduce the saved group means
  top <- max(a$beta_adj) + 0.10 * diff(range(a$beta_adj))
  ggplot(a, aes(x, beta_adj, fill = group, colour = group)) +
    geom_point(position = position_jitter(width = 0.17, height = 0, seed = PARAM$seed), size = 0.5, alpha = 0.45, stroke = 0) +
    stat_boxplot(geom = "errorbar", width = 0.25, linewidth = 0.4) + geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.4, alpha = 0.55) +
    geom_vline(xintercept = 2.5, linewidth = 0.3, linetype = 3, colour = "grey50") +
    annotate("text", x = 2.5, y = top, label = sci(sig$p_region[i]), parse = TRUE, size = TXT, colour = INK) +
    scale_fill_manual(values = COL_GROUP, guide = "none") + scale_colour_manual(values = COL_GROUP, guide = "none") + scale_x_discrete(labels = X4) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) + labs(x = NULL, y = expression("Adjusted " * beta)) + th + theme(panel.grid.major.x = element_blank())
}

lim <- range(c(quantile(c(reg$dbeta_female, reg$dbeta_male), c(0.005, 0.995)), sig$dbeta_female, sig$dbeta_male)) * 1.1
scatter_panel <- ggplot(reg, aes(dbeta_female, dbeta_male)) + geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") + geom_vline(xintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "grey55") + geom_point(colour = "grey45", size = 0.7, alpha = 0.4, stroke = 0) +
  geom_point(data = sig, colour = "firebrick", size = 2.4, stroke = 0) + geom_text_repel(data = sig, aes(label = sub(";.*", "", genes)), fontface = "italic", size = TXT, seed = 1, box.padding = 0.5, min.segment.length = 0, segment.colour = "grey50", segment.size = 0.3) +
  coord_cartesian(xlim = lim, ylim = lim) + labs(x = expression(Delta * beta ~ "females (RA - Control)"), y = expression(Delta * beta ~ "males (RA - Control)")) + th

ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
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
outdir <- file.path(DIR$fig, "DMR_interaction"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
w0 <- FIG$w - 2 * MARGIN_PX; h0 <- FIG$h - 2 * MARGIN_PX
save_figure <- function(build, design, outfile, files, has_table) {
  for (outer in 1:4) {                                           # a full-width table box: its width in points is only known after rendering
    fig <- build(); dw <- w0; dh <- h0
    for (pass in 1:4) {
      im <- render(fig, dw, dh); ii <- image_info(im); e <- box_edges(im)
      gut_l <- e[["left"]] - 1; gut_r <- e[["width"]] - e[["right"]]
      tw <- FIG$w - 2 * MARGIN_PX - (gut_l - gut_r)
      if (abs(ii$width - tw) <= 1 && abs(ii$height - h0) <= 1) break
      dw <- dw + (tw - ii$width); dh <- dh + (h0 - ii$height)
    }
    if (!has_table) break
    box_pt <- (e[["right"]] - e[["left"]] + 1) * 72 / FIG$res
    log(sprintf("table box %.1f pt wide (layout assumed %.1f pt)", box_pt, TABLE_W_PT))
    if (abs(box_pt - TABLE_W_PT) <= 1.5) break
    TABLE_W_PT <<- box_pt
  }
  stopifnot(abs(ii$width - tw) <= 2, abs(ii$height - h0) <= 2)
  off_x <- round((FIG$w - (e[["right"]] - e[["left"]] + 1)) / 2) - e[["left"]] + 1
  off_y <- (FIG$h - ii$height) %/% 2
  out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
  path <- file.path(outdir, outfile)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
  pf <- cut_panels(out, design, files, outdir, title = !has_table, bare = if (has_table) tail(names(files), 1) else character(0))
  log(sprintf("wrote %d panels of %s: %s", length(pf), basename(path), paste(sub("\\.png$", "", basename(pf)), collapse = ", ")))
}

DESIGN <- "ABC\nDDE\nFFF"
genes <- sub(";.*", "", sig$genes)
STRIP <- c(sprintf("Interaction (n = 483): %s candidate regions", fmt(nrow(full))), "Regions by sex difference", "Region \u0394\u03b2 (RA - Control) by sex",
           sprintf("%s (%d CpGs)", genes, sig$n_cpgs), "Region \u0394\u03b2, males against females", NA_character_)                      # the table box carries no title; the caption names it
build <- function() {
  panels <- list(manhattan(), count_panel, dbeta_panel, box_panel(1), scatter_panel, table_panel())
  stopifnot(length(panels) == length(STRIP))
  pn <- Map(function(p, s, l) tag(boxed(p, s), l), panels, STRIP, letters[seq_along(panels)]); names(pn) <- LETTERS[seq_along(pn)]
  wrap_plots(pn, design = DESIGN, widths = rep(1, 3), heights = c(0.9, 0.9, 0.42)) + plot_annotation(theme = ttl_theme)   # no figure title; the caption names it
}
FILES <- setNames(c("DMR_interaction_a_manhattan", "DMR_interaction_b_regions_by_sex_difference", "DMR_interaction_c_region_delta_beta_by_sex",
                    sprintf("DMR_interaction_d_box_%s", slug(genes)), "DMR_interaction_e_delta_beta_scatter", "DMR_interaction_f_table"), LETTERS[1:6])
save_figure(build, DESIGN, "DMR_interaction.png", FILES, TRUE)
cat("DONE\n")
