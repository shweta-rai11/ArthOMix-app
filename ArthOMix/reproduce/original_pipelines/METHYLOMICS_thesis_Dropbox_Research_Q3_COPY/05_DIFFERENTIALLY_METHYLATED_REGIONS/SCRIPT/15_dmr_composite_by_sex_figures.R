#!/usr/bin/env Rscript
# 15_dmr_composite_by_sex_figures.R -- DMR_MALE.png and DMR_FEMALE.png
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "panel_cut.R"))   # cut_panels(), slug()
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

CFG <- list(male   = list(sx = "Male",   model = "male",   n = 138, file = "DMR_MALE.png", ncol = 3, design = "ABC\nDEF\nGHI\nJJJ", heights = c(1, 1, 1, 0.72),
                          mbpp = 3.95, chr_lab = c(1, 3, 5, 7, 9, 11, 14, 17, 21)),
            female = list(sx = "Female", model = "female", n = 345, file = "DMR_FEMALE.png", ncol = 2, design = "AB\nCD\nEF\nGG",     heights = c(1, 1, 1, 0.5),
                          mbpp = 2.6,  chr_lab = seq(1, 21, 2)))
only <- commandArgs(trailingOnly = TRUE); if (length(only)) CFG <- CFG[names(CFG) %in% only]
stopifnot(length(CFG) > 0)

full <- rbindlist(lapply(c(Female = "female", Male = "male"), function(s) fread(file.path(DIR$tab, sprintf("dmrff_%s_full.csv", s)))), idcol = "Sex")
full[, `:=`(direction = factor(ifelse(z > 0, DIRS[1], DIRS[2]), levels = DIRS), is_dmr = q_bh_alltests < 0.05, id = sprintf("%s:%s:%d-%d", Sex, chr, start, end))]
n_cand <- full[, .N, by = Sex]; stopifnot(n_cand[Sex == "Female", N] == 1685, n_cand[Sex == "Male", N] == 1614)   # the counts of the captions
data("probe.features", package = "ChAMPdata", envir = environment()); pf <- get("probe.features")

dmr <- full[is_dmr == TRUE][order(factor(Sex, levels = c("Female", "Male")), p_region)]
stopifnot(nrow(dmr) == 9, dmr[, .N, by = Sex][order(Sex), N] == c(3, 6))
cgi_lab <- c(island = "Island", shore = "Shore", shelf = "Shelf", opensea = "Open sea")
join_unique <- function(x) { u <- unique(x[!is.na(x) & x != ""]); paste(u, collapse = "; ") }
ann <- rbindlist(lapply(seq_len(nrow(dmr)), function(i) { k <- strsplit(dmr$cpgs[i], ";")[[1]]
  cg <- join_unique(cgi_lab[as.character(pf[k, "cgi"])]); cg <- paste0(toupper(substr(cg, 1, 1)), tolower(substring(cg, 2)))   # "Shore; island", as in Table 3.7b
  data.table(id = dmr$id[i], gene_region = join_unique(as.character(pf[k, "feature"])), cgi = cg) }))
means <- dcast(fread(file.path(DIR$tab, "dmrff_dmr_adjusted_group_means.csv")), panel ~ group, value.var = "mean_adj_beta")
dmr <- merge(dmr, ann, by = "id", sort = FALSE); dmr[, panel := id]; dmr <- merge(dmr, means, by = "panel", sort = FALSE)
stopifnot(nrow(dmr) == 9, !anyNA(dmr$Control))
adj <- readRDS(file.path(DIR$proc, "dmrff_dmr_adjusted.rds")); stopifnot(setequal(unique(adj$id), dmr$id))

TABLE_W_PT <- 600; TABLE_PAD_PT <- 9        # first guess, replaced by the width measured on the render (loop at the end)
table_panel <- function(dm) {
  n <- nrow(dm)
  cols <- list(region = c("Region (hg19)", sprintf("%s:%s-%s", dm$chr, fmt(dm$start), fmt(dm$end))), ncpg = c("CpGs", dm$n_cpgs), gene = c("Gene", sub(";.*", "", dm$genes)),
               greg = c("Gene region", dm$gene_region), cgi = c("CpG-island\ncontext", dm$cgi),
               mc = c("Adj. meth.\ncontrols", sprintf("%.3f", dm$Control)), mr = c("Adj. meth.\nRA", sprintf("%.3f", dm$RA)),
               z = c("z", sprintf("%.2f", dm$z)), p = c("Region p", sprintf("%.1E", dm$p_region)), bonf = c("Bonferroni p", sprintf("%.3f", dm$p_bonferroni)),
               fdr = c("FDR", sprintf("%.3f", dm$q_bh_alltests)))
  right <- names(cols) %in% c("mc", "mr", "z", "p", "bonf", "fdr")                        # numeric columns are right-aligned
  tw <- function(x, sz, bold = FALSE) max(systemfonts::shape_string(unlist(strsplit(x, "\n")), family = FONT, weight = if (bold) "bold" else "normal", size = sz, res = 72)$metrics$width)
  for (sz in seq(10, 6.5, by = -0.5)) {                                                   # the largest font at which the columns keep a gap of at least 12 pt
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
    geom_rect(data = d[seq(2, n, by = 2)], aes(ymin = y - 0.5, ymax = y + 0.5), xmin = 0, xmax = 1, fill = "grey96") +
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
thr <- mh[, .(bonf = -log10(0.05 / number.tests[1]), fdr = -log10(max(p_region[is_dmr]))), by = Sex]
YMAX <- max(mh$y, thr$bonf) * 1.85                                                                                # the same in both files; the top holds the labels
LAB_SZ <- TXT * 0.9
manhattan <- function(cfg) {
  sx <- cfg$sx; d <- mh[Sex == sx]; th_ <- thr[Sex == sx]; mbpp <- cfg$mbpp
  lab <- d[is_dmr == TRUE][, gene := sub(";.*$", "", genes)][gene != ""]
  common <- list(fontface = "italic", size = LAB_SZ, seed = 1, max.overlaps = Inf, bg.colour = "white", bg.r = 0.1, segment.colour = "grey50", segment.size = 0.3,
                 min.segment.length = 0, box.padding = 0.3, max.iter = 50000, ylim = c(th_$bonf + 0.5, YMAX * 0.985))
  lab_layer <- if (nrow(lab) > 4) {
    lab <- lab[order(x)]; slots <- YMAX * 0.955 - (seq_len(nrow(lab)) - 1) * 0.95
    do.call(geom_text_repel, c(list(data = lab, mapping = aes(x, y, label = gene), hjust = 1, direction = "both", nudge_x = TOTAL - 12 - lab$x, nudge_y = slots - lab$y,
                                    force = 0, force_pull = 0, xlim = c(NA, TOTAL)), common))
  } else do.call(geom_text_repel, c(list(data = lab, mapping = aes(x, y, label = gene), direction = "both", nudge_y = 1.6, force = 6, xlim = c(0, TOTAL)), common))
  ky <- YMAX * 0.955 - (0:3) * 0.95; kx <- 10 * mbpp; ln <- 26 * mbpp; tx <- 38 * mbpp; ksz <- TXT * 0.85          # key in the empty upper left (sizes given in pixels)
  ggplot() +
    annotate("rect", xmin = OFFSET[6] + MHC[1], xmax = OFFSET[6] + MHC[2], ymin = 0, ymax = Inf, fill = "goldenrod1", alpha = 0.25) +
    geom_vline(xintercept = OFFSET[-1], colour = "grey85", linewidth = 0.12) +
    geom_point(data = d[is_dmr == FALSE], aes(x, y, size = cex, colour = col), alpha = 0.35, stroke = 0) +
    geom_hline(yintercept = th_$bonf, linetype = 2, colour = "firebrick", linewidth = 0.4) +
    geom_hline(yintercept = th_$fdr, linetype = 3, colour = "grey25", linewidth = 0.5) +
    geom_point(data = d[is_dmr == TRUE], aes(x, y), colour = "firebrick", size = 2.4, stroke = 0) +
    lab_layer +
    geom_point(aes(x = kx + ln / 2, y = ky[1]), colour = "firebrick", size = 2.2) + annotate("text", x = kx + tx, y = ky[1], label = "DMR (BH q < 0.05)", hjust = 0, size = ksz) +
    annotate("segment", x = kx, xend = kx + ln, y = ky[2], yend = ky[2], linetype = 2, colour = "firebrick", linewidth = 0.4) + annotate("text", x = kx + tx, y = ky[2], label = "Bonferroni p = 0.05", hjust = 0, size = ksz) +
    annotate("segment", x = kx, xend = kx + ln, y = ky[3], yend = ky[3], linetype = 3, colour = "grey25", linewidth = 0.5) + annotate("text", x = kx + tx, y = ky[3], label = "BH q = 0.05", hjust = 0, size = ksz) +
    annotate("rect", xmin = kx, xmax = kx + ln, ymin = ky[4] - 0.22, ymax = ky[4] + 0.22, fill = "goldenrod1", alpha = 0.5) + annotate("text", x = kx + tx, y = ky[4], label = "extended MHC", hjust = 0, size = ksz) +
    scale_colour_identity() + scale_size_continuous(range = c(0.35, 2.0), guide = "none") +
    scale_x_continuous(breaks = OFFSET[cfg$chr_lab] + MB[cfg$chr_lab] / 2, labels = cfg$chr_lab, expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, TOTAL), ylim = c(0, YMAX), expand = FALSE) +
    scale_y_continuous(breaks = seq(0, 8, 2)) + labs(x = "Chromosome (hg19)", y = expression(-log[10] ~ "(region" ~ italic(p) * ")")) + th +
    theme(panel.grid.major = element_blank(), axis.text.x = element_text(size = BASE - 2))
}

reg <- full[n_cpgs >= 2 & p_region < P_SUGGESTIVE]
cnt <- reg[, .N, by = .(Sex, direction)]
chk <- fread(file.path(DIR$tab, "dmrff_hyper_hypo_summary.csv"))                           # the counts drawn must be those of the saved summary
stopifnot(all(merge(cnt, chk, by = c("Sex", "direction"))[, N == n_regions]))
count_panel <- function(sx) ggplot(cnt[Sex == sx], aes(direction, N)) + geom_col(width = 0.6, colour = "black", linewidth = 0.3, fill = COL_SEX[[sx]]) +
  geom_text(aes(label = N), vjust = -0.5, size = TXT) + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + scale_x_discrete(labels = DIR_LAB) +
  labs(x = NULL, y = "Number of regions") + th + theme(panel.grid.major.x = element_blank())
dbeta_panel <- function(sx) { r <- reg[Sex == sx]
  whisk <- range(r[, boxplot.stats(mean_dbeta)$stats[c(1, 5)], by = direction]$V1) * 1.1          # whisker range; outliers are not drawn
  ggplot(r, aes(direction, mean_dbeta)) + geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
    stat_boxplot(geom = "errorbar", width = 0.27, linewidth = 0.4, colour = COL_SEX[[sx]]) +
    geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.4, alpha = 0.55, fill = COL_SEX[[sx]], colour = COL_SEX[[sx]]) +
    scale_x_discrete(labels = DIR_LAB) + coord_cartesian(ylim = whisk) +
    labs(x = NULL, y = expression(Delta * beta ~ "(RA - Control)")) + th + theme(panel.grid.major.x = element_blank()) }

sci <- function(p) { e <- floor(log10(p)); sprintf("italic(P) == \"%.1f\" %%*%% 10^%d", p / 10^e, e) }
box_panel <- function(row) {
  a <- adj[id == row$id]; a[, group := factor(group, levels = names(COL_GROUP))]
  stopifnot(abs(a[, mean(beta_adj[group == "RA"])] - row$RA) < 1e-9)                          # plotted values reproduce the table
  top <- max(a$beta_adj) + 0.10 * diff(range(a$beta_adj))
  ggplot(a, aes(group, beta_adj, fill = group, colour = group)) +
    geom_point(position = position_jitter(width = 0.17, height = 0, seed = PARAM$seed), size = 0.5, alpha = 0.45, stroke = 0) +
    stat_boxplot(geom = "errorbar", width = 0.25, linewidth = 0.4) + geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.4, alpha = 0.55) +
    annotate("text", x = 1.5, y = top, label = sci(row$p_region), parse = TRUE, size = TXT, colour = INK) +
    scale_fill_manual(values = COL_GROUP, guide = "none") + scale_colour_manual(values = COL_GROUP, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) + labs(x = NULL, y = expression("Adjusted " * beta)) + th + theme(panel.grid.major.x = element_blank())
}

ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
build_figure <- function(cfg) {
  sx <- cfg$sx; dm <- dmr[Sex == sx]
  panels <- c(list(manhattan(cfg), count_panel(sx), dbeta_panel(sx)), lapply(seq_len(nrow(dm)), function(i) box_panel(dm[i])), list(table_panel(dm)))
  strips <- c(sprintf("%s (n = %d): %s candidate regions", sx, cfg$n, fmt(n_cand[Sex == sx, N])), "Regions by direction", "Region Δβ (RA - Control)",
              sprintf("%s (%d CpGs)", sub(";.*", "", dm$genes), dm$n_cpgs),
              NA_character_)                                           # the table box carries no title; the caption names it
  stopifnot(length(panels) == length(strips), length(unique(grep("[A-Z]", strsplit(cfg$design, "")[[1]], value = TRUE))) == length(panels))
  pn <- Map(function(p, s, l) tag(boxed(p, s), l), panels, strips, letters[seq_along(panels)]); names(pn) <- LETTERS[seq_along(pn)]
  wrap_plots(pn, design = cfg$design, widths = rep(1, cfg$ncol), heights = cfg$heights) + plot_annotation(theme = ttl_theme)   # no figure title; the caption names it
}

panel_files <- function(cfg) {
  dm <- dmr[Sex == cfg$sx]
  what <- c("manhattan", "regions_by_direction", "region_delta_beta", paste0("box_", slug(sub(";.*", "", dm$genes))), "table")
  stopifnot(length(what) == length(unique(grep("[A-Z]", strsplit(cfg$design, "")[[1]], value = TRUE))))
  setNames(sprintf("DMR_%s_%s_%s", cfg$model, letters[seq_along(what)], what), LETTERS[seq_along(what)])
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
for (cfg in CFG) {
  TABLE_W_PT <- 600
  for (outer in 1:4) {
    fig <- build_figure(cfg); dw <- w0; dh <- h0
    for (pass in 1:4) {
      im <- render(fig, dw, dh); ii <- image_info(im); e <- box_edges(im)
      gut_l <- e[["left"]] - 1; gut_r <- e[["width"]] - e[["right"]]
      tw <- FIG$w - 2 * MARGIN_PX - (gut_l - gut_r)
      if (abs(ii$width - tw) <= 1 && abs(ii$height - h0) <= 1) break
      dw <- dw + (tw - ii$width); dh <- dh + (h0 - ii$height)
    }
    box_pt <- (e[["right"]] - e[["left"]] + 1) * 72 / FIG$res
    log(sprintf("%s: table box %.1f pt wide (layout assumed %.1f pt)", cfg$sx, box_pt, TABLE_W_PT))
    if (abs(box_pt - TABLE_W_PT) <= 1.5) break
    TABLE_W_PT <- box_pt
  }
  stopifnot(abs(ii$width - tw) <= 2, abs(ii$height - h0) <= 2)
  off_x <- round((FIG$w - (e[["right"]] - e[["left"]] + 1)) / 2) - e[["left"]] + 1
  off_y <- (FIG$h - ii$height) %/% 2
  out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
  outdir <- file.path(DIR$fig, paste0("DMR_", cfg$model)); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(outdir, cfg$file)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
  pf <- cut_panels(out, cfg$design, panel_files(cfg), outdir, title = FALSE, bare = tail(LETTERS[seq_along(panel_files(cfg))], 1))
  log(sprintf("wrote %d panels of %s to %s/: %s", length(pf), cfg$file, basename(outdir), paste(sub("\\.png$", "", basename(pf)), collapse = ", ")))
}
cat("DONE\n")
