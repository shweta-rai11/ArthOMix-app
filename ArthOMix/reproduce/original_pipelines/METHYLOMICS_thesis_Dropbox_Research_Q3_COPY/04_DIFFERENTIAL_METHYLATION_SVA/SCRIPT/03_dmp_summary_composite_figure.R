#!/usr/bin/env Rscript
# 03_dmp_summary_composite_figure.R -- single-panel-per-metric DMP summary
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({library(data.table); library(ggplot2); library(ggrepel); library(patchwork)})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

pos <- readRDS(F$cpg_pos_rds)   # cpg, chr, pos, gene (built for 08_MENDELIAN_RANDOMISATION)

## genomic inflation factor from a p-value vector (median chi-sq / expected median)
lambda_gc <- function(p) {
  chisq <- qchisq(1 - p, df = 1)
  median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
}

make_sex_composite <- function(sex_lab, csv_name, basis = c("raw", "bacon"), tt = NULL,
                               xlab = expression(Delta * beta ~ "(RA - Control)")) {
  basis <- match.arg(basis)
  if (is.null(tt)) tt <- fread(file.path(DIR$tab, csv_name)) else tt <- copy(tt)
  tt[, p := if (basis == "raw") p_raw else p_bacon]
  tt <- merge(tt, pos, by = "cpg", all.x = TRUE)
  tt[, chr_num := suppressWarnings(as.integer(gsub("chr", "", chr)))]
  tt[, lab := ifelse(is.na(gene) | gene == "", cpg, paste0(gene, "\n", cpg))]
  n_tests <- nrow(tt)
  suggestive <- 1e-4                     # orange dashed line: nominal threshold (reference only, not used for labelling)
  lambda <- lambda_gc(tt$p)
  if (basis == "raw") {
    thr <- 0.05 / n_tests                # red dashed line: genome-wide Bonferroni, on raw p
    hit <- tt$p < thr
  } else {
    hit <- tt$fdr_bacon < 0.05           # red dashed line: largest bacon p still passing BH-FDR<0.05
    thr <- if (any(hit)) max(tt$p[hit]) else NA_real_
  }
  tt[, hit := hit]
  red_line <- if (is.na(thr)) NULL else geom_hline(yintercept = -log10(thr), linetype = 2, colour = "firebrick")
  log(sprintf("%s [%s p]: n=%d tests | genomic inflation lambda=%.3f | red line p<=%.2e | hits: %d | above suggestive: %d",
              sex_lab, basis, n_tests, lambda, thr, sum(hit), sum(tt$p < suggestive)))

  ## ---- A) volcano (dots only above the red line get coloured + labelled) ----
  pA <- ggplot(tt, aes(dbeta, -log10(p))) +
    geom_point(aes(colour = hit), size = .6, alpha = .5) +
    red_line +
    geom_text_repel(data = tt[hit == TRUE], aes(label = lab), seed = 1, size = 2.4, lineheight = .85,
                     max.overlaps = Inf, segment.colour = "grey55", segment.size = .25, min.segment.length = .15,
                     box.padding = .45, force = 2, max.iter = 20000) +
    scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey60"), guide = "none") +
    labs(x = xlab, y = expression(-log[10] ~ "(p)")) +
    theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

  ## ---- B) QQ --------------------------------------------------------------
  ord <- order(tt$p)
  qqd <- tt[ord]
  qqd[, expected := -log10(ppoints(.N))]
  qqd[, observed := -log10(p)]
  bulk <- qqd$expected < 2
  set.seed(1)
  keep <- !bulk | (bulk & runif(nrow(qqd)) < 0.02)   # keep all of the tail, ~2% of the bulk
  qqd_plot <- qqd[keep]
  qq_hit <- qqd$hit                    # qqd is p-ordered, so head(qqd[qq_hit], 5) = the five strongest hits;
  pB <- ggplot(qqd_plot, aes(expected, observed)) +
    geom_point(size = .6, alpha = .35, colour = "steelblue") +
    geom_abline(slope = 1, intercept = 0, colour = "grey30") +
    red_line +
    geom_text_repel(data = head(qqd[qq_hit], 5), aes(label = lab), seed = 1, size = 2.4, lineheight = .85,
                     max.overlaps = Inf, segment.colour = "grey55", segment.size = .25, min.segment.length = 0,
                     box.padding = .4, nudge_x = -.6, direction = "both", xlim = c(NA, 5.6)) +
    annotate("text", x = 0, y = 1.10 * max(qqd$observed, -log10(thr), na.rm = TRUE), hjust = 0, size = 3.2,
             label = sprintf("lambda == %.3f", lambda), parse = TRUE) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) +
    labs(x = expression(Expected ~ -log[10](p)), y = expression(Observed ~ -log[10](p))) +
    theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

  ## ---- C) density of observed -log10(p) ----------------------------------
  pC <- ggplot(tt, aes(-log10(p))) +
    geom_density(fill = "grey50", alpha = .6, colour = "grey30") +
    labs(x = expression(Observed ~ -log[10](p)), y = "Density") +
    theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

  ## ---- D) manhattan (dots only, points above the red line labelled) --------
  mh <- tt[!is.na(chr_num)]
  setorder(mh, chr_num, pos)
  mh[, idx := .I]
  ax <- mh[, .(mid = mean(idx)), by = chr_num]
  hit_mh <- mh$hit
  pD <- ggplot(mh, aes(idx, -log10(p), colour = factor(chr_num %% 2))) +
    geom_point(size = .5, alpha = .5) +
    red_line +
    geom_hline(yintercept = -log10(suggestive), linetype = 2, colour = "darkorange") +
    geom_text_repel(data = mh[hit_mh], aes(label = lab), seed = 1, colour = "black", size = 2.4, lineheight = .85,
                     max.overlaps = Inf, segment.colour = "grey55", segment.size = .25, min.segment.length = .15,
                     box.padding = .35, max.iter = 20000) +
    scale_colour_manual(values = c(`0` = "grey40", `1` = "steelblue"), guide = "none") +
    scale_x_continuous(breaks = ax$mid, labels = ax$chr_num, expand = expansion(mult = .01)) +
    labs(x = "Chromosome (autosomes)", y = expression(-log[10] ~ "(p)")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 6, angle = 90, vjust = .5))

  design <- "AABB
             AACC
             DDDD"
  g <- pA + pB + pC + pD +
    plot_layout(design = design, heights = c(1, 1, 1), widths = c(1, 1, 1, 1)) +
    plot_annotation(tag_levels = "a",
                    theme = theme(plot.margin = margin(4, 4, 4, 4))) &
    theme(plot.tag = element_text(face = "bold", size = 12),
          plot.tag.position = c(0.005, 0.99),
          plot.margin = margin(8, 10, 8, 10),
          axis.title = element_text(size = 10))
  g
}



save_centred <- function(g, path, tol_px = 2) {
  ppp <- FIG$res / 72                                   # px per pt
  render <- function(r_pt) {
    g2 <- g + plot_annotation(tag_levels = "a", theme = theme(plot.margin = margin(4, r_pt, 4, 4)))
    ggsave(path, g2, width = 10, height = 9.5, dpi = 300, bg = "white")
  }
  frame_offsets <- function() {
    im <- magick::image_read(path)
    a  <- magick::image_data(im, channels = "gray")     # raw, dim c(1, W, H)
    W <- dim(a)[2]; H <- dim(a)[3]
    # the flattened raw vector is H-major (y varies fastest), so build H x W
    d  <- matrix(as.integer(a), nrow = H)
    dark_cols <- which(colSums(d < 120) > 0.25 * H)     # theme_bw panel borders
    if (!length(dark_cols)) stop("frame_offsets: no panel border found in ", path)
    c(left = min(dark_cols) - 1, right = W - max(dark_cols))
  }
  r_pt <- 4; render(r_pt); off <- frame_offsets()
  for (i in 1:3) {
    if (abs(off["left"] - off["right"]) <= tol_px) break
    r_pt <- r_pt + (off["left"] - off["right"]) / ppp
    render(r_pt); off <- frame_offsets()
  }
  log(sprintf("%s: right outer margin %.1f pt -> frame-to-edge left %d px, right %d px", basename(path), r_pt, off["left"], off["right"]))
  invisible(off)
}
only <- commandArgs(trailingOnly = TRUE)
for (basis in c("raw", "bacon")) {
  suffix <- if (basis == "raw") "" else "_bacon"
  # "combined" = the pooled both-sex model of 07_dmp_sva_combined.R (skipped if not yet run)
  for (sex in c("female", "male", "combined")) {
    if (length(only) && !(sex %in% only)) next
    if (!file.exists(file.path(DIR$tab, sprintf("dmp_%s_full.csv", sex)))) { log("skipping", sex, "(no dmp table)"); next }
    log(sprintf("building %s composite, %s p", sex, basis))
    g <- make_sex_composite(tools::toTitleCase(sex), sprintf("dmp_%s_full.csv", sex), basis)
    save_centred(g, file.path(DIR$fig, sprintf("fig_dmp_summary_composite_%s%s.png", sex, suffix)))
  }
}

if (!length(only) || "interaction" %in% only) {
  ttI <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "interaction_dmp_full.csv"))
  sexdb <- merge(fread(file.path(DIR$tab, "dmp_female_full.csv"), select = c("cpg", "dbeta")),
                 fread(file.path(DIR$tab, "dmp_male_full.csv"),   select = c("cpg", "dbeta")), by = "cpg", suffixes = c("_f", "_m"))
  ttI <- merge(ttI, sexdb[, .(cpg, dbeta = dbeta_m - dbeta_f)], by = "cpg")
  for (basis in c("raw", "bacon")) {
    log(sprintf("building interaction composite, %s p", basis))
    g <- make_sex_composite("Interaction", NULL, basis, tt = ttI,
                            xlab = expression(Delta * beta ~ "males" - Delta * beta ~ "females (RA - Control)"))
    save_centred(g, file.path(DIR$fig, sprintf("fig_dmp_summary_composite_interaction%s.png", if (basis == "raw") "" else "_bacon")))
  }
}

cat("Wrote fig_dmp_summary_composite_{female,male,combined,interaction}{,_bacon}.png\nDONE\n")
