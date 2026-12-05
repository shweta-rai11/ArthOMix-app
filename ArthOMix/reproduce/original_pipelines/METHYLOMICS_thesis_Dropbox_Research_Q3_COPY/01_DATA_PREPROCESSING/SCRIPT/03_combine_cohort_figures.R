#!/usr/bin/env Rscript
# 03_combine_cohort_figures.R -- the sub-figures of Results Section 3.4.1 (Cohort,
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick); library(ggrepel) })
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): would shadow base::log

STAGE_DIR <- file.path(ROOT, "01_DATA_PREPROCESSING")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
DIR$indiv <- file.path(DIR$fig, "individual")
for (d in c(DIR$fig, DIR$indiv)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
CT_TAB <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION", "TABLE")
SVA_TAB <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"; MUTED <- "grey45"
update_geom_defaults("text", list(family = FONT))
update_geom_defaults("text_repel", list(family = FONT))

grp_col <- c(Control = "steelblue", RA = "firebrick")
sex_col <- c(Female = "violetred", Male = "darkgreen")

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        legend.position = "none",
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE)
tag <- function(p, l) p + labs(tag = l)
panel_set <- function(labels, plots) setNames(Map(boxed, plots, labels), labels)
grp_lab <- function(x, cols, y, xpos)   # left-aligned block starting at xpos, so the markers line up
   lapply(seq_along(x), function(i) annotate("text", x = xpos, y = y[i], label = x[i], colour = cols[i], size = TXT, hjust = 0))

need <- c(file.path(DIR$tab, c("sample_metadata_qc.csv", "qc_pca_sexcheck.csv")), F$qc_density_rds)
if (any(!file.exists(need))) stop("missing stage-01 input(s): ", paste(need[!file.exists(need)], collapse = ", "), "\n  they are written by 02_load_qc.R")
pheno <- fread(file.path(DIR$tab, "sample_metadata_qc.csv"))
pcd   <- fread(file.path(DIR$tab, "qc_pca_sexcheck.csv"))
dd    <- readRDS(F$qc_density_rds)
N <- nrow(pheno)
stopifnot(all(pheno$group %in% c("RA", "Control")), all(pheno$sex %in% c("F", "M")),
          identical(pcd$gsm, pheno$gsm), identical(colnames(dd$dens), pheno$gsm))

cohort_panels <- function() {
  ## a, c: cohort composition
  d <- pheno[, .(n = .N), by = .(group, sex)]
  d[, group := factor(group, levels = c("Control", "RA"))]
  d[, sex := factor(ifelse(sex == "F", "Female", "Male"), levels = c("Female", "Male"))]
  bar_lab <- function(fmt) geom_text(aes(label = sprintf(fmt, n, pct)), vjust = -0.3, size = TXT * 0.9, lineheight = 0.9, colour = INK)
  pct_y <- list(scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 20), expand = c(0, 0)), labs(y = "Percentage of samples"))
  half <- geom_hline(yintercept = 50, linetype = 2, colour = "grey50", linewidth = 0.35)
  dodge <- position_dodge(width = 0.8)
  bar_lw <- 0.8                                                                # unfilled bars: the outline carries the colour

  by_grp <- d[, .(n = sum(n)), by = group][, pct := 100 * n / N]
  pa <- ggplot(by_grp, aes(group, pct, colour = group)) + geom_col(fill = NA, width = 0.6, linewidth = bar_lw) + half + bar_lab("n = %d\n%.1f%%") +
    scale_colour_manual(values = grp_col) + pct_y + labs(x = NULL) + th

  sp <- rbind(readRDS(F$split_female_rds), readRDS(F$split_male_rds))
  stopifnot(!anyDuplicated(sp$gsm), all(sp$gsm %in% pheno$gsm), all(sp$fold %in% c("train", "test")))
  sp <- merge(sp, pheno[, .(gsm, group, sex)], by = "gsm"); Nsp <- nrow(sp)
  fold_col <- c(Training = "grey30", Test = "darkorange3")
  by_fold <- sp[, .(n = .N), by = fold][, pct := 100 * n / Nsp][, fold := factor(fold, levels = c("train", "test"), labels = c("Training", "Test"))]
  pb <- ggplot(by_fold, aes(fold, pct, colour = fold)) + geom_col(fill = NA, width = 0.6, linewidth = bar_lw) + bar_lab("n = %d\n%.1f%%") +
    scale_colour_manual(values = fold_col) + pct_y + labs(x = NULL) + th
  at4 <- c(Control = 1, RA = 2, Female = 3.2, Male = 4.2); x_stack <- 5.3
  fold_panel <- function(f) {
    z <- sp[fold == f]; nz <- nrow(z)
    dd <- rbind(z[, .(n = .N), by = .(lab = as.character(group))], z[, .(n = .N), by = .(lab = ifelse(sex == "F", "Female", "Male"))])
    dd[, `:=`(pct = 100 * n / nz, x = unname(at4[lab]))]
    sg <- z[, .(n = .N), by = .(sex, group)]                                     # stack, bottom to top: male control, male RA, female control, female RA
    sg <- sg[match(c("M Control", "M RA", "F Control", "F RA"), paste(sex, group))]
    sg[, `:=`(pct = 100 * n / nz, name = paste(ifelse(sex == "F", "Female", "Male"), group))]
    sg[, `:=`(ymax = cumsum(pct))][, `:=`(ymin = ymax - pct, ymid = ymax - pct / 2)]
    stopifnot(abs(max(sg$ymax) - 100) < 1e-8)
    ggplot(dd, aes(x, pct, colour = lab)) + geom_col(fill = NA, width = 0.8, linewidth = bar_lw) +
      annotate("segment", x = 0.45, xend = x_stack - 0.55, y = 50, yend = 50, linetype = 2, colour = "grey50", linewidth = 0.35) +   # the 50 % line stops before the stacked bar
      geom_text(aes(label = sprintf("n = %d\n%.1f%%", n, pct)), vjust = -0.3, size = TXT * 0.72, lineheight = 0.9, colour = INK) +
      geom_rect(data = sg, aes(xmin = x_stack - 0.375, xmax = x_stack + 0.375, ymin = ymin, ymax = ymax, colour = as.character(group)), fill = NA, linewidth = bar_lw, inherit.aes = FALSE) +
      geom_text(data = sg, aes(x = x_stack + 0.45, y = ymid, label = sprintf("%s\n%s\n%d (%.1f%%)", sub(" .*", "", name), group, n, pct), colour = as.character(group)), hjust = 0, size = TXT * 0.72, lineheight = 0.9, inherit.aes = FALSE) +
      scale_colour_manual(values = c(grp_col, sex_col)) +
      scale_x_continuous(breaks = c(dd$x, x_stack), labels = c(dd$lab, "Sex and\ngroup"), limits = c(0.45, 7.05), expand = c(0, 0)) +
      pct_y + labs(x = NULL) + th
  }
  pd <- fold_panel("train"); pe <- fold_panel("test")

  by_sg <- copy(d)[, Ns := sum(n), by = sex][, pct := 100 * n / Ns]
  ord_sex <- by_sg[group == "RA"][order(pct), as.character(sex)]               # sexes ordered by RA proportion, as Figure 3.1d
  by_sg[, xlab := factor(sprintf("%s\n(N=%d)", sex, Ns), levels = sapply(ord_sex, function(s) by_sg[sex == s, sprintf("%s\n(N=%d)", s, Ns[1])]))]
  pc <- ggplot(by_sg, aes(xlab, pct, colour = group)) + geom_col(fill = NA, width = 0.7, position = dodge, linewidth = bar_lw) + half +
    geom_text(aes(label = sprintf("%d\n%.1f%%", n, pct), group = group), position = dodge, vjust = -0.3, size = TXT * 0.85, lineheight = 0.9, colour = INK) +
    geom_text(aes(label = group, y = pct / 2), position = dodge, angle = 90, size = TXT) +   # group name in the outline colour, inside the bar
    scale_colour_manual(values = grp_col) + pct_y + labs(x = NULL) + th

  ## f-g: PCA of the 20,000 most variable probes
  pcd[, `:=`(pc1_lo = median(PC1) - 5 * mad(PC1), pc1_hi = median(PC1) + 5 * mad(PC1),
             pc2_lo = median(PC2) - 5 * mad(PC2), pc2_hi = median(PC2) + 5 * mad(PC2)), by = sex]
  stopifnot(identical(pcd$outlier, pcd$PC1 < pcd$pc1_lo | pcd$PC1 > pcd$pc1_hi | pcd$PC2 < pcd$pc2_lo | pcd$PC2 > pcd$pc2_hi))   # the dashed boxes are the rule that set the flag
  stopifnot(range(pcd$PC2) > -15.5, range(pcd$PC2) < 22)                       # fixed y window and legend rows below must contain every sample
  pcd[, sexlab := factor(ifelse(sex == "F", "Female", "Male"), levels = c("Female", "Male"))]
  box_df <- unique(pcd[, .(sex, pc1_lo, pc1_hi, pc2_lo, pc2_hi)]); out_df <- pcd[outlier == TRUE][order(gsm)]
  nudge <- list(GSM1051668 = c(0, -8.5), GSM1051791 = c(1.5, 0), GSM1052210 = c(1.5, 0))
  nudge_x <- sapply(out_df$gsm, function(g) if (g %in% names(nudge)) nudge[[g]][1] else 0)
  nudge_y <- sapply(out_df$gsm, function(g) if (g %in% names(nudge)) nudge[[g]][2] else 0)
  pca_panel <- function(var, pal, lab) ggplot(pcd, aes(PC1, PC2)) +
    geom_rect(data = box_df, aes(xmin = pc1_lo, xmax = pc1_hi, ymin = pc2_lo, ymax = pc2_hi), inherit.aes = FALSE, fill = NA, colour = "grey45", linetype = "22", linewidth = 0.3) +
    geom_point(aes(colour = .data[[var]], shape = outlier), size = 0.75, alpha = 0.75, stroke = 0.6) +
    geom_text_repel(data = out_df, aes(label = gsm), size = TXT * 0.8, fontface = "italic", colour = INK, min.segment.length = 0, segment.size = 0.25,
                    seed = PARAM$seed, max.overlaps = Inf, force = 0, hjust = 0, nudge_x = nudge_x, nudge_y = nudge_y) +
    grp_lab(lab, unname(pal), c(20, 17.6), -3.5) +
    scale_colour_manual(values = pal) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4)) + coord_cartesian(ylim = c(-15.5, 22)) + th
  pf <- pca_panel("group", grp_col, sprintf("● %s (n = %d)", names(grp_col), c(sum(pcd$group == "Control"), sum(pcd$group == "RA"))))
  pg <- pca_panel("sexlab", sex_col, sprintf("● %s (n = %d)", names(sex_col), c(sum(pcd$sex == "F"), sum(pcd$sex == "M"))))

  ## h: genome-wide beta-value density
  long <- data.table(beta = rep(dd$grid, times = ncol(dd$dens)), dens = as.vector(dd$dens), gsm = rep(colnames(dd$dens), each = length(dd$grid)))
  long <- merge(long, pheno[, .(gsm, group, outlier)], by = "gsm"); setorder(long, gsm, beta)
  mean_dt <- long[outlier == FALSE, .(dens = mean(dens)), by = .(group, beta)]
  out_dt  <- long[outlier == TRUE]
  cohort_mean <- long[outlier == FALSE, .(ref = mean(dens)), by = beta]
  lab_pt <- rbindlist(lapply(split(out_dt, out_dt$gsm), function(o) {        # the outlier that departs from the cohort in the 0.3-0.7 range
    o <- merge(o, cohort_mean, by = "beta")[beta > 0.3 & beta < 0.7][which.max(dens - ref)]
    o[, .(gsm, beta, dens, dev = dens - ref)] }))[dev > 0.1]
  y_top <- max(long$dens) * 1.06
  ph <- ggplot() +
    geom_line(data = long[outlier == FALSE], aes(beta, dens, group = gsm, colour = group), linewidth = 0.12, alpha = 0.10) +
    geom_line(data = mean_dt, aes(beta, dens, group = group, colour = group), linewidth = 0.8) +
    geom_line(data = out_dt, aes(beta, dens, group = gsm), colour = "black", linetype = "22", linewidth = 0.4) +
    annotate("text", x = 0.02, y = y_top * 1.24, label = "unmethylated\npeak", colour = MUTED, size = TXT * 0.85, vjust = 1, hjust = 0, lineheight = 0.9) +
    annotate("text", x = 0.98, y = y_top * 1.24, label = "methylated\npeak", colour = MUTED, size = TXT * 0.85, vjust = 1, hjust = 1, lineheight = 0.9) +
    annotate("segment", x = lab_pt$beta - 0.02, xend = lab_pt$beta, y = lab_pt$dens + 0.5, yend = lab_pt$dens + 0.03, linewidth = 0.3, colour = INK) +
    annotate("text", x = lab_pt$beta - 0.02, y = lab_pt$dens + 0.55, label = lab_pt$gsm, size = TXT * 0.85, vjust = 0, hjust = 0.7, colour = INK) +
    grp_lab(c(sprintf("● Control (n = %d)", sum(pheno$group == "Control")), sprintf("● RA (n = %d)", sum(pheno$group == "RA")), sprintf("- - PCA outliers (n = %d)", sum(pheno$outlier))),
            c(unname(grp_col), "black"), c(4.5, 4.1, 3.7), 0.25) +
    scale_colour_manual(values = grp_col) +
    scale_x_continuous(breaks = seq(0, 1, 0.2), expand = expansion(mult = 0.01)) + scale_y_continuous(breaks = 0:4, expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, y_top * 1.26)) + labs(x = expression(paste(beta, "-value")), y = "Density") + th

  list(panels = panel_set(c("Cohort by group", sprintf("Train/test split (N = %d)", Nsp), "Group within each sex", sprintf("Training set (n = %d)", sum(sp$fold == "train")),
                            sprintf("Test set (n = %d)", sum(sp$fold == "test")), "PCA: disease group", "PCA: sex", "Beta-value density"),
                          list(pa, pb, pc, pd, pe, pf, pg, ph)),
       title = NULL)                                                          # no in-plot title: the caption carries it (as in the other project figures)
}

celltype_panels <- function() {                                                # g-m: cell-type fractions, RA vs control within each sex
  ct  <- fread(file.path(CT_TAB, "celltype_fractions.csv"))
  tst <- fread(file.path(CT_TAB, "celltype_sex_group_tests.csv"))
  stopifnot(identical(ct$gsm, pheno$gsm))
  celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
  ct_label <- c(B = "B cells", NK = "NK cells", CD4T = "CD4+ T cells", CD8T = "CD8+ T cells", Mono = "Monocytes", Neutro = "Neutrophils", Eosino = "Eosinophils")
  p_stars <- function(p) if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
  at <- c("F Control" = 1, "F RA" = 2, "M Control" = 3.6, "M RA" = 4.6)
  ct[, grp4 := paste(sex, group)]; ct[, x := at[grp4]]
  ct_panel <- function(k) {
    x <- ct[[k]]; yr <- range(x); rg <- diff(yr); yb <- yr[2] + 0.07 * rg; tk <- 0.025 * rg
    br <- rbindlist(lapply(c("F", "M"), function(s) {
      xs <- if (s == "F") at[1:2] else at[3:4]; mark <- p_stars(tst[cell == k][[paste0("p_RAvsControl_", s)]])
      data.table(sex = s, x1 = xs[[1]], x2 = xs[[2]], mark = mark, ymark = yb + (if (mark == "ns") 0.06 else 0.03) * rg) }))
    ggplot(ct, aes(x = x)) +
      geom_boxplot(aes(y = .data[[k]], group = grp4, fill = group), width = 0.62, colour = "grey25", linewidth = 0.3, median.linewidth = 0.8,
                   outlier.size = 0.35, outlier.colour = "grey40", outlier.alpha = 0.6) +
      geom_segment(data = br, aes(x = x1, xend = x2, y = yb, yend = yb), inherit.aes = FALSE, linewidth = 0.3, colour = "grey25") +
      geom_segment(data = br, aes(x = x1, xend = x1, y = yb - tk, yend = yb), inherit.aes = FALSE, linewidth = 0.3, colour = "grey25") +
      geom_segment(data = br, aes(x = x2, xend = x2, y = yb - tk, yend = yb), inherit.aes = FALSE, linewidth = 0.3, colour = "grey25") +
      geom_text(data = br, aes(x = (x1 + x2) / 2, y = ymark, label = mark, size = ifelse(mark == "ns", TXT, TXT * 1.5)), inherit.aes = FALSE, colour = INK, vjust = 0.3) +
      scale_size_identity() + scale_fill_manual(values = grp_col) +
      scale_x_continuous(breaks = unname(at), labels = c("Control\nFemale", "RA\nFemale", "Control\nMale", "RA\nMale"), limits = c(0.4, 5.2), expand = c(0, 0)) +
      scale_y_continuous(expand = expansion(mult = c(0.03, 0.02))) +
      coord_cartesian(ylim = c(yr[1], yr[2] + 0.22 * rg)) + labs(x = NULL, y = "Estimated fraction") + th
  }
  list(panels = panel_set(unname(ct_label[celltypes]), lapply(celltypes, ct_panel)),
       title = NULL)                                                          # no in-plot title: the caption carries it
}

sva_panels <- function() {                                                     # a-h: effect of the SVA/covariate adjustment (training fold), before and after
  bx <- fread(file.path(SVA_TAB, "preprocessing_effect_boxplot_summary.csv"))
  ps <- fread(file.path(SVA_TAB, "preprocessing_effect_pca_scores.csv"))
  n_tr <- ps[stage == "before", .N, by = sex]; n_tr <- setNames(n_tr$N, n_tr$sex)
  stopifnot(nrow(bx) == 2 * sum(n_tr))
  stage_col <- c(Before = "grey70", After = "cyan4")
  bx[, stage := factor(ifelse(grepl("^BEFORE", stage), "Before", "After"), levels = c("Before", "After"))]
  ps[, stage := factor(stage, levels = c("before", "after"), labels = c("Before", "After"))]
  ps[, group := factor(group, levels = c("Control", "RA"))]

  box_pp <- function(sx, st) {
    d <- bx[sex == sx]; ord <- d[stage == "Before"][order(middle), sample]; yr <- range(d[, c(ymin, ymax)])
    d <- d[stage == st][, sample := factor(sample, levels = ord)]
    ggplot(d, aes(sample)) +
      geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax), stat = "identity", fill = stage_col[[st]], colour = "grey25", linewidth = 0.1, width = 0.9) +
      scale_x_discrete(expand = expansion(add = 2)) + scale_y_continuous(limits = yr + c(-1, 1) * 0.03 * diff(yr), expand = c(0, 0)) +
      labs(x = "Sample", y = "M-value (top 20,000 probes)") + th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }

  ell_pp <- function(d) { ld <- layer_data(ggplot(d, aes(PC1, PC2, group = group)) + stat_ellipse(type = "norm", level = 0.9)); list(x = range(ld$x), y = range(ld$y)) }
  pca_pp <- function(sx, st) {
    d <- ps[sex == sx]
    xr <- range(sapply(split(d, d$stage), function(z) c(range(z$PC1), ell_pp(z)$x)))
    yr <- range(sapply(split(d, d$stage), function(z) c(range(z$PC2), ell_pp(z)$y)))
    rgx <- diff(xr); rgy <- diff(yr); z <- d[stage == st]
    ggplot(z, aes(PC1, PC2)) +
      geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.25, colour = "grey45") + geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.25, colour = "grey45") +
      stat_ellipse(aes(colour = group, group = group), type = "norm", level = 0.9, linewidth = 0.35, alpha = 0.7) +
      geom_point(aes(colour = group), size = 0.75, alpha = 0.75, stroke = 0.6) +
      grp_lab(sprintf("● %s (n = %d)", names(grp_col), c(sum(z$group == "Control"), sum(z$group == "RA"))), unname(grp_col), yr[2] + c(0.17, 0.10) * rgy, xr[1] - 0.02 * rgx) +
      scale_colour_manual(values = grp_col) +
      coord_cartesian(xlim = xr + c(-1, 1) * 0.03 * rgx, ylim = c(yr[1] - 0.03 * rgy, yr[2] + 0.22 * rgy), expand = FALSE) +
      labs(x = sprintf("PC1: %.1f%% expl.var", z$var1[1]), y = sprintf("PC2: %.1f%% expl.var", z$var2[1])) + th
  }
  list(panels = panel_set(c("Female, before adjustment", "Female, after adjustment", "Male, before adjustment", "Male, after adjustment",
                            "PCA female, before adjustment", "PCA female, after adjustment", "PCA male, before adjustment", "PCA male, after adjustment"),
                          list(box_pp("Female", "Before"), box_pp("Female", "After"), box_pp("Male", "Before"), box_pp("Male", "After"),
                               pca_pp("Female", "Before"), pca_pp("Female", "After"), pca_pp("Male", "Before"), pca_pp("Male", "After"))),
       title = NULL)
}

GRID   <- "ABC\nDEF\nG##"                                                      # COHORT2: seven panels; the empty cells are the two after the last panel
GRID_8 <- "ABC\nDEF\nGH#"                                                      # COHORT_3: eight panels

render_raw <- function(fig, w_px, h_px) {
  f <- tempfile(fileext = ".png")
  ggsave(f, fig, width = w_px / FIG$res, height = h_px / FIG$res, dpi = FIG$res, bg = "white", device = ragg::agg_png)
  image_read(f)
}
render <- function(fig, w_px, h_px) image_trim(render_raw(fig, w_px, h_px))
box_edges <- function(im) {
  r <- image_data(image_convert(im, colorspace = "gray"), "gray")
  a <- matrix(as.integer(r[1, , ]), nrow = dim(r)[2]) < 140
  run <- apply(a, 1, function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L })
  x <- which(run > 0.5 * max(run)); c(left = min(x), right = max(x), width = nrow(a))   # box borders are the longest dark vertical runs
}

slug <- function(x) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))

ink_runs <- function(has_ink, min_gap) {                                       # start/end of runs of TRUE, runs closer than min_gap merged
  idx <- which(has_ink); brk <- which(diff(idx) > min_gap)
  data.frame(start = idx[c(1, brk + 1)], end = idx[c(brk, length(idx))])
}
longest_run <- function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L }
save_panels <- function(out, stem, letters_, labs_, has_title = TRUE, pad = 8) {
  n <- length(letters_); W <- image_info(out)$width
  g <- matrix(as.integer(image_data(image_convert(out, colorspace = "gray"), "gray")[1, , ]), nrow = W)   # g[x, y]: grey level
  bands <- ink_runs(colSums(g < 250) > 0, 28)                                   # row bands
  if (has_title) bands <- bands[-1, , drop = FALSE]                               # the first band is the title
  stopifnot(nrow(bands) == ceiling(n / 3))
  cuts <- list()
  for (r in seq_len(nrow(bands))) {
    ys <- bands$start[r]:bands$end[r]
    y_top <- ys[which(sapply(ys, function(y) longest_run(g[, y] < 150)) >= 300)[1]]   # top border of the header strips of this row
    fill <- g[, y_top + 4] >= 238 & g[, y_top + 4] <= 242                       # strip fill (grey94), read just inside the border, above the strip text
    strips <- ink_runs(fill, 5); strips <- strips[strips$end - strips$start >= 300, , drop = FALSE]
    stopifnot(nrow(strips) == min(3, n - 3 * (r - 1)))                          # one strip per panel of this row
    ink_x <- range(which(rowSums(g[, ys, drop = FALSE] < 250) > 0))
    left <- c(ink_x[1], strips$end[-nrow(strips)] + 8); right <- c(left[-1] - 1, ink_x[2])
    for (k in seq_len(nrow(strips))) cuts[[length(cuts) + 1]] <- sprintf("%dx%d+%d+%d", right[k] - left[k] + 1, length(ys), left[k] - 1, bands$start[r] - 1)
  }
  ims <- lapply(cuts, function(ct) image_border(image_trim(image_crop(out, ct)), "white", sprintf("%dx%d", pad, pad)))
  w <- max(sapply(ims, function(i) image_info(i)$width)); h <- max(sapply(ims, function(i) image_info(i)$height))
  for (i in seq_len(n))
    image_write(image_extent(ims[[i]], sprintf("%dx%d", w, h), gravity = "northwest", color = "white"),
                file.path(DIR$indiv, sprintf("%s_%s_%s.png", stem, letters_[i], slug(labs_[i]))), format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  say(sprintf("wrote %d individual panels, %d x %d px each, to FIGURE/individual/ (%s_*.png)", n, w, h, stem))
}

combine_figure <- function(file, panels, letters_, title, design = GRID) {
  labs_ <- names(panels)
  pn <- Map(tag, panels, letters_); names(pn) <- LETTERS[seq_along(pn)]
  ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
  fig <- wrap_plots(pn, design = design, widths = rep(1, 3), heights = rep(1, 3)) + (if (is.null(title)) plot_annotation(theme = ttl_theme) else plot_annotation(title = title, theme = ttl_theme))
  w0 <- FIG$w - 2 * MARGIN_PX; h0 <- FIG$h - 2 * MARGIN_PX; dw <- w0; dh <- h0
  for (pass in 1:4) {
    im <- render(fig, dw, dh); ii <- image_info(im); e <- box_edges(im)
    gut_l <- e[["left"]] - 1; gut_r <- e[["width"]] - e[["right"]]
    tw <- FIG$w - 2 * MARGIN_PX - (gut_l - gut_r)
    if (abs(ii$width - tw) <= 1 && abs(ii$height - h0) <= 1) break
    dw <- dw + (tw - ii$width); dh <- dh + (h0 - ii$height)
  }
  stopifnot(abs(ii$width - tw) <= 2, abs(ii$height - h0) <= 2)
  off_x <- round((FIG$w - (e[["right"]] - e[["left"]] + 1)) / 2) - e[["left"]] + 1
  off_y <- (FIG$h - ii$height) %/% 2
  out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
  image_write(out, file.path(DIR$fig, file), format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  say(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", file, pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
  save_panels(out, sub("\\.png$", "", file), letters_, labs_, has_title = !is.null(title))
  invisible(file.path(DIR$fig, file))
}

JOBS <- list(
  list(file = "COHORT.png",   letters = letters[1:8],  build = cohort_panels,   design = GRID_8, inputs = c(F$split_female_rds, F$split_male_rds)),
  list(file = "COHORT2.png",  letters = letters[9:15], build = celltype_panels, design = GRID,   inputs = file.path(CT_TAB, c("celltype_fractions.csv", "celltype_sex_group_tests.csv"))),
  list(file = "COHORT_3.png", letters = letters[1:8],  build = sva_panels,      design = GRID_8, inputs = file.path(SVA_TAB, c("preprocessing_effect_boxplot_summary.csv", "preprocessing_effect_pca_scores.csv"))))
for (job in JOBS) {
  miss <- job$inputs[!file.exists(job$inputs)]
  if (length(miss)) { say(sprintf("skipped %s: missing %s", job$file, paste(sub(paste0(ROOT, "/"), "", miss, fixed = TRUE), collapse = ", "))); next }
  s <- job$build()
  combine_figure(job$file, s$panels, job$letters, s$title, job$design)
}
