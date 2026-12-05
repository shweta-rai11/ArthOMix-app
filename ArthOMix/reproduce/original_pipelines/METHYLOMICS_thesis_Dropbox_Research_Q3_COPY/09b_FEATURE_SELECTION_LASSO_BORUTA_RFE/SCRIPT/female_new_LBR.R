#!/usr/bin/env Rscript
# female_new_LBR.R -- draws the female feature-selection figure of the LASSO + Boruta + RFE design
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE", "6_modDMR_LBR", "1_selection")
SFX <- "_lbr_moduledmr"
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"; MUTED <- "grey45"
update_geom_defaults("text", list(family = FONT))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
sel_col <- c(LASSO = "#E69F00", Boruta = "#CC79A7", RFE = "#0072B2", majority = "#4d4d4d", consensus = "#a6a6a6")
LABEL_MAX <- 17                                             # characters of gene name kept in a bar label
TOPN <- 12

IN <- c("ensemble_votes_female_lbr_moduledmr.csv",
        "feature_selection_summary_female_lbr_moduledmr.csv",
        "lasso_selection_frequency_female_lbr_moduledmr.csv",
        "boruta_decision_female_lbr_moduledmr.csv",
        "boruta_importance_female_lbr_moduledmr.csv",
        "boruta_shadow_female_lbr_moduledmr.csv",
        "rfe_profile_female_lbr_moduledmr.csv",
        "rfe_importance_female_lbr_moduledmr.csv",
        "lasso_cv_curve_female_moduledmr.csv",
        "lasso_path_female_moduledmr.csv")
miss <- IN[!file.exists(fs_tab(IN))]
if (length(miss)) stop("missing feature-selection table(s): ", paste(miss, collapse = ", "), " -- run the upstream scripts listed at the top of this file first")

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        legend.text = element_text(size = BASE - 1), legend.title = element_text(size = BASE - 1),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE)
tag <- function(p, l) p + labs(tag = l)
vseg <- function(x, y1) annotate("segment", x = x, xend = x, y = -Inf, yend = y1, linetype = "dashed", linewidth = 0.4, colour = "grey40")   # dashed marker that stops below the in-panel annotation

data("probe.features", package = "ChAMPdata", envir = environment()); PF <- get("probe.features")
gene_raw <- function(cpg) { g <- as.character(PF[cpg, "gene"]); g[is.na(g)] <- ""; g }
gene_lab <- function(cpg) {                                 # "GENE1/GENE2", truncated; "" when unannotated
  vapply(gene_raw(cpg), function(g) { u <- unique(strsplit(g, ";")[[1]]); u <- u[u != ""]; s <- paste(u, collapse = "/")
    if (nchar(s) > LABEL_MAX) paste0(substr(s, 1, LABEL_MAX - 2), "..") else s }, "", USE.NAMES = FALSE)
}
cpg_lab <- function(cpg) { g <- gene_lab(cpg); ifelse(g == "", cpg, sprintf("%s (%s)", cpg, g)) }

load_sex <- function(sx) {
  f <- function(stem, sfx = SFX) fread(fs_tab(sprintf("%s_%s%s.csv", stem, sx, sfx)))
  d <- list(sx = sx, votes = f("ensemble_votes"), sums = f("feature_selection_summary"), lasso = f("lasso_selection_frequency"),
            bdec = f("boruta_decision"), bimp = f("boruta_importance"), bshadow = f("boruta_shadow"), rfep = f("rfe_profile"), rfei = f("rfe_importance"),
            cv = f("lasso_cv_curve", "_moduledmr"), path = f("lasso_path", "_moduledmr"))
  d$pool <- d$sums$n_input[1]; d$ntrain <- d$sums$n_train[1]
  stopifnot(d$votes[n_votes >= 2, .N] == d$sums[grepl("^Majority", method), n_selected],
            setequal(d$bdec[decision == "Confirmed", cpg], d$votes[in_Boruta == TRUE, cpg]),
            setequal(d$lasso[freq >= 0.5, cpg], d$votes[in_LASSO == TRUE, cpg]))
  d
}

lasso_cv_panel <- function(d) {
  cv <- d$cv; lm <- cv[is_lambda_min == TRUE]
  ggplot(cv, aes(log_lambda, deviance)) +
    geom_ribbon(aes(ymin = deviance - cvsd, ymax = deviance + cvsd), fill = "grey88") +
    geom_line(linewidth = 0.55, colour = sel_col["LASSO"]) +
    vseg(lm$log_lambda, max(cv$deviance + cv$cvsd) - 0.3 * diff(range(cv$deviance))) +
    geom_point(data = lm, size = 1.8, colour = "firebrick") +
    annotate("text", x = max(cv$log_lambda), y = max(cv$deviance + cv$cvsd), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95,
             label = sprintf("min at %.1f\n%d nonzero", lm$log_lambda, lm$nzero)) +
    scale_x_continuous(breaks = scales::breaks_pretty(3)) + scale_y_continuous(breaks = scales::breaks_pretty(3)) +
    labs(x = "log(lambda)", y = "CV deviance") + th
}
lasso_path_panel <- function(d) {
  p <- copy(d$path); keep <- d$votes[in_LASSO == TRUE, cpg]; p[, sel := cpg %in% keep]
  lm <- d$cv[is_lambda_min == TRUE, log_lambda]
  ggplot(p, aes(log_lambda, coef, group = cpg)) +
    geom_line(data = p[sel == FALSE], linewidth = 0.2, colour = "grey78", alpha = 0.8) +
    geom_line(data = p[sel == TRUE], linewidth = 0.45, colour = sel_col["LASSO"]) +
    vseg(lm, max(p$coef) - 0.2 * diff(range(p$coef))) +
    annotate("text", x = max(p$log_lambda), y = max(p$coef), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, label = sprintf("%d selected", length(keep))) +
    scale_x_continuous(breaks = scales::breaks_pretty(3)) + scale_y_continuous(breaks = scales::breaks_pretty(3)) +
    labs(x = "log(lambda)", y = "Coefficient") + th
}
rank_x <- function(n) {
  if (n > 60) scale_x_log10(limits = c(1, n), breaks = c(1, 10, 100, 1000)[c(1, 10, 100, 1000) <= n], expand = expansion(mult = c(0.02, 0.05)))
  else scale_x_continuous(limits = c(0.5, n + 0.5), breaks = unique(round(seq(1, n, length.out = 3))), expand = c(0, 0))
}
## labelled top-CpG bars: probe identifier and nearest gene written on each bar
top_bars <- function(dt, xlab, xmax, note, digits = 2) {   # dt: cpg, val, col (already ordered, best first)
  dt <- copy(dt)[seq_len(min(.N, TOPN))]; n <- nrow(dt)
  dt[, `:=`(y = n:1, lab = sprintf("%d. %s", seq_len(.N), cpg_lab(cpg)), txt = formatC(val, format = "f", digits = digits))]
  p <- ggplot(dt) + geom_rect(aes(xmin = 0, xmax = val, ymin = y - 0.4, ymax = y + 0.4, fill = col), colour = NA, alpha = 0.55)
  p + geom_text(aes(x = xmax * 0.02, y = y, label = lab), hjust = 0, size = TXT - 0.75, colour = INK) +
    geom_text(aes(x = xmax * 0.99, y = y, label = txt), hjust = 1, size = TXT - 0.75, colour = INK, fontface = "bold") +
    annotate("text", x = xmax * 0.99, y = n + 1.15, label = note, hjust = 1, size = TXT - 0.75, colour = MUTED) +
    scale_fill_identity() + scale_x_continuous(limits = c(0, xmax), breaks = scales::breaks_pretty(3), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, n + 1.6), expand = c(0, 0)) + labs(x = xlab, y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
}
lasso_top_panel <- function(d) {
  lam <- unique(d$path$log_lambda); lam <- lam[which.min(abs(lam - d$cv[is_lambda_min == TRUE, log_lambda]))]     # coefficient at lambda.min breaks ties in the frequency
  x <- merge(copy(d$lasso), d$path[log_lambda == lam, .(cpg, coef)], by = "cpg", all.x = TRUE); x[is.na(coef), coef := 0]
  x <- x[order(-freq, -abs(coef))]; k <- sum(x$freq >= 0.5)
  top_bars(x[, .(cpg, val = freq, col = ifelse(freq >= 0.5, sel_col["LASSO"], "grey70"))], "Selection frequency", 1,
           if (k == 0) sprintf("none reaches 0.5 (top %d shown)", TOPN) else sprintf("top %d of %d kept", min(TOPN, k), k))
}
BO_COL <- c(Confirmed = unname(sel_col["Boruta"]), Tentative = "grey45", Rejected = "grey78")
boruta_rank_panel <- function(d) {
  b <- copy(d$bimp)[order(-medianImp)][, rank := .I]; n <- nrow(b); thr <- d$bshadow$shadowMax
  b[, decision := factor(decision, levels = names(BO_COL))]
  nc <- sum(b$decision == "Confirmed"); nt <- sum(b$decision == "Tentative")
  ggplot(b, aes(rank, medianImp)) +
    geom_hline(yintercept = thr, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_point(aes(colour = decision), size = 0.9) + scale_colour_manual(values = BO_COL, guide = "none") +
    annotate("text", x = n, y = max(b$medianImp), label = sprintf("%d confirmed\n%d tentative", nc, nt), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    rank_x(n) + scale_y_continuous(breaks = scales::breaks_pretty(3)) +
    labs(x = "CpG rank", y = "Median importance") + th
}
boruta_top_panel <- function(d) {
  b <- copy(d$bimp)[order(-medianImp)]; k <- sum(b$decision == "Confirmed")
  top_bars(b[, .(cpg, val = medianImp, col = ifelse(decision == "Confirmed", sel_col["Boruta"], ifelse(decision == "Tentative", "grey55", "grey78")))],
           "Median importance (Z score)", ceiling(max(b$medianImp) * 1.1), sprintf("top %d of %d confirmed", min(TOPN, k), k), digits = 1)
}
rfe_curve_panel <- function(d) {
  s <- copy(d$rfep); s[, `:=`(lo = Accuracy - AccuracySD, hi = Accuracy + AccuracySD)]; k <- which.max(s$Accuracy); n <- max(s$Variables)
  ggplot(s, aes(Variables, Accuracy)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey88") +
    geom_line(linewidth = 0.55, colour = sel_col["RFE"]) + geom_point(size = 0.8, colour = sel_col["RFE"]) +
    vseg(s$Variables[k], 0.86) +
    geom_point(data = s[k], size = 1.8, colour = "firebrick") +
    annotate("text", x = min(n, s$Variables[k] / 1.25), y = 0.29, label = sprintf("max at %d\naccuracy %.2f", s$Variables[k], s$Accuracy[k]), hjust = 1, vjust = 0, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    scale_x_log10(limits = c(1, n), breaks = c(1, 10, 100, 1000)[c(1, 10, 100, 1000) <= n], expand = expansion(mult = c(0.02, 0.05))) +
    scale_y_continuous(limits = c(0.25, 0.9), breaks = c(0.4, 0.6, 0.8)) +
    labs(x = "CpGs kept", y = "CV accuracy") + th
}
rfe_top_panel <- function(d) {
  kept <- d$votes[in_RFE == TRUE, cpg]; r <- copy(d$rfei)[cpg %in% kept][order(-importance)]
  stopifnot(nrow(r) == length(kept))
  top_bars(r[, .(cpg, val = importance, col = sel_col["RFE"])], "RF importance (final subset)", ceiling(max(r$importance) * 1.1), sprintf("top %d of %s kept", min(TOPN, nrow(r)), fmt(nrow(r))), digits = 1)
}
count_panel <- function(d) {
  s <- d$sums; n_in <- s$n_input[1]; meth <- s$method
  lab <- ifelse(grepl("^Majority", meth), "At least 2 of 3", ifelse(grepl("^Consensus", meth), "All 3", meth))
  col <- ifelse(meth == "LASSO", sel_col["LASSO"], ifelse(meth == "Boruta", sel_col["Boruta"], ifelse(meth == "RFE", sel_col["RFE"], ifelse(grepl("^Majority", meth), sel_col["majority"], sel_col["consensus"]))))
  dt <- data.table(what = lab, n = s$n_selected, col = unname(col), y = rev(seq_len(nrow(s)))); dt[, pct := 100 * n / n_in]; ny <- nrow(dt)
  ggplot(dt) +
    geom_rect(aes(xmin = 0, xmax = pct, ymin = y - 0.38, ymax = y - 0.02, fill = col), colour = "grey30", linewidth = 0.25) +
    geom_text(aes(x = 2, y = y + 0.22, label = what), hjust = 0, size = TXT - 0.4, colour = INK) +
    geom_text(aes(x = 100, y = y + 0.22, label = fmt(n)), hjust = 1, size = TXT - 0.4, colour = INK) +
    scale_fill_identity() + scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.04))) + scale_y_continuous(limits = c(0.5, ny + 0.6), expand = c(0, 0)) +
    labs(x = sprintf("%% of %s CpGs", fmt(n_in)), y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
}

build_figure <- function(sx) {
  d <- load_sex(sx)
  pn <- list(
    lasso_cv_panel(d) |> boxed("LASSO: CV deviance"), lasso_path_panel(d) |> boxed("LASSO: coefficient path"), lasso_top_panel(d) |> boxed("LASSO: top CpGs"),
    boruta_rank_panel(d) |> boxed("Boruta: importance by rank"), boruta_top_panel(d) |> boxed("Boruta: top CpGs"),
    rfe_curve_panel(d) |> boxed("RFE: CV accuracy"), rfe_top_panel(d) |> boxed("RFE: top-ranked CpGs"), count_panel(d) |> boxed("CpGs kept per selector"))
  pn <- Map(tag, pn, letters[seq_along(pn)]); names(pn) <- LETTERS[seq_along(pn)]
  ttl <- if (sx == "pooled") sprintf("LASSO / Boruta / RFE feature selection, combined: %s unique module x DMR candidate CpGs, training fold n = %d", fmt(d$pool), d$ntrain)
         else sprintf("LASSO / Boruta / RFE feature selection, %s: %s module x DMR candidate CpGs, training fold n = %d", sx, fmt(d$pool), d$ntrain)
  ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
  wrap_plots(pn, design = "ABC\nDE#\nFGH", widths = rep(1, 3), heights = rep(1, 3)) + plot_annotation(title = ttl, theme = ttl_theme)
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

JOBS <- list(list(sx = "female", file = "Figure1_LBR_FEMALE_selection.png"))
for (job in JOBS) {
  fig <- build_figure(job$sx)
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
  dir.create(DIR$fig, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(DIR$fig, job$file)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
}
