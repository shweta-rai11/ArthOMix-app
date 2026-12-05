#!/usr/bin/env Rscript
# 55_feature_selection_composites.R -- Figure1_FEMALE_selection.png, Figure1_MALE_selection.png
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
SFX <- "_moduledmr"
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"; MUTED <- "grey45"
update_geom_defaults("text", list(family = FONT))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
sel_col <- c(LASSO = "#E69F00", RF = "#009E73", SVMRFE = "#0072B2", majority = "#4d4d4d", consensus = "#a6a6a6")
LABEL_MAX <- 17                                             # characters of gene name kept in a bar label
TOPN <- 12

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
no_axes <- theme(axis.text = element_text(colour = NA), axis.ticks = element_line(colour = NA), axis.title = element_text(colour = NA), panel.grid.major = element_blank(), panel.grid.minor = element_blank())
vseg <- function(x, y1) annotate("segment", x = x, xend = x, y = -Inf, yend = y1, linetype = "dashed", linewidth = 0.4, colour = "grey40")   # dashed marker that stops below the in-panel annotation

data("probe.features", package = "ChAMPdata", envir = environment()); PF <- get("probe.features")
gene_raw <- function(cpg) { g <- as.character(PF[cpg, "gene"]); g[is.na(g)] <- ""; g }
gene_lab <- function(cpg) {                                 # "GENE1/GENE2", truncated; "" when unannotated
  vapply(gene_raw(cpg), function(g) { u <- unique(strsplit(g, ";")[[1]]); u <- u[u != ""]; s <- paste(u, collapse = "/")
    if (nchar(s) > LABEL_MAX) paste0(substr(s, 1, LABEL_MAX - 2), "..") else s }, "", USE.NAMES = FALSE)
}
cpg_lab <- function(cpg) { g <- gene_lab(cpg); ifelse(g == "", cpg, sprintf("%s (%s)", cpg, g)) }
n_genes <- function(cpg) { g <- unlist(strsplit(gene_raw(cpg), ";")); length(unique(g[g != ""])) }

load_sex <- function(sx) {
  f <- function(stem) fread(fs_tab(sprintf("%s_%s%s.csv", stem, sx, SFX)))
  d <- list(sx = sx, votes = f("ensemble_votes"), sums = f("feature_selection_summary"), lasso = f("lasso_selection_frequency"), rf = f("rf_importance"),
            svm = f("svmrfe_rank"), cv = f("lasso_cv_curve"), path = f("lasso_path"), oob = f("rf_oob_curve"), rfp = f("rf_panel_importance"))
  d$pool <- d$sums$n_input[1]; d$ntrain <- d$sums$n_train[1]
  stopifnot(d$votes[n_votes >= 2, .N] == d$sums[grepl("^Majority", method), n_selected])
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
lasso_freq_panel <- function(d) {
  f <- copy(d$lasso)[order(-freq)][, rank := .I]; n <- nrow(f)
  ggplot(f, aes(rank, freq)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_point(size = 0.9, colour = sel_col["LASSO"]) +
    annotate("text", x = n, y = 0.93, label = sprintf("%d kept\nmax %.2f", sum(f$freq >= 0.5), max(f$freq)), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    rank_x(n) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "CpG rank", y = "Frequency") + th
}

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

rf_oob_panel <- function(d) {
  o <- d$oob; l <- melt(o, id.vars = "trees", variable.name = "what", value.name = "err"); fin <- o[.N]
  cols <- c(OOB = "grey20", Control = "#2166AC", RA = "#B2182B")
  lab <- data.table(what = c("OOB", "Control", "RA"), y = c(0.585, 0.52, 0.455), txt = sprintf(c("OOB  %.2f", "Control  %.2f", "RA  %.2f"), c(fin$OOB, fin$Control, fin$RA)))
  ggplot(l, aes(trees, err, colour = what, linetype = what)) + geom_line(linewidth = 0.5, na.rm = TRUE) +
    geom_text(data = lab, aes(x = 500, y = y, label = txt, colour = what), hjust = 1, size = TXT - 0.55, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = cols, guide = "none") + scale_linetype_manual(values = c(OOB = "solid", Control = "dashed", RA = "dotted"), guide = "none") +
    scale_x_continuous(limits = c(0, 500), breaks = c(0, 250, 500)) + scale_y_continuous(limits = c(0, 0.62), breaks = c(0, 0.2, 0.4, 0.6), labels = c("0", "0.2", "0.4", "0.6")) +
    labs(x = "Trees", y = "Error rate") + th
}
rf_gini_panel <- function(d) {
  r <- copy(d$rf)[order(-MeanDecreaseGini)][, rank := .I]; r[, rel := MeanDecreaseGini / max(MeanDecreaseGini)]; n <- nrow(r)
  cut <- mean(r$MeanDecreaseGini) / max(r$MeanDecreaseGini); r[, kept := MeanDecreaseGini > mean(MeanDecreaseGini)]
  ggplot(r, aes(rank, rel)) +
    geom_hline(yintercept = cut, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_point(aes(colour = kept), size = 0.9) + scale_colour_manual(values = c(`TRUE` = unname(sel_col["RF"]), `FALSE` = "grey70"), guide = "none") +
    annotate("text", x = n, y = 0.93, label = sprintf("%s kept", fmt(sum(r$kept))), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK) +
    rank_x(n) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "CpG rank", y = "Relative Gini") + th
}
rf_top_panel <- function(d) {
  r <- copy(d$rf)[order(-MeanDecreaseGini)]; cut <- mean(r$MeanDecreaseGini); k <- sum(r$MeanDecreaseGini > cut)
  top_bars(r[, .(cpg, val = MeanDecreaseGini, col = ifelse(MeanDecreaseGini > cut, sel_col["RF"], "grey70"))], "Mean decrease in Gini", ceiling(max(r$MeanDecreaseGini) * 11) / 10,
           sprintf("top %d of %s kept", TOPN, fmt(k)))
}
rf_panel_top <- function(d) {
  r <- copy(d$rfp)[order(-MeanDecreaseGini)]
  top_bars(r[, .(cpg, val = MeanDecreaseGini, col = sel_col["majority"])], "Mean decrease in Gini", ceiling(max(r$MeanDecreaseGini) * 1.1),
           sprintf("top %d of %d panel CpGs", TOPN, nrow(r)), digits = 1)
}

svm_curve_panel <- function(d) {
  s <- copy(d$svm)[order(rank)]; k <- which.min(s$cv_error_at_k); n <- nrow(s); ymax <- max(0.55, max(s$cv_error_at_k) * 1.05)
  ggplot(s, aes(rank, cv_error_at_k)) +
    geom_line(linewidth = 0.55, colour = sel_col["SVMRFE"]) +
    vseg(k, ymax * 0.62) +
    geom_point(data = s[k], size = 1.8, colour = "firebrick") +
    annotate("text", x = n, y = ymax * 0.98, label = sprintf("min at %d\nerror %.2f", k, s$cv_error_at_k[k]), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    rank_x(n) + scale_y_continuous(limits = c(0, ymax), breaks = c(0, 0.2, 0.4), labels = c("0", "0.2", "0.4")) +
    labs(x = "CpGs kept", y = "CV error") + th
}
svm_top_panel <- function(d) {
  s <- copy(d$svm)[order(rank)]; k <- which.min(s$cv_error_at_k)
  top_bars(s[, .(cpg, val = cv_error_at_k, col = sel_col["SVMRFE"])], "CV error, top-k CpGs", 0.5, sprintf("top %d of %d kept", TOPN, k))
}

count_panel <- function(d) {
  s <- d$sums; n_in <- s$n_input[1]; meth <- s$method
  lab <- ifelse(meth == "RandomForest", "Forest", ifelse(grepl("^Majority", meth), "At least 2 of 3", ifelse(grepl("^Consensus", meth), "All 3", meth)))
  col <- ifelse(meth == "LASSO", sel_col["LASSO"], ifelse(meth == "RandomForest", sel_col["RF"], ifelse(meth == "SVM-RFE", sel_col["SVMRFE"], ifelse(grepl("^Majority", meth), sel_col["majority"], sel_col["consensus"]))))
  dt <- data.table(what = lab, n = s$n_selected, col = unname(col), y = rev(seq_len(nrow(s)))); dt[, pct := 100 * n / n_in]; ny <- nrow(dt)
  ggplot(dt) +
    geom_rect(aes(xmin = 0, xmax = pct, ymin = y - 0.38, ymax = y - 0.02, fill = col), colour = "grey30", linewidth = 0.25) +
    geom_text(aes(x = 2, y = y + 0.22, label = what), hjust = 0, size = TXT - 0.4, colour = INK) +
    geom_text(aes(x = 100, y = y + 0.22, label = fmt(n)), hjust = 1, size = TXT - 0.4, colour = INK) +
    scale_fill_identity() + scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.04))) + scale_y_continuous(limits = c(0.5, ny + 0.6), expand = c(0, 0)) +
    labs(x = sprintf("%% of %s CpGs", fmt(n_in)), y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
}
VENN_AR <- 1.01
venn_panel <- function(d) {
  v <- d$votes; L <- v$in_LASSO; R <- v$in_RF; S <- v$in_SVMRFE
  circ <- function(cx, cy, nm, r = 0.9) { t <- seq(0, 2 * pi, length.out = 200); data.table(x = cx + r * cos(t), y = cy + r * sin(t), set = nm) }
  cs <- rbind(circ(-0.5, 0.3, "LASSO"), circ(0.5, 0.3, "RF"), circ(0, -0.55, "SVM")); cs[, set := factor(set, levels = c("LASSO", "RF", "SVM"))]
  reg <- data.table(x = c(-0.95, 0.95, 0, 0, -0.55, 0.55, 0), y = c(0.62, 0.62, -1.08, 0.78, -0.27, -0.27, 0.06),
                    n = c(sum(L & !R & !S), sum(!L & R & !S), sum(!L & !R & S), sum(L & R & !S), sum(L & !R & S), sum(!L & R & S), sum(L & R & S)))
  nm <- data.table(x = c(-1.05, 1.05, 0), y = c(1.72, 1.72, -1.95),
                   txt = sprintf(c("LASSO\n%d CpGs\n%d genes", "Random forest\n%d CpGs\n%d genes", "SVM-RFE\n%d CpGs\n%d genes"),
                                 c(sum(L), sum(R), sum(S)), c(n_genes(v[L, cpg]), n_genes(v[R, cpg]), n_genes(v[S, cpg]))))
  ggplot() + geom_polygon(data = cs, aes(x, y, fill = set), alpha = 0.4, colour = "grey30", linewidth = 0.35) +
    geom_text(data = reg, aes(x, y, label = n), size = TXT + 0.2, fontface = "bold", colour = INK) +
    geom_text(data = nm, aes(x, y, label = txt), size = TXT - 0.75, colour = INK, lineheight = 0.95, fontface = "bold") +
    scale_fill_manual(values = c(LASSO = unname(sel_col["LASSO"]), RF = unname(sel_col["RF"]), SVM = unname(sel_col["SVMRFE"])), guide = "none") +
    scale_x_continuous(limits = c(-2.25, 2.25) * VENN_AR, expand = c(0, 0)) + scale_y_continuous(limits = c(-2.4, 2.1), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + th + no_axes
}
table_panel <- function(d) {
  v <- d$votes; L <- v$in_LASSO; R <- v$in_RF; S <- v$in_SVMRFE; P <- v$n_votes >= 2; pool <- d$pool
  pool_cpgs <- d$rf$cpg                                     # every candidate CpG has a forest importance
  rows <- data.table(what = c("Candidate pool (module x DMR)", "LASSO", "Random forest", "SVM-RFE", "Union of the three", "At least 2 of 3 (diagnostic panel)", "All three"),
                     col = c("grey85", sel_col[["LASSO"]], sel_col[["RF"]], sel_col[["SVMRFE"]], "grey70", sel_col[["majority"]], sel_col[["consensus"]]),
                     cpgs = list(pool_cpgs, v[L, cpg], v[R, cpg], v[S, cpg], v$cpg, v[P, cpg], v[n_votes == 3, cpg]))
  rows[, `:=`(n = lengths(cpgs), genes = vapply(cpgs, n_genes, 1L), in_panel = vapply(cpgs, function(x) sum(x %in% v[P, cpg]), 1L), genes_panel = vapply(cpgs, function(x) n_genes(intersect(x, v[P, cpg])), 1L))]
  rows[, `:=`(pct = 100 * n / pool, y = rev(seq_len(.N)))]
  cols <- c("CpGs selected", "% of pool", "Genes", "CpGs in\ndiagnostic panel", "Genes in\ndiagnostic panel"); xc <- c(4.5, 6.6, 8.7, 10.8, 12.9)
  cell <- rbindlist(lapply(seq_along(cols), function(j) data.table(y = rows$y, x = xc[j], col = rows$col,
    lab = switch(j, fmt(rows$n), sprintf("%.1f", rows$pct), fmt(rows$genes), fmt(rows$in_panel), fmt(rows$genes_panel)), face = ifelse(grepl("panel\\)", rows$what), "bold", "plain"))))
  ggplot() +
    geom_rect(data = cell, aes(xmin = x - 0.98, xmax = x + 0.98, ymin = y - 0.44, ymax = y + 0.44, fill = col), colour = "white", linewidth = 0.6, alpha = 0.4) +
    geom_text(data = cell, aes(x = x, y = y, label = lab, fontface = face), size = TXT, colour = INK) +
    geom_rect(data = rows, aes(xmin = 0.12, xmax = 0.42, ymin = y - 0.22, ymax = y + 0.22, fill = col), colour = "grey30", linewidth = 0.25) +
    geom_text(data = rows, aes(x = 0.6, y = y, label = what, fontface = ifelse(grepl("panel\\)", what), "bold", "plain")), hjust = 0, size = TXT, colour = INK) +
    geom_text(data = data.table(x = xc, y = 7.55, lab = cols), aes(x, y, label = lab), size = TXT, fontface = "bold", colour = INK, vjust = 0, lineheight = 0.95) +
    scale_fill_identity() + scale_x_continuous(limits = c(0, 14), expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, 8.85), expand = c(0, 0)) +
    theme_void(base_size = BASE, base_family = FONT) + theme(plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
}

build_figure <- function(sx) {
  d <- load_sex(sx)
  pn <- list(
    lasso_cv_panel(d) |> boxed("LASSO: CV deviance"), lasso_path_panel(d) |> boxed("LASSO: coefficient path"), lasso_top_panel(d) |> boxed("LASSO: top CpGs"),
    rf_gini_panel(d) |> boxed("forest: Gini by rank"), rf_top_panel(d) |> boxed("forest: top CpGs"),
    svm_curve_panel(d) |> boxed("SVM-RFE: CV error"), svm_top_panel(d) |> boxed("SVM-RFE: top-ranked CpGs"), count_panel(d) |> boxed("CpGs kept per selector"))
  pn <- Map(tag, pn, letters[seq_along(pn)]); names(pn) <- LETTERS[seq_along(pn)]
  ttl <- if (sx == "pooled") sprintf("Pipeline 1 feature selection, combined: %s unique module x DMR candidate CpGs, training fold n = %d", fmt(d$pool), d$ntrain)
         else sprintf("Pipeline 1 feature selection, %s: %s module x DMR candidate CpGs, training fold n = %d", sx, fmt(d$pool), d$ntrain)
  ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
  list(fig = wrap_plots(pn, design = "ABC\nDE#\nFGH", widths = rep(1, 3), heights = rep(1, 3)) + plot_annotation(title = ttl, theme = ttl_theme), d = d)
}
panel_table <- function(d) {                                # the CpGs taken into the diagnostic model, with the selectors that chose them
  v <- copy(d$votes)[n_votes >= 2]; v[, gene := gene_lab(cpg)]
  r <- copy(d$rf)[, gini_rank := rank(-MeanDecreaseGini, ties.method = "first")][, .(cpg, gini_rank)]
  fr <- copy(d$lasso)[, .(cpg, lasso_frequency = freq)]; sv <- copy(d$svm)[, .(cpg, svmrfe_rank = rank)]
  x <- Reduce(function(a, b) merge(a, b, by = "cpg", all.x = TRUE), list(v, r, fr, sv))
  setorder(x, -n_votes, gini_rank); x[, .(cpg, gene, in_LASSO, in_RF, in_SVMRFE, n_votes, lasso_frequency, gini_rank, svmrfe_rank)]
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
JOBS <- list(list(sx = "female", file = "Figure1_FEMALE_selection.png", tag = "FEMALE"), list(sx = "male", file = "Figure1_MALE_selection.png", tag = "MALE"),
             list(sx = "pooled", file = "Figure1_COMBINED_selection.png", tag = "COMBINED"))   # pooled: 09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/SCRIPT/12
args <- commandArgs(trailingOnly = TRUE); if (length(args)) JOBS <- Filter(function(j) j$sx %in% args, JOBS)
for (job in JOBS) {
  b <- build_figure(job$sx); fig <- b$fig
  fwrite(panel_table(b$d), file.path(DIR$tab, sprintf("Figure1_%s_panel_cpgs.csv", job$tag)))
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
  outdir <- file.path(DIR$fig, "1_LASSO_SVM_RF_selection"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(outdir, job$file)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
}
