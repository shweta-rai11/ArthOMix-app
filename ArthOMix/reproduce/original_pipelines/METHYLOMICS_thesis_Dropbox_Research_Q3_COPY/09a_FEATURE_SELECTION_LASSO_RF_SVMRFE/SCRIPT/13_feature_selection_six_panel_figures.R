#!/usr/bin/env Rscript
# 13_feature_selection_six_panel_figures.R -- six-panel feature-selection figures, module x DMR pool
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): log() is shadowed elsewhere in this repo

OUT <- c(`1` = file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE", "FIGURE"), `2` = file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE", "FIGURE"))   # by design
for (o in OUT) dir.create(o, showWarnings = FALSE, recursive = TRUE)
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"
update_geom_defaults("text", list(family = FONT))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
sel_col <- c(LASSO = "#E69F00", RF = "#009E73", SVMRFE = "#0072B2", Boruta = "#CC79A7", RFE = "#0072B2")

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) { force(lab); p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE) }
tag <- function(p, l) p + labs(tag = l)
vseg <- function(x, y1) annotate("segment", x = x, xend = x, y = -Inf, yend = y1, linetype = "dashed", linewidth = 0.4, colour = "grey40")   # dashed marker that stops below the in-panel annotation
rank_x <- function(n) {
  if (n > 60) scale_x_log10(limits = c(1, n), breaks = c(1, 10, 100, 1000)[c(1, 10, 100, 1000) <= n], expand = expansion(mult = c(0.02, 0.05)))
  else scale_x_continuous(limits = c(0.5, n + 0.5), breaks = unique(round(seq(1, n, length.out = 3))), expand = c(0, 0))
}

load_sex <- function(sx, design) {
  sfx <- if (design == 1) "_moduledmr" else "_lbr_moduledmr"
  f <- function(stem, s = sfx) fread(fs_tab(sprintf("%s_%s%s.csv", stem, sx, s)))
  d <- list(sx = sx, votes = f("ensemble_votes"), sums = f("feature_selection_summary"), cv = f("lasso_cv_curve", "_moduledmr"))   # LASSO is identical in both designs (checked in 09b scripts 13 and 14)
  if (design == 1) { d$rf <- f("rf_importance"); d$svm <- f("svmrfe_rank") } else { d$bimp <- f("boruta_importance"); d$bshadow <- f("boruta_shadow"); d$rfep <- f("rfe_profile") }
  d$pool <- d$sums$n_input[1]; d$ntrain <- d$sums$n_train[1]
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
svm_curve_panel <- function(d) {
  s <- copy(d$svm)[order(rank)]; k <- which.min(s$cv_error_at_k); n <- nrow(s); ymax <- max(0.55, max(s$cv_error_at_k) * 1.05)
  ggplot(s, aes(rank, cv_error_at_k)) +
    geom_line(linewidth = 0.55, colour = sel_col["SVMRFE"]) +
    vseg(k, ymax * 0.62) +
    geom_point(data = s[k], size = 1.8, colour = "firebrick") +
    annotate("text", x = 1, y = ymax * 0.98, label = sprintf("min at %d\nerror %.2f", k, s$cv_error_at_k[k]), hjust = 0, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    rank_x(n) + scale_y_continuous(limits = c(0, ymax), breaks = c(0, 0.2, 0.4), labels = c("0", "0.2", "0.4")) +
    labs(x = "CpGs kept", y = "CV error") + th
}

FIGS <- list(
  list(file = "Feature_selection_LASSO_Boruta_RFE.png", design = 2,
       cols = list(list("LASSO", lasso_cv_panel, "CV deviance"), list("Boruta", boruta_rank_panel, "importance by rank"), list("RFE", rfe_curve_panel, "CV accuracy"))),
  list(file = "Feature_selection_LASSO_forest_SVMRFE.png", design = 1,
       cols = list(list("LASSO", lasso_cv_panel, "CV deviance"), list("Random forest", rf_gini_panel, "Gini by rank"), list("SVM-RFE", svm_curve_panel, "CV error"))))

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
for (F_ in FIGS) {
  ds <- lapply(c(female = "female", male = "male"), load_sex, design = F_$design)
  pn <- list(); k <- 0
  for (sx in c("female", "male")) for (col in F_$cols) { k <- k + 1
    lab <- sprintf("%s: %s, %s", if (sx == "female") "Female" else "Male", col[[1]], col[[3]])
    pn[[k]] <- tag(boxed(col[[2]](ds[[sx]]), lab), letters[k]) }
  names(pn) <- LETTERS[seq_along(pn)]
  fig <- wrap_plots(pn, design = "ABC\nDEF", widths = rep(1, 3), heights = rep(1, 2)) + plot_annotation(theme = theme(plot.margin = margin(2, 2, 2, 2)))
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
  path <- file.path(OUT[[as.character(F_$design)]], F_$file)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  logmsg(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; pools female %s / male %s CpGs, training n %d / %d", basename(path), pass, FIG$w, FIG$h,
                 off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), fmt(ds$female$pool), fmt(ds$male$pool), ds$female$ntrain, ds$male$ntrain))
}
cat("DONE\n")
