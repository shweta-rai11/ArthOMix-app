#!/usr/bin/env Rscript
# 53_diagnostic_composites.R  [1..9]  -- one summary figure per single-stratum diagnostic
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick); library(pROC) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FS <- file.path(FS_DIR, "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"; MUTED <- "grey45"
update_geom_defaults("text", list(family = FONT))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)

alg_order <- c("rf", "svm", "xgboost", "ann", "knn", "logreg")
alg_lab   <- c(rf = "Random forest", svm = "SVM", xgboost = "XGBoost", ann = "ANN", knn = "k-NN", logreg = "Logistic regression")
alg_short <- c(rf = "RF", svm = "SVM", xgboost = "XGB", ann = "ANN", knn = "kNN", logreg = "LR")
alg_col   <- c(rf = "#1f77b4", logreg = "#ff7f0e", svm = "#2ca02c", knn = "#d62728", ann = "#e6ab02", xgboost = "#17becf")
sel_col   <- c(LASSO = "#E69F00", RF = "#009E73", SVMRFE = "#0072B2", Boruta = "#CC79A7", RFE = "#0072B2", majority = "#4d4d4d", consensus = "#a6a6a6")
sex_col   <- c(F = "#D55E00", M = "#0072B2")
EVALS  <- c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988")
EV_LAB <- c("Train", "Nested\nCV", "Internal\ntest", "GSE111942", "E-MTAB-6988")

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        legend.text = element_text(size = BASE - 1), legend.title = element_text(size = BASE - 1),
        legend.key.size = unit(3.5, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) { force(lab); p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE)   }
tag <- function(p, l) p + labs(tag = l)
invisible_axes <- theme(axis.text = element_text(colour = NA), axis.ticks = element_line(colour = NA), axis.title = element_text(colour = NA), panel.grid = element_blank())
SX <- c(female = "Female", male = "Male", pooled = "Pooled")

## ---- pipeline metadata -------------------------------------------------------------------
META <- list(
  p1 = list(strata = c("female", "male"), sel = "_moduledmr", k = 3, title = "Pipeline 1: module x DMR pool (864 female, 733 male CpGs), majority-vote panel"),
  p2 = list(strata = c("female", "male"), sel = "",           k = 3, title = "Pipeline 2: Mendelian-randomisation-prioritised CpGs, majority-vote panel"),
  p3 = list(strata = c("female", "male"), sel = NA,           title = "Pipeline 3: 16 sex x RA interaction CpGs (no surrogate variables), one model per sex"),
  p4 = list(strata = c("female", "male"), sel = NA,           title = "Pipeline 4: CpGs of the 7 combined-model DMRs, one model per sex"),
  p5 = list(strata = c("female", "male"), sel = NA,           title = "Pipeline 5: 16 sex x RA interaction CpGs (9 female-dominant, 7 male-dominant), one model per sex"),
  p6 = list(strata = "female",            sel = NA,           title = "Pipeline 6: 7 female surrogate-variable-adjusted DMP CpGs"),
  p7 = list(strata = "pooled",            sel = NA,           title = "Pipeline 7: 17 combined-model surrogate-variable-adjusted DMP CpGs, both sexes"),
  p8 = list(strata = c("female", "male"), sel = "_celldmc",   k = 4, title = "Pipeline 8: CellDMC cell-type-specific panel (11 female, 5 male CpGs)"),
  p9 = list(strata = c("female", "male", "pooled"), sel = NA,   title = "Mendelian-randomisation-prioritised CpGs, all used (no feature selection)"),
  p10 = list(strata = c("female", "male", "pooled"), sel = NA,  title = "Pipeline 1: CpGs selected by all three selectors (male: majority-vote panel, no CpG is selected by all three)"),
  p11 = list(strata = c("female", "male", "pooled"), sel = NA,  title = "LASSO / Boruta / RFE, module x DMR pool: majority-vote panel"),
  p12 = list(strata = c("female", "male", "pooled"), sel = NA,  title = "LASSO / Boruta / RFE, module x DMR pool: CpGs selected by all three selectors (male: majority-vote panel)"),
  p13 = list(strata = "female", sel = NA, title = "LASSO only"), p14 = list(strata = "female", sel = NA, title = "Boruta only"), p15 = list(strata = "female", sel = NA, title = "RFE only"))

## ---- data ------------------------------------------------------------------------------------
load_block <- function(pipe, sx) {
  m <- META[[pipe]]
  if (pipe %in% c("p10", "p11", "p12", "p13", "p14", "p15")) {
    lbr <- pipe %in% c("p11", "p12", "p13", "p14", "p15")
    src <- if (sx == "male" && pipe == "p10") "p1" else if (sx == "male" && pipe == "p12" && !FEM) "p11" else pipe   # FEM (single-selector figures): male p12 is not replaced by p11
    pf <- file.path(DIR$proc, sprintf("diag_pred_%s_%s.rds", src, sx))
    d <- list(pipe = pipe, sx = sx, P = if (file.exists(pf) || !FEM) readRDS(pf))
    d$empty <- is.null(d$P)
    d$tab <- d$P$auc_table; d$votes <- fread(fs_tab(sprintf("ensemble_votes_%s%s.csv", sx, if (lbr) "_lbr_moduledmr" else "_moduledmr")))
    d$hl <- c(p13 = "LASSO", p14 = "Boruta", p15 = "RFE", p11 = "2of3", p12 = "all3")[pipe]   # region of the Venn diagram that forms this panel (NA for p10)
    return(d)
  }
  d <- list(pipe = pipe, sx = sx, P = readRDS(file.path(DIR$proc, sprintf("diag_pred_%s_%s.rds", pipe, sx))))
  d$tab <- d$P$auc_table
  if (!is.na(m$sel)) {
    s <- m$sel
    d$votes <- fread(fs_tab(sprintf("ensemble_votes_%s%s.csv", sx, s)))
    d$sums  <- fread(fs_tab(sprintf("feature_selection_summary_%s%s.csv", sx, s)))
    d$lasso <- fread(fs_tab(sprintf("lasso_selection_frequency_%s%s.csv", sx, s)))
    d$rf    <- fread(fs_tab(sprintf("rf_importance_%s%s.csv", sx, s)))
    d$svm   <- fread(fs_tab(sprintf("svmrfe_rank_%s%s.csv", sx, s)))
    if (pipe == "p8") d$boruta <- fread(fs_tab(sprintf("boruta_decision_%s%s.csv", sx, s)))
  }
  d
}
gene_lookup <- function() {
  g <- rbindlist(list(
    fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))[, .(cpg, gene)],
    fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))[, .(cpg, gene)],
    fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "DMP_COMBINED_SVA.csv"))[, .(cpg = probe_id, gene)],
    rbindlist(lapply(list.files(FS, "^ensemble_votes_.*csv$", full.names = TRUE), function(f) fread(f, select = c("cpg", "gene"))))))
  reg <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_combined_significant.csv"))
  g <- rbind(g, reg[, .(cpg = unlist(strsplit(cpgs, ";")), gene = rep(genes, lengths(strsplit(cpgs, ";"))))])
  g <- unique(g[!is.na(gene) & gene != ""], by = "cpg"); setNames(gsub(";", "/", g$gene), g$cpg)
}
GENE <- gene_lookup()
lab_cpg <- function(cg) ifelse(cg %in% names(GENE), sprintf("%s", GENE[cg]), cg)

overlap_panel <- function(d) {
  v <- d$votes; L <- v$in_LASSO; R <- v$in_RF; S <- v$in_SVMRFE
  dt <- data.table(what = c("L only", "R only", "S only", "L + R", "L + S", "R + S", "All 3"),
                   n = c(sum(L & !R & !S), sum(!L & R & !S), sum(!L & !R & S), sum(L & R & !S), sum(L & !R & S), sum(!L & R & S), sum(L & R & S)),
                   k = c(1, 1, 1, 2, 2, 2, 3))
  dt[, y := rev(seq_len(.N))]; mx <- max(dt$n, 1)
  ggplot(dt) +
    geom_rect(aes(xmin = 0, xmax = 100 * n / mx, ymin = y - 0.38, ymax = y - 0.02, fill = factor(k)), colour = "grey30", linewidth = 0.25) +
    geom_text(aes(x = 2, y = y + 0.22, label = what), hjust = 0, size = TXT - 0.4, colour = INK) +
    geom_text(aes(x = 100, y = y + 0.22, label = n), hjust = 1, size = TXT - 0.4, colour = INK) +
    scale_fill_manual(values = c(`1` = "grey85", `2` = "grey60", `3` = "grey30"), guide = "none") +
    scale_x_continuous(limits = c(0, 100), breaks = c(0, 100), labels = c("0", mx), expand = expansion(mult = c(0, 0.04))) + scale_y_continuous(limits = c(0.5, 7.6), expand = c(0, 0)) +
    labs(x = "CpGs", y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
}
no_axes <- theme(axis.text = element_text(colour = NA), axis.ticks = element_line(colour = NA), axis.title = element_text(colour = NA), panel.grid.major = element_blank(), panel.grid.minor = element_blank())
n_genes <- function(cpg) { g <- unique(unlist(strsplit(GENE[cpg[cpg %in% names(GENE)]], "/"))); length(g[!is.na(g) & g != ""]) }
VENN_ASP <- 0.65
venn_panel <- function(d) {
  v <- d$votes; lbr <- "in_Boruta" %in% names(v)           # LASSO / Boruta / RFE design, or LASSO / random forest / SVM-RFE
  L <- v$in_LASSO; R <- if (lbr) v$in_Boruta else v$in_RF; S <- if (lbr) v$in_RFE else v$in_SVMRFE
  circ <- function(cx, cy, nm, r = 0.9) { t <- seq(0, 2 * pi, length.out = 200); data.table(x = cx + r * cos(t), y = cy + r * sin(t), set = nm) }
  cs <- rbind(circ(-0.5, 0.3, "LASSO"), circ(0.5, 0.3, "RF"), circ(0, -0.55, "SVM")); cs[, set := factor(set, levels = c("LASSO", "RF", "SVM"))]
  reg <- data.table(x = c(-0.95, 0.95, 0, 0, -0.55, 0.55, 0), y = c(0.62, 0.62, -1.08, 0.78, -0.27, -0.27, 0.06),
                    n = c(sum(L & !R & !S), sum(!L & R & !S), sum(!L & !R & S), sum(L & R & !S), sum(L & !R & S), sum(!L & R & S), sum(L & R & S)))
  reg[, col := INK]
  hl <- if (is.null(d$hl)) NA_character_ else d$hl
  if (!is.na(hl) && FEM) reg[, col := ifelse(seq_len(.N) %in% switch(hl, LASSO = c(1, 4, 5, 7), Boruta = c(2, 4, 6, 7), RFE = c(3, 5, 6, 7), `2of3` = c(4, 5, 6, 7), all3 = 7), INK, "grey72")]
  nm <- data.table(x = c(-1.0, 1.0, 0), y = c(2.1, 2.1, -2.35),
                   txt = sprintf(c("LASSO\n%d CpGs\n%d genes", if (lbr) "Boruta\n%d CpGs\n%d genes" else "Forest\n%d CpGs\n%d genes", if (lbr) "RFE\n%d CpGs\n%d genes" else "SVM-RFE\n%d CpGs\n%d genes"), c(sum(L), sum(R), sum(S)), c(n_genes(v[L, cpg]), n_genes(v[R, cpg]), n_genes(v[S, cpg]))))
  yl <- c(-3.3, 3.0); xr <- VENN_ASP * diff(yl) / 2
  ggplot() + geom_polygon(data = cs, aes(x, y, fill = set), alpha = 0.4, colour = "grey30", linewidth = 0.35) +
    geom_text(data = reg, aes(x, y, label = n, colour = col), size = TXT + 0.2, fontface = "bold") + scale_colour_identity() +
    geom_text(data = nm, aes(x, y, label = txt), size = TXT - 0.75, colour = INK, lineheight = 0.95, fontface = "bold") +
    scale_fill_manual(values = c(LASSO = unname(sel_col["LASSO"]), RF = unname(sel_col[if (lbr) "Boruta" else "RF"]), SVM = unname(sel_col[if (lbr) "RFE" else "SVMRFE"])), guide = "none") +
    scale_x_continuous(limits = c(-xr, xr), expand = c(0, 0)) + scale_y_continuous(limits = yl, expand = c(0, 0)) + labs(x = NULL, y = NULL) + th + no_axes
}
count_panel <- function(d) {
  s <- d$sums; n_in <- s$n_input[1]; meth <- s$method
  lab <- ifelse(meth == "RandomForest", "Forest", ifelse(grepl("^Majority", meth), sub("Majority \\(>=(\\d) of (\\d)\\)", "At least \\1 of \\2", meth), ifelse(grepl("^Consensus", meth), sub("Consensus \\(all (.*)\\)", "All \\1", meth), meth)))
  lab <- ifelse(lab == "All three", "All 3", ifelse(lab == "All four", "All 4", lab))
  col <- ifelse(meth == "LASSO", sel_col["LASSO"], ifelse(meth == "RandomForest", sel_col["RF"], ifelse(meth == "SVM-RFE", sel_col["SVMRFE"], ifelse(meth == "Boruta", sel_col["Boruta"], ifelse(grepl("^Majority", meth), sel_col["majority"], sel_col["consensus"])))))
  dt <- data.table(what = lab, n = s$n_selected, col = unname(col), y = rev(seq_len(nrow(s)))); dt[, pct := 100 * n / n_in]; ny <- nrow(dt)
  ggplot(dt) +
    geom_rect(aes(xmin = 0, xmax = pct, ymin = y - 0.38, ymax = y - 0.02, fill = col), colour = "grey30", linewidth = 0.25) +
    geom_text(aes(x = 2, y = y + 0.22, label = what), hjust = 0, size = TXT - 0.4, colour = INK) +
    geom_text(aes(x = 100, y = y + 0.22, label = fmt(n)), hjust = 1, size = TXT - 0.4, colour = INK) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.04))) + scale_y_continuous(limits = c(0.5, ny + 0.6), expand = c(0, 0)) +
    labs(x = sprintf("%% of %s CpGs", fmt(n_in)), y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
}
rank_x <- function(n) {
  if (n > 60) scale_x_log10(limits = c(1, n), breaks = c(1, 10, 100, 1000)[c(1, 10, 100, 1000) <= n], expand = expansion(mult = c(0.02, 0.05)))
  else scale_x_continuous(limits = c(0.5, n + 0.5), breaks = unique(round(seq(1, n, length.out = 3))), expand = c(0, 0))
}
lasso_panel <- function(d) {
  f <- copy(d$lasso)[order(-freq)][, rank := .I]; n <- nrow(f)
  ggplot(f, aes(rank, freq)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_point(size = 0.9, colour = sel_col["LASSO"]) +
    annotate("text", x = n, y = 0.93, label = sprintf("%d kept\nmax %.2f", sum(f$freq >= 0.5), max(f$freq)), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    rank_x(n) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "CpG rank", y = "Frequency") + th
}
rf_panel <- function(d) {
  r <- copy(d$rf)[order(-MeanDecreaseGini)][, rank := .I]; r[, rel := MeanDecreaseGini / max(MeanDecreaseGini)]; n <- nrow(r)
  cut <- mean(r$MeanDecreaseGini) / max(r$MeanDecreaseGini); r[, kept := MeanDecreaseGini > mean(MeanDecreaseGini)]
  ggplot(r, aes(rank, rel)) +
    geom_hline(yintercept = cut, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_point(aes(colour = kept), size = 0.9) + scale_colour_manual(values = c(`TRUE` = unname(sel_col["RF"]), `FALSE` = "grey70"), guide = "none") +
    annotate("text", x = n, y = if (n > 60) 0.93 else 0.6, label = sprintf("%s kept", fmt(sum(r$kept))), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK) +
    rank_x(n) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "CpG rank", y = "Relative Gini") + th
}
svm_panel <- function(d) {
  s <- copy(d$svm)[order(rank)]; k <- which.min(s$cv_error_at_k); n <- nrow(s); ymax <- max(0.55, max(s$cv_error_at_k) * 1.05)
  ggplot(s, aes(rank, cv_error_at_k)) +
    geom_line(linewidth = 0.55, colour = sel_col["SVMRFE"]) +
    geom_vline(xintercept = k, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_point(data = s[k], size = 1.8, colour = "firebrick") +
    annotate("text", x = n, y = ymax * 0.98, label = sprintf("min at %d\nerror %.2f", k, s$cv_error_at_k[k]), hjust = 1, vjust = 1, size = TXT - 0.4, colour = INK, lineheight = 0.95) +
    rank_x(n) + scale_y_continuous(limits = c(0, ymax), breaks = c(0, 0.2, 0.4), labels = c("0", "0.2", "0.4")) +
    labs(x = "CpGs kept", y = "CV error") + th
}
boruta_panel <- function(d) {
  b <- d$boruta[decision != "decision"]; tb <- b[, .N, by = decision]
  tb[, decision := factor(decision, levels = c("Confirmed", "Tentative", "Rejected"))]
  ggplot(tb, aes(decision, N, fill = decision)) +
    geom_col(colour = "grey30", linewidth = 0.25, width = 0.65) + geom_text(aes(label = fmt(N)), vjust = -0.4, size = TXT - 0.2, colour = INK) +
    scale_fill_manual(values = c(Confirmed = unname(sel_col["Boruta"]), Tentative = "grey75", Rejected = "grey92"), guide = "none") +
    scale_x_discrete(labels = c("Conf.", "Tent.", "Rej.")) + scale_y_log10(expand = expansion(mult = c(0, 0.3))) + labs(x = "Boruta", y = "CpGs (log)") + th
}

## ---- construction panels: discovery-model effect sizes (p3-p7) ---------------------------------------------------
MANY_SP <- 9
effect_bars <- function(dt, xlab, fill_var, fill_vals, fill_lab, n_show = 12) {
  dt <- copy(dt)[order(-abs(x))][seq_len(min(.N, n_show))]; lv <- c(rev(dt$lab), " ")   # top n_show by effect size
  dt[, lab := factor(lab, levels = lv)]; many <- nrow(dt) > 16   # more than 16 rows: smaller row text so the labels do not touch
  ky <- data.table(x = c(0.02, 0.52), grp = names(fill_vals), lab = factor(" ", levels = lv)); rx <- range(c(0, dt$x)); wx <- diff(rx)
  ky[, `:=`(px = rx[1] + wx * x, tx = rx[1] + wx * (x + 0.05))]
  ggplot(dt, aes(x, lab, fill = grp)) + geom_col(colour = "grey30", linewidth = 0.2, width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey35") +
    geom_point(data = ky, aes(px, lab, fill = grp), shape = 22, size = 2.2, colour = "grey30", inherit.aes = FALSE) +
    geom_text(data = ky, aes(tx, lab, label = grp), hjust = 0, size = if (many) 4.6 / .pt else TXT - 0.8, colour = INK, inherit.aes = FALSE) +
    scale_fill_manual(values = fill_vals, guide = "none") + scale_y_discrete(drop = FALSE, labels = function(x) paste0(strrep(" ", if (many) MANY_SP else 0), x)) + scale_x_continuous(n.breaks = 3) +
    labs(x = xlab, y = NULL) + th + theme(axis.text.y = element_text(size = if (many) 5 else BASE - 2.2))
}
effect_by_sex <- function(sx) {
  me <- c(female = "F", male = "M")[[sx]]
  g <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))[dominant_sex == me]
  g[, `:=`(this = if (sx == "female") dbeta_female else dbeta_male, other = if (sx == "female") dbeta_male else dbeta_female)]
  g <- g[order(-this)]; lv <- c(rev(g$cpg), " ")                      # key row on top, largest effect in this sex first
  long <- rbind(g[, .(cpg, x = this, which = "this")], g[, .(cpg, x = other, which = "other")])
  long[, `:=`(cpg = factor(cpg, levels = lv), which = factor(which, levels = c("other", "this")))]
  fills <- c(this = unname(sex_col[me]), other = "grey70")
  rx <- range(c(0, long$x)); wx <- diff(rx)
  ky <- data.table(which = factor(c("this", "other"), levels = c("other", "this")), cpg = factor(" ", levels = lv), px = rx[1] + wx * c(0.02, 0.40), tx = rx[1] + wx * c(0.07, 0.45),
                   lab = c(SX[[sx]], "Other sex"))
  ggplot(long, aes(x, cpg, fill = which)) +
    geom_col(position = position_dodge2(width = 0.8, reverse = TRUE), colour = "grey30", linewidth = 0.2, width = 0.75) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey35") +
    geom_point(data = ky, aes(px, cpg, fill = which), shape = 22, size = 2.2, colour = "grey30", inherit.aes = FALSE) +
    geom_text(data = ky, aes(tx, cpg, label = lab), hjust = 0, size = TXT - 0.8, colour = INK, inherit.aes = FALSE) +
    scale_fill_manual(values = fills, guide = "none") + scale_y_discrete(drop = FALSE) +
    scale_x_continuous(n.breaks = 4, expand = expansion(mult = c(0.03, 0.06))) +
    labs(x = "Delta beta, RA vs control", y = NULL) + th + theme(axis.text.y = element_text(size = BASE - 2.2), panel.grid.major.y = element_blank())
}
mr_effect <- function(sx) {
  g <- rbindlist(lapply(c("female", "male"), function(s) fread(file.path(ROOT, "08_MENDELIAN_RANDOMISATION", "TABLE", sprintf("MR_causal_FDR_%s.csv", s)))[FDR_stratum < 0.05, .(cpg, b, FDR_stratum, stratum = s)]))
  if (sx != "pooled") g <- g[stratum == sx] else g <- g[order(FDR_stratum)][!duplicated(cpg)]
  dt <- g[, .(lab = cpg, x = b, grp = ifelse(b > 0, "Risk", "Protective"))]
  effect_bars(dt, "MR log odds ratio", "grp", c(Risk = "#B2182B", Protective = "#2166AC"), "MR", n_show = Inf)
}
SCATTER_SP <- 9
interaction_scatter <- function() {
  g <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))
  g[, grp := ifelse(dominant_sex == "F", "Female-dominant", "Male-dominant")]
  lim <- max(abs(c(g$dbeta_female, g$dbeta_male))) * 1.12
  ggplot(g, aes(dbeta_female, dbeta_male, colour = grp)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey55") +
    geom_point(size = 1.8) + ggrepel::geom_text_repel(aes(label = cpg), size = TXT - 1.3, max.overlaps = Inf, segment.size = 0.2, box.padding = 0.3, point.padding = 0.2, force = 4, force_pull = 0.6, min.segment.length = 0, seed = 42, show.legend = FALSE, family = FONT) +
    scale_colour_manual(values = c(`Female-dominant` = unname(sex_col["F"]), `Male-dominant` = unname(sex_col["M"])), name = NULL) + coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    scale_y_continuous(labels = function(x) paste0(strrep(" ", SCATTER_SP), format(x))) +
    labs(x = "Delta beta, females", y = "Delta beta, males") + th +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1), legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
          legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = BASE - 2.4))
}
construction_effect <- function(pipe, sx) {
  if (pipe == "p3") {
    g <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))
    dt <- g[, .(lab = ifelse(gene == "" | is.na(gene), cpg, gene), x = if (sx == "female") dbeta_female else dbeta_male, grp = ifelse(dominant_sex == "F", "F-dominant", "M-dominant"))]
    return(effect_bars(dt, sprintf("Delta beta, %s", tolower(SX[[sx]])), "grp", c(`F-dominant` = "#D55E00", `M-dominant` = "#0072B2"), "Interaction"))
  }
  if (pipe == "p4") {
    r <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_combined_significant.csv"))
    dt <- r[, .(lab = genes, x = if (sx == "female") dbeta_female else dbeta_male, grp = ifelse(estimate_M > 0, "Hyper", "Hypo"))]
    return(effect_bars(dt, sprintf("Delta beta, %s", tolower(SX[[sx]])), "grp", c(Hyper = "#B2182B", Hypo = "#2166AC"), "Combined model"))
  }
  if (pipe == "p6") {
    g <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))
    dt <- g[, .(lab = ifelse(gene == "" | is.na(gene), cpg, gene), x = dbeta, grp = ifelse(dbeta > 0, "Hyper", "Hypo"))]
    return(effect_bars(dt, "Delta beta, female", "grp", c(Hyper = "#B2182B", Hypo = "#2166AC"), "Female DMP"))
  }
  if (pipe == "p9") return(mr_effect(sx))
  if (pipe == "p5" && sx == "pooled") return(interaction_scatter())
  if (pipe == "p5") return(effect_by_sex(sx))
  ## p7: female against male effect size of each CpG
  g <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "DMP_COMBINED_SVA.csv"))
  dt <- g[, .(lab = ifelse(gene == "" | is.na(gene), probe_id, gene), xf = delta_beta_females, xm = delta_beta_males, grp = ifelse(delta_beta > 0, "Hyper in RA", "Hypo in RA"))]
  cols <- c(`Hyper in RA` = "#B2182B", `Hypo in RA` = "#2166AC")
  lim <- max(abs(c(dt$xf, dt$xm))) * 1.08
  ggplot(dt, aes(xf, xm, colour = grp)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey55") +
    geom_point(size = 1.8) + ggrepel::geom_text_repel(aes(label = lab), size = TXT - 0.7, max.overlaps = 30, segment.size = 0.2, box.padding = 0.15, show.legend = FALSE, family = FONT) +
    scale_colour_manual(values = cols, name = NULL) + coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(x = "Delta beta, females", y = "Delta beta, males") + th +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1), legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
          legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = BASE - 2.4))
}

## ---- per-CpG AUC tile map --------------------------------------------------------------------------------------
cpg_panel <- function(d, n_show = if (!is.na(META[[d$pipe]]$sel)) 8 else if (d$pipe %in% c("p10", "p12") && d$sx == "male") 12 else if (d$pipe %in% c("p11", "p13", "p14", "p15")) 20 else if (d$pipe %in% c("p5", "p7", "p9", "p10", "p12")) Inf else 12) {
  ca <- copy(d$P$cpg_auc); ca[, rk := abs(Training - 0.5)]; setorder(ca, -rk); ca <- ca[seq_len(min(n_show, .N))]
  cols <- c("Training", "Internal test", "GSE111942", "E-MTAB-6988")
  for (cl in cols) if (!cl %in% names(ca)) ca[, (cl) := NA_real_]
  long <- melt(ca[, c("cpg", cols), with = FALSE], id.vars = "cpg", variable.name = "set", value.name = "auc")
  ylab <- setNames(ifelse(ca$cpg %in% names(GENE), GENE[ca$cpg], ca$cpg), ca$cpg)
  if (ID_LABELS) ylab <- setNames(ca$cpg, ca$cpg)
  if (NARROW) ylab <- setNames(ifelse(nchar(ylab) > 10, paste0(substr(ylab, 1, 9), "."), ylab), ca$cpg)
  dup <- ylab %in% ylab[duplicated(ylab)]; ylab[dup] <- names(ylab)[dup]
  lv <- c(ca$cpg, " ")
  long[, `:=`(set = factor(set, levels = cols), y = factor(cpg, levels = rev(lv)))]
  long[, lab := ifelse(is.na(auc), "-", sprintf("%.2f", auc))]; many <- nrow(ca) > 16   # more than 16 rows: smaller text
  hdr <- data.table(set = factor(cols, levels = cols), y = factor(" ", levels = rev(lv)), lab = if (NARROW) c("Tr", "Int", "GSE", "EM") else c("Train", "Internal", "GSE", "E-MTAB"))
  ggplot(long, aes(set, y, fill = auc)) + geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = lab), size = if (many) 4.8 / .pt else TXT - 0.7, colour = INK) +
    geom_text(data = hdr, aes(set, y, label = lab), size = if (many) 5.2 / .pt else TXT - 0.5, fontface = "bold", colour = INK, inherit.aes = FALSE) +
    scale_fill_gradient2(low = "#f4b183", mid = "white", high = "#7fb2dd", midpoint = 0.5, limits = c(0.3, 0.7), oob = scales::squish, na.value = "grey93", guide = "none") +
    scale_x_discrete(labels = NULL, expand = expansion(add = 0.5)) + scale_y_discrete(labels = function(x) paste0(strrep(" ", if (many) MANY_SP else 0), ifelse(x == " ", "", ylab[x])), expand = expansion(add = 0.5)) +
    labs(x = NULL, y = NULL) + th +
    theme(axis.text.y = element_text(size = if (many) 5 else BASE - 2.4), panel.grid = element_blank(), axis.ticks = element_blank())
}

## ---- AUC ladder and external CI ---------------------------------------------------------------------------------
ladder_panel <- function(d) {
  t <- d$tab[evaluation %in% EVALS, .(algorithm, evaluation = factor(evaluation, levels = EVALS), auc)]
  t[, algorithm := factor(algorithm, levels = alg_order)]
  ggplot(t, aes(evaluation, auc, colour = algorithm, group = algorithm)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, colour = "grey55") +
    geom_line(linewidth = 0.5, alpha = 0.9) + geom_point(size = 1.3) +
    scale_colour_manual(values = alg_col, guide = "none") +
    scale_x_discrete(drop = FALSE, labels = if (NARROW) c("Tr", "CV", "Int", "GSE", "EM") else c("Train", "Nested", "Internal", "GSE", "E-MTAB"), guide = guide_axis(n.dodge = 2)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", "0.25", "0.5", "0.75", "1")) +
    labs(x = NULL, y = "AUC") + th + theme(axis.text.x = element_text(size = BASE - 2.4))
}
ext_panel <- function(d) {
  t <- d$tab[evaluation %in% c("GSE111942", "E-MTAB-6988")]
  t[, `:=`(lo2 = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_lo), boot_lo, lo), hi2 = ifelse(evaluation == "E-MTAB-6988" & !is.na(boot_hi), boot_hi, hi))]
  lv <- c(rev(alg_order), " ")
  t[, `:=`(algorithm = factor(algorithm, levels = lv), evaluation = factor(evaluation, levels = c("GSE111942", "E-MTAB-6988")))]
  ky <- data.table(px = c(0.03, 0.42), tx = c(0.09, 0.48), evaluation = factor(c("GSE111942", "E-MTAB-6988"), levels = levels(t$evaluation)), algorithm = factor(" ", levels = lv), key_lab = c("GSE", "E-MTAB"))[evaluation %in% t$evaluation]
  if (nrow(ky) == 1) ky[, `:=`(px = 0.03, tx = 0.08)]
  ggplot(t, aes(auc, algorithm, colour = evaluation)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.4, colour = "grey55") +
    geom_linerange(aes(xmin = lo2, xmax = hi2), orientation = "y", linewidth = 0.45, position = position_dodge(width = 0.65)) +
    geom_point(size = 1.5, position = position_dodge(width = 0.65)) +
    geom_point(data = ky, aes(px, algorithm, colour = evaluation), size = 1.8, inherit.aes = FALSE) +
    geom_text(data = ky, aes(tx, algorithm, label = key_lab, colour = evaluation), hjust = 0, size = TXT - 0.8, inherit.aes = FALSE) +
    scale_colour_manual(values = c(GSE111942 = "#7B3294", `E-MTAB-6988` = "#008837"), guide = "none", drop = FALSE) +
    scale_y_discrete(labels = function(x) ifelse(x == " ", "", alg_short[x]), drop = FALSE) + scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "AUC (95% CI)", y = NULL) + th
}

roc_dt <- function(prob, obs, alg) {
  r <- roc(factor(obs, levels = c("Control", "RA")), prob, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
  data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, alg = alg)[order(fpr, tpr)]
}
ID_LABELS <- FALSE                                          # label CpGs by probe ID instead of gene symbol (set per figure)
NARROW <- TRUE
SELFIG <- FALSE                                             # six-column selection figures: smaller AUC labels in the ROC boxes
COMPACT <- FALSE                                            # two columns of AUC labels in the short boxes of six-row figures
roc_panel <- function(dt_pred, tab_eval) {
  curves <- rbindlist(lapply(alg_order, function(a) { d <- dt_pred[algorithm == a]; roc_dt(d$prob, d$obs, a) }))
  curves[, alg := factor(alg, levels = alg_order)]
  lab <- data.table(alg = alg_order, y = 0.02 + 0.062 * (rev(seq_along(alg_order)) - 1), xr = 0.985)
  if (COMPACT) lab[, `:=`(y = 0.02 + 0.105 * (2 - (seq_along(alg_order) - 1) %% 3), xr = ifelse(seq_along(alg_order) <= 3, 0.66, 0.985))]
  lab[, txt := sprintf("%s  %.2f", alg_short[alg], tab_eval[match(alg, algorithm), auc])]
  ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey55") +
    geom_step(data = curves, aes(fpr, tpr, colour = alg), linewidth = 0.55) +
    annotate("rect", xmin = if (COMPACT) 0.3 else 0.6, xmax = 1, ymin = 0, ymax = if (COMPACT) 0.36 else 0.42, fill = "white", alpha = 0.85) +
    geom_text(data = lab, aes(x = xr, y = y + 0.02, label = txt, colour = alg), hjust = 1, vjust = 0, size = TXT - if (SELFIG) 1.0 else 0.55, fontface = "bold") +
    scale_colour_manual(values = alg_col, guide = "none") +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0.01, 0.01)) +
    labs(x = "1 - specificity", y = "Sensitivity") + th
}
roc_absent <- function(msg) {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = msg, size = TXT - 0.2, colour = MUTED, lineheight = 1.0) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0.01, 0.01)) +
    labs(x = "1 - specificity", y = "Sensitivity") + th + theme(axis.text = element_text(colour = NA), axis.ticks = element_line(colour = NA), panel.grid = element_blank())
}
roc_row <- function(d, short = FALSE) {
  P <- d$P; tab <- d$tab; sx <- d$sx; ev_n <- function(e) tab[evaluation == e][1, n]; S <- if (short) "" else paste0(SX[[sx]], ": ")
  list(
    roc_panel(P$nested, tab[evaluation == "Nested CV"]) |> boxed(sprintf("%snested (n=%d)", S, ev_n("Nested CV"))),
    roc_panel(P$internal, tab[evaluation == "Internal test"]) |> boxed(sprintf("%sinternal (n=%d)", S, ev_n("Internal test"))),
    if ("GSE111942" %in% tab$evaluation) roc_panel(P$external[cohort == "GSE111942"], tab[evaluation == "GSE111942"]) |> boxed(sprintf("%sGSE (n=%d)", S, ev_n("GSE111942")))
    else roc_absent("no male\nsamples in\nGSE111942") |> boxed(sprintf("%sGSE", S)),
    roc_panel(P$external[cohort == "E-MTAB-6988"], tab[evaluation == "E-MTAB-6988"]) |> boxed(sprintf("%sE-MTAB (n=%d)", S, ev_n("E-MTAB-6988"))))
}

auc_table_panel <- function(d) {
  tab <- d$tab; cols <- intersect(EVALS, tab$evaluation); nc <- length(cols)
  hdr <- rbindlist(lapply(seq_along(cols), function(i) { e <- tab[evaluation == cols[i]]; data.table(col = i, top = cols[i], sub = sprintf("n = %d (%d RA)", e$n[1], e$n_RA[1])) }))
  cell <- rbindlist(lapply(seq_along(cols), function(i) { e <- tab[evaluation == cols[i]]; m <- match(alg_order, e$algorithm)
    data.table(col = i, algorithm = alg_order, auc = e$auc[m], lo = e$lo[m], hi = e$hi[m]) }))
  w <- 9.6 / nc; x0 <- 2.4
  cell[, `:=`(y = 7 - match(algorithm, alg_order), xmin = x0 + w * (col - 1), xmax = x0 + w * col)]
  cell[, lab := ifelse(is.na(auc), "-", sprintf("%.3f (%.3f-%.3f)", auc, lo, hi))]; cell[, face := ifelse(!is.na(lo) & lo > 0.5, "bold", "plain")]
  hdr[, x := x0 + w * (col - 0.5)]; rows <- data.table(algorithm = alg_order, y = 6:1)
  ggplot() +
    geom_rect(data = cell, aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5, fill = auc), colour = "white", linewidth = 0.6) +
    geom_text(data = cell, aes(x = (xmin + xmax) / 2, y = y, label = lab, fontface = face), size = TXT - 0.1, colour = INK) +
    geom_rect(data = rows, aes(xmin = 0.12, xmax = 0.42, ymin = y - 0.22, ymax = y + 0.22), fill = alg_col[rows$algorithm], colour = "grey30", linewidth = 0.25) +
    geom_text(data = rows, aes(x = 0.6, y = y, label = alg_lab[algorithm]), hjust = 0, size = TXT - 0.1, colour = INK) +
    geom_text(data = hdr, aes(x = x, y = 7.25, label = top), size = TXT, fontface = "bold", colour = INK) +
    geom_text(data = hdr, aes(x = x, y = 6.78, label = sub), size = TXT - 0.4, colour = MUTED) +
    scale_fill_gradient2(low = "#f4b183", mid = "white", high = "#7fb2dd", midpoint = 0.5, limits = c(0.3, 0.9), oob = scales::squish, na.value = "grey93", name = "AUC",
                         guide = guide_colourbar(direction = "horizontal", barwidth = unit(35, "mm"), barheight = unit(2.6, "mm"), title.position = "left", title.vjust = 0.8)) +
    scale_x_continuous(limits = c(0, 12), expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, 7.6), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_void(base_size = BASE, base_family = FONT) +
    theme(legend.position = "bottom", legend.text = element_text(size = BASE - 1.5), legend.title = element_text(size = BASE - 1),
          legend.margin = margin(1, 0, 0, 0), plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
}

auc_table_both <- function(dF, dM) {
  tabs <- list(F = dF$tab, M = dM$tab); cols <- intersect(EVALS, unique(unlist(lapply(tabs, function(t) t$evaluation)))); nc <- length(cols)
  cell <- rbindlist(lapply(c("F", "M"), function(sx) rbindlist(lapply(seq_along(cols), function(i) { e <- tabs[[sx]][evaluation == cols[i]]; m <- match(alg_order, e$algorithm)
    data.table(sx = sx, col = i, algorithm = alg_order, auc = e$auc[m], lo = e$lo[m], n = if (nrow(e)) e$n[1] else NA_integer_) }))))
  w <- 9.6 / nc; x0 <- 2.4
  cell[, `:=`(y = 7 - match(algorithm, alg_order), xmin = x0 + w * (col - 1) + ifelse(sx == "M", w / 2, 0))]
  cell[, `:=`(xmax = xmin + w / 2, lab = ifelse(is.na(auc), "-", sprintf("%.3f", auc)), face = ifelse(!is.na(lo) & lo > 0.5, "bold", "plain"))]
  hdr <- data.table(col = seq_along(cols), top = cols, x = x0 + w * (seq_along(cols) - 0.5))
  sub <- unique(cell[, .(sx, col, xmin, xmax, n)])[, `:=`(x = (xmin + xmax) / 2, lab = ifelse(is.na(n), paste(sx, "-"), sprintf("%s n=%d", sx, n)))]
  rows <- data.table(algorithm = alg_order, y = 6:1)
  ggplot() +
    geom_rect(data = cell, aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5, fill = auc), colour = "white", linewidth = 0.6) +
    geom_text(data = cell, aes(x = (xmin + xmax) / 2, y = y, label = lab, fontface = face), size = TXT - 0.1, colour = INK) +
    geom_rect(data = rows, aes(xmin = 0.12, xmax = 0.42, ymin = y - 0.22, ymax = y + 0.22), fill = alg_col[rows$algorithm], colour = "grey30", linewidth = 0.25) +
    geom_text(data = rows, aes(x = 0.6, y = y, label = alg_lab[algorithm]), hjust = 0, size = TXT - 0.1, colour = INK) +
    geom_text(data = hdr, aes(x = x, y = 8.35, label = top), size = TXT, fontface = "bold", colour = INK) +
    geom_text(data = sub, aes(x = x, y = 7.35, label = lab), size = TXT - 0.6, colour = MUTED) +
    scale_fill_gradient2(low = "#f4b183", mid = "white", high = "#7fb2dd", midpoint = 0.5, limits = c(0.3, 0.9), oob = scales::squish, na.value = "grey93", name = "AUC", guide = "none") +
    scale_x_continuous(limits = c(0, 12), expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, 8.8), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_void(base_size = BASE, base_family = FONT) +
    theme(plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
}

block_panels <- function(pipe, sx, d) {
  m <- META[[pipe]]; sel <- !is.na(m$sel); S <- SX[[sx]]
  ttl <- function(x) x
  common <- list(cpg_panel(d) |> boxed(ttl("single-CpG AUC")), ladder_panel(d) |> boxed(ttl("AUC by set")), ext_panel(d) |> boxed(ttl("external AUC")))
  rocs <- roc_row(d, short = TRUE)
  if (FEM) c(list(venn_panel(d) |> boxed("selector overlap")), common[-2], list(roc_panel(d$P$train, d$tab[evaluation == "Training (apparent)"]) |> boxed(sprintf("train (n=%d)", d$tab[evaluation == "Training (apparent)"][1, n]))), rocs)   # female single-selector figures: train ROC added
  else if (pipe %in% c("p10", "p11", "p12", "p13", "p14", "p15")) c(list(venn_panel(d) |> boxed("selector overlap")), common[-2], rocs)   # no "AUC by set" panel in the consensus-panel figures
  else if (pipe %in% c("p1", "p2")) c(list(overlap_panel(d) |> boxed("selector overlap"), count_panel(d) |> boxed("CpGs kept"), lasso_panel(d) |> boxed("LASSO"), rf_panel(d) |> boxed("random forest"), svm_panel(d) |> boxed("SVM-RFE")), common, rocs)
  else if (pipe == "p8") c(list(count_panel(d) |> boxed("CpGs kept"), lasso_panel(d) |> boxed("LASSO"), rf_panel(d) |> boxed("random forest"), svm_panel(d) |> boxed("SVM-RFE"), boruta_panel(d) |> boxed("Boruta")), common, rocs)
  else c(list(construction_effect(pipe, sx) |> boxed(switch(pipe, p3 = "effect size", p4 = "combined DMRs", p5 = if (sx == "pooled") "effect by sex" else "effect size", p6 = "effect size", p7 = "effect by sex", p9 = "MR effect"))), common, rocs)
}
banner_panel <- function(txt) {
  ggplot() + annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "grey94", colour = "grey35", linewidth = 0.45) +
    annotate("text", x = 0.008, y = 0.5, label = txt, hjust = 0, size = TXT + 0.6, fontface = "bold", colour = INK) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + theme_void(base_family = FONT) + theme(plot.margin = margin(1, 5, 1, 5))
}
block_banner <- function(pipe, sx) {
  d <- load_block(pipe, sx); m <- META[[pipe]]; S <- SX[[sx]]; n <- d$tab[evaluation == "Nested CV"][1, n]; nra <- d$tab[evaluation == "Nested CV"][1, n_RA]
  if (pipe == "p5") return(banner_panel(sprintf("%s: panel of %d %s-dominant interaction CpGs; n = %d (%d RA)", S, length(d$P$panel), tolower(S), n, nra)))
  if (is.na(m$sel)) return(banner_panel(sprintf("%s: panel of %d CpGs; n = %d (%d RA)", S, length(d$P$panel), n, nra)))
  sel <- if (m$k == 3) "at least 2 of 3 selectors" else "at least 3 of 4 selectors"
  banner_panel(sprintf("%s: %s candidate CpGs, panel of %d CpGs (%s); n = %d (%d RA)", S, fmt(d$sums$n_input[1]), length(d$P$panel), sel, n, nra))
}

FEM <- FALSE                                                # TRUE while a female single-selector figure is built (train ROC added)
FEM_SETS <- list(list(pipe = "p13", lab = "LASSO", file = "FEMALE_1_LASSO_only.png", nm = "LASSO only"), list(pipe = "p14", lab = "Boruta", file = "FEMALE_2_BORUTA_only.png", nm = "Boruta only"),
                 list(pipe = "p15", lab = "RFE", file = "FEMALE_3_RFE_only.png", nm = "RFE only"), list(pipe = "p11", lab = "2 of 3", file = "FEMALE_4_2of3.png", nm = "at least 2 of 3 selectors"),
                 list(pipe = "p12", lab = "All 3", file = "FEMALE_5_all3.png", nm = "all three selectors"))
## one figure, five panels x (train, test, GSE111942, E-MTAB-6988) ROC boxes, all the same size
build_fem_combined <- function(title, sx = "female") {
  COMPACT <<- TRUE; SELFIG <<- TRUE; ID_LABELS <<- TRUE
  pn <- list(); ref <- load_block("p11", sx)$tab                  # sample sizes are those of the stratum, the same for every panel
  for (st in FEM_SETS) {
    d <- load_block(st$pipe, sx); P <- d$P; tab <- d$tab; k <- if (d$empty) 0L else length(P$panel)
    lab <- function(ev, txt) sprintf("%s (%d CpGs): %s%s", st$lab, k, txt, if (nrow(ref[evaluation == ev])) sprintf(", n=%d", ref[evaluation == ev][1, n]) else "")
    if (d$empty) { pn <- c(pn, list(roc_absent("no CpGs\nselected,\nno model") |> boxed(lab("Training (apparent)", "train")), roc_absent("no CpGs\nselected,\nno model") |> boxed(lab("Internal test", "test")),
                                  roc_absent("no male\nsamples in\nGSE111942") |> boxed(lab("GSE111942", "GSE")), roc_absent("no CpGs\nselected,\nno model") |> boxed(lab("E-MTAB-6988", "E-MTAB")))); next }
    pn <- c(pn, list(
      roc_panel(P$train, tab[evaluation == "Training (apparent)"]) |> boxed(lab("Training (apparent)", "train")),
      roc_panel(P$internal, tab[evaluation == "Internal test"]) |> boxed(lab("Internal test", "test")),
      if ("GSE111942" %in% tab$evaluation) roc_panel(P$external[cohort == "GSE111942"], tab[evaluation == "GSE111942"]) |> boxed(lab("GSE111942", "GSE")) else roc_absent("no male\nsamples in\nGSE111942") |> boxed(lab("GSE111942", "GSE")),
      roc_panel(P$external[cohort == "E-MTAB-6988"], tab[evaluation == "E-MTAB-6988"]) |> boxed(lab("E-MTAB-6988", "E-MTAB"))))
  }
  pn <- Map(tag, pn, letters[seq_along(pn)]); names(pn) <- LETTERS[seq_along(pn)]
  ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
  wrap_plots(pn, design = "ABCD\nEFGH\nIJKL\nMNOP\nQRST", widths = rep(1, 4), heights = rep(1, 5)) + plot_annotation(title = title, theme = ttl_theme)
}
build_empty_figure <- function(d, title) {
  COMPACT <<- FALSE; SELFIG <<- FALSE; ID_LABELS <<- TRUE
  v <- d$votes; lf <- fread(fs_tab(sprintf("lasso_selection_frequency_%s_lbr_moduledmr.csv", d$sx)))
  msg <- if (d$pipe == "p13") sprintf("LASSO kept 0 of %s CpGs: the highest selection frequency was %.2f, below the threshold of 0.5.\nNo panel, so no model, no ROC and no AUC.", fmt(nrow(v)), max(lf$freq))
         else sprintf("No CpG was picked by all three selectors (LASSO kept %d, Boruta %d, RFE %s of %s).\nNo panel, so no model, no ROC and no AUC.", sum(v$in_LASSO), sum(v$in_Boruta), fmt(sum(v$in_RFE)), fmt(nrow(v)))
  nomodel <- function(l) roc_absent("no CpGs\nselected,\nno model") |> boxed(l)
  note <- ggplot() + annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "grey94", colour = "grey35", linewidth = 0.45) +
    annotate("text", x = 0.5, y = 0.5, label = msg, size = TXT + 0.6, colour = INK, lineheight = 1.3) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + theme_void(base_family = FONT) + theme(plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
  pn <- list(venn_panel(d) |> boxed("selector overlap"), nomodel("single-CpG AUC"), nomodel("external AUC"), nomodel("train"), nomodel("nested CV"), nomodel("internal test"),
             roc_absent("no male\nsamples in\nGSE111942") |> boxed("GSE"), nomodel("E-MTAB"))
  pn <- c(Map(tag, pn, letters[seq_along(pn)]), list(tag(note, letters[length(pn) + 1]))); names(pn) <- LETTERS[seq_along(pn)]
  wrap_plots(pn, design = "ABCD\nEFGH\nIIII", widths = rep(1, 4), heights = c(1, 1, 0.78)) +
    plot_annotation(title = title, theme = theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2)))
}
build_figure <- function(pipe, strata = META[[pipe]]$strata, title = META[[pipe]]$title) {
  if (pipe == "fcombo") return(build_fem_combined(title, strata))
  if (FEM && load_block(pipe, strata)$empty) return(build_empty_figure(load_block(pipe, strata), title))
  m <- META[[pipe]]; m$strata <- strata; m$title <- title; COMPACT <<- FALSE; ID_LABELS <<- (pipe %in% c("p5", "p9", "p10", "p11", "p12", "p13", "p14", "p15")); sel <- !is.na(m$sel); SELFIG <<- sel; two <- length(m$strata) == 2
  ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
  if (two) {
    allp <- list(); k <- 0
    if (pipe == "p5") COMPACT <<- TRUE          # short ROC boxes: AUC labels in two columns so they stay legible
    for (sx in m$strata) { pn <- block_panels(pipe, sx, load_block(pipe, sx)); allp <- c(allp, list(block_banner(pipe, sx)), Map(tag, pn, letters[k + seq_along(pn)])); k <- k + length(pn) }
    if (pipe == "p5") allp <- c(allp, list(tag(auc_table_both(load_block(pipe, "female"), load_block(pipe, "male")), letters[k + 1])))   # p5: one table, female above male in each cell
    names(allp) <- LETTERS[seq_along(allp)]
    design <- if (pipe == "p5") "AAAA\nBCDE\nFGHI\nJJJJ\nKLMN\nOPQR\nSSSS" else if (sel) "AAAAAA\nBCDEFG\nHIJKLM\nNNNNNN\nOPQRST\nUVWXYZ" else "AAAA\nBCDE\nFGHI\nJJJJ\nKLMN\nOPQR"
    return(wrap_plots(allp, design = design, widths = rep(1, if (sel) 6 else 4), heights = if (pipe == "p5") c(0.15, 1, 1, 0.15, 1, 1, 0.95) else c(0.17, 1, 1, 0.17, 1, 1)) + plot_annotation(title = m$title, theme = ttl_theme))
  }
  plots <- c(block_panels(pipe, m$strata, load_block(pipe, m$strata)), list(auc_table_panel(load_block(pipe, m$strata))))
  plots <- Map(tag, plots, letters[seq_along(plots)]); names(plots) <- LETTERS[seq_along(plots)]
  if (FEM) return(wrap_plots(plots, design = "ABCD\nEFGH\nIIII", widths = rep(1, 4), heights = c(1, 1, 0.78)) + plot_annotation(title = m$title, theme = ttl_theme))   # 8 panels + table, same 4-column box size as the other figures
  if (pipe %in% c("p10", "p11", "p12", "p13", "p14", "p15")) return(wrap_plots(plots, design = "ABC#\nDEFG\nHHHH", widths = rep(1, 4), heights = c(1, 1, 0.78)) + plot_annotation(title = m$title, theme = ttl_theme))
  if (sel) return(wrap_plots(plots, design = "ABCDEF\nGHIJKL\nMMMMMM", widths = rep(1, 6), heights = c(1, 1, 0.78)) + plot_annotation(title = m$title, theme = ttl_theme))   # selection pipelines: six columns as in the two-stratum figure
  wrap_plots(plots, design = "ABCD\nEFGH\nIIII", widths = rep(1, 4), heights = c(1, 1, 0.78)) + plot_annotation(title = m$title, theme = ttl_theme)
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
args <- commandArgs(trailingOnly = TRUE)
num_args <- args[grepl("^[0-9]+$", args)]; file_args <- args[grepl("[.]png$", args)]
n_panel <- function(pipe, sx) length(readRDS(file.path(DIR$proc, sprintf("diag_pred_%s_%s.rds", pipe, sx)))$panel)
SXL <- c(female = "FEMALE", male = "MALE", pooled = "COMBINED")
job <- function(file, pipe, strata, title, fem = FALSE) list(file = file, pipe = pipe, strata = strata, title = title, fem = fem)
JOBS <- list()
for (pipe in names(META)) {
  k <- sub("^p", "", pipe)
  if (pipe == "p5") {
    JOBS <- c(JOBS, list(
      job("Figure_sex_in_FEMALE.png",   pipe, "female", NULL),
      job("Figure_sex_in_MALE.png",     pipe, "male",   NULL),
      job("Figure_sex_in_combined.png", pipe, "pooled", NULL)))
  } else if (pipe == "p9") {
    for (sx in names(SXL)) JOBS <- c(JOBS, list(job(sprintf("FigureMR_%s.png", SXL[[sx]]), pipe, sx, NULL)))
  } else if (pipe == "p10") {
    for (sx in names(SXL)) JOBS <- c(JOBS, list(job(sprintf("Figure1_%s.png", SXL[[sx]]), pipe, sx, NULL)))
  } else if (pipe %in% c("p13", "p14", "p15")) {   # female single-selector panels: drawn only in the FEMALE folder (jobs below)
  } else if (pipe %in% c("p11", "p12")) {   # second module x DMR design: LASSO + Boruta + RFE
    for (sx in names(SXL)) JOBS <- c(JOBS, list(job(sprintf(if (pipe == "p12") "Figure1_LBR_%s.png" else "Figure1_LBR_majority_%s.png", SXL[[sx]]), pipe, sx, local({ sx <- sx; pipe <- pipe; function() {
      v <- fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", sx))); pool <- fread(fs_tab(sprintf("feature_selection_summary_%s_lbr_moduledmr.csv", sx)))$n_input[1]
      sxl <- if (sx == "pooled") "combined" else sx; uq <- if (sx == "pooled") "unique " else ""
      if (pipe == "p12") NULL
      else sprintf("LASSO / Boruta / RFE, %s: majority-vote panel of %d CpGs (%d genes) from %s %smodule x DMR candidates", sxl, v[n_votes >= 2, .N], n_genes(v[n_votes >= 2, cpg]), fmt(pool), uq) } }))))
  } else if (pipe == "p7") {
    JOBS <- c(JOBS, list(job("Figure_combinedsurrogate_in_combined.png", pipe, "pooled", NULL)))
  } else if (length(META[[pipe]]$strata) == 1) JOBS <- c(JOBS, list(job(sprintf("Figure%s.png", k), pipe, META[[pipe]]$strata, META[[pipe]]$title)))   # no figure puts female and male in one image
  if (pipe == "p1") for (sx in names(SXL)) JOBS <- c(JOBS, list(job(sprintf("Figure1_%s_diagnostic.png", SXL[[sx]]), pipe, sx, local({ sx <- sx; function() {
    pool <- fread(fs_tab(sprintf("feature_selection_summary_%s_moduledmr.csv", sx)))$n_input[1]
    sprintf("Pipeline 1, %s: majority-vote panel of %d CpGs selected from %s %smodule x DMR candidate CpGs", if (sx == "pooled") "combined" else sx, n_panel("p1", sx), fmt(pool), if (sx == "pooled") "unique " else "") } }))))
}
for (sx in c("female", "male")) {
  for (st in FEM_SETS) JOBS <- c(JOBS, list(local({ st <- st; sx <- sx; job(sub("^FEMALE", toupper(sx), st$file), st$pipe, sx, function() {
    pf <- file.path(DIR$proc, sprintf("diag_pred_%s_%s.rds", st$pipe, sx)); pool <- fread(fs_tab(sprintf("feature_selection_summary_%s_lbr_moduledmr.csv", sx)))$n_input[1]
    if (!file.exists(pf)) return(sprintf("%s, %s: no CpG selected (0 of %s module x DMR candidates), no model fitted", tools::toTitleCase(sx), st$nm, fmt(pool)))
    P <- readRDS(pf); pl <- P$panel
    dg <- P$internal[, .(const = uniqueN(prob) == 1), by = algorithm][const == TRUE, algorithm]
    sprintf("%s, %s: %d CpGs (%d genes) from %s module x DMR candidates%s", tools::toTitleCase(sx), st$nm, length(pl), n_genes(pl), fmt(pool),
            if (length(dg)) sprintf(" (%s fit degenerate: constant predictions)", paste(alg_short[dg], collapse = ", ")) else "") }, fem = TRUE) })))
  JOBS <- c(JOBS, list(local({ sx <- sx; job(sprintf("%s_combined_5panels.png", toupper(sx)), "fcombo", sx, function() {
    dg <- unlist(lapply(FEM_SETS, function(st) { pf <- file.path(DIR$proc, sprintf("diag_pred_%s_%s.rds", st$pipe, sx)); if (!file.exists(pf)) return(NULL)
      a <- readRDS(pf)$internal[, .(const = uniqueN(prob) == 1), by = algorithm][const == TRUE, algorithm]; if (length(a)) sprintf("%s of %s", alg_short[a], st$lab) }))   # algorithms whose predictions are constant (did not fit)
    sprintf("%s: train, test and external ROC of the five panels (LASSO, Boruta, RFE, 2 of 3, all three)%s", tools::toTitleCase(sx), if (length(dg)) sprintf("; %s: degenerate fit", paste(dg, collapse = ", ")) else "") }, fem = TRUE) })))
}
JOBS <- Filter(function(j) (!length(num_args) || sub("^p", "", j$pipe) %in% num_args) && (!length(file_args) || j$file %in% file_args), JOBS)
for (job in JOBS) {
  FEM <- isTRUE(job$fem)
  fig <- build_figure(job$pipe, job$strata, if (is.function(job$title)) job$title() else job$title)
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
  sub <- if (isTRUE(job$fem)) file.path("6_modDMR_LBR", toupper(job$strata))
         else if (job$pipe %in% c("p11", "p12")) file.path("6_modDMR_LBR", "2_venn_ROC")   # second design
         else if (job$pipe == "p10") "2_modDMR_venn_ROC"                              # p10 = Figure1_{FEMALE,MALE,COMBINED}.png
         else if (grepl("^FigureMR_", job$file)) "3_MR_CpGs"
         else if (grepl("^Figure_sex_in_", job$file)) "4_interaction_CpGs"
         else if (grepl("^Figure_combinedsurrogate", job$file)) "5_SV_DMP_CpGs" else ""
  outdir <- file.path(DIR$fig, sub); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(outdir, job$file)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
}
