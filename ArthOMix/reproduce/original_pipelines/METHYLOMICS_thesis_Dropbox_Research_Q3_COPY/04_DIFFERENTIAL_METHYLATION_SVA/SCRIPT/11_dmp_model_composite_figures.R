#!/usr/bin/env Rscript
# 11_dmp_model_composite_figures.R -- the SVA-adjusted differential methylation
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(magick) })
source(file.path(ROOT, "UTILITIES", "SCRIPT", "panel_cut.R"))   # cut_panels(), slug()
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
DIR_NOSVA <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"
COL_PT <- "#2a78d6"; COL_HIT <- "firebrick"
grp_col <- c(Control = "#0072B2", RA = "#D55E00")
update_geom_defaults("text", list(family = FONT))
update_geom_defaults("text_repel", list(family = FONT))
set.seed(PARAM$seed)   # jitter only
CHR_LAB <- c(1, 3, 5, 7, 9, 11, 14, 17, 20)                       # Manhattan tick labels: not every chromosome fits one box

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) if (is.na(lab)) p else p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE)
tag <- function(p, l) p + labs(tag = l)
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)

SHOW_TITLE <- FALSE

BOX <- function(n) paste0("box", seq_len(n))
JOBS <- list(
  female1 = list(model = "female", file = "DMP_female1.png", keys = c("table", "qq0", "qq1", "volcano", "qqb", "dens"), design = "AAA\nBCD\nEF#",
                 ncol = 3, nrow = 3, part = " (1/2)", tbl_w = 600, tbl_pt = BASE + 0.5),
  female2 = list(model = "female", file = "DMP_female2.png", keys = c("manh", BOX(7)), design = "ABC\nDEF\nGH#",
                 ncol = 3, nrow = 3, part = " (2/2)"),
  male1 = list(model = "male", file = "DMP_male1.png", keys = c("table", "qq0", "qq1", "volcano", "qqb", "dens", "manh"), design = "AAA\nBCD\nEFG",
               ncol = 3, nrow = 3, part = " (1/2)", tbl_w = 600, tbl_pt = BASE + 0.5),
  male2 = list(model = "male", file = "DMP_male2.png", keys = BOX(10), design = "ABC\nDEF\nGHI\nJ##",
               ncol = 3, nrow = 4, part = " (2/2)"),
  combined1 = list(model = "combined", file = "DMP_combined1.png", keys = c("table", "qq1", "volcano", "qqb", "dens"), design = "AAA\nBCD\nE##",
                   ncol = 3, nrow = 3, part = " (1/2)", tbl_w = 600, tbl_pt = 7),
  combined2 = list(model = "combined", file = "DMP_combined2.png", keys = c("manh", BOX(17)), design = "ABCD\nEFGH\nIJKL\nMNOP\nQR##",
                   ncol = 4, nrow = 5, part = " (2/2)",
                   box = list(ylab = expression(beta ~ "value"), xfmt = "%s (%d)", txt = 0.8, ypos = c(br = 0.06, tick = 0.03, star = 0.12, adj = 0.31, p = 0.50, top = 0.59))))
only <- commandArgs(trailingOnly = TRUE)
if (length(only)) JOBS <- JOBS[names(JOBS) %in% only | vapply(JOBS, function(j) j$model %in% only, NA)]
stopifnot(length(JOBS) > 0)
MODELS <- unique(vapply(JOBS, function(j) j$model, ""))
TABLE_OF <- c(female = "DMP_female_SVA.csv", male = "DMP_male_SVA.csv", combined = "DMP_COMBINED_SVA.csv")
SEX_OF   <- list(female = "F", male = "M", combined = c("F", "M"))
WHO      <- c(female = "Female", male = "Male", combined = "Combined (both sexes)")

pos <- readRDS(F$cpg_pos_rds)                                     # cpg, chr, pos, gene
stats_sex  <- fread(file.path(DIR$tab, "qq_calibration_stats.csv"))
stats_comb <- fread(file.path(DIR$tab, "dmp_combined_calibration_stats.csv"))
read_tab <- function(mod) { t <- fread(file.path(DIR$tab, TABLE_OF[[mod]])); if (mod == "combined") t[adj_p < 0.05] else t }
TAB <- setNames(lapply(MODELS, read_tab), MODELS)

## beta values of the table CpGs, exactly the samples of the SVA models (01, 07)
beta  <- readRDS(F$beta_rds); pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
pheno <- pheno[gsm %in% train_gsms()]
BETA <- beta[unique(unlist(lapply(TAB, `[[`, "probe_id"))), pheno$gsm, drop = FALSE]; rm(beta); invisible(gc())

prep <- function(mod) {
  cols <- c("cpg", "p_raw", "p_bacon", "fdr_bacon")
  sva <- fread(file.path(DIR$tab, sprintf("dmp_%s_full.csv", mod)), select = c(cols, "dbeta"))
  nosva <- if (mod == "combined") NULL else fread(file.path(DIR_NOSVA, sprintf("dmp_%s_full.csv", mod)), select = cols)   # the combined model has no version without surrogate variables
  if (!is.null(nosva)) stopifnot(nrow(nosva) == nrow(sva), setequal(nosva$cpg, sva$cpg))   # each table is sorted by its own p values; only the CpG set must match
  st <- if (mod == "combined") { r <- stats_comb[model == "combined_sva"]; list(lam_nosva = NA_real_, lam_sva = r$lambda_raw, lam_bacon = r$lambda_bacon, n_sv = r$n_sv) }
        else list(lam_nosva = stats_sex[model == paste0(mod, "_nosva"), lambda_raw], lam_sva = stats_sex[model == paste0(mod, "_sva"), lambda_raw],
                  lam_bacon = stats_sex[model == paste0(mod, "_sva"), lambda_bacon], n_sv = stats_sex[model == paste0(mod, "_sva"), n_sv])
  sva <- merge(sva, pos, by = "cpg", all.x = TRUE)
  sva[, chr_num := suppressWarnings(as.integer(gsub("chr", "", chr)))]
  sva[, lab := ifelse(is.na(gene) | gene == "", cpg, sub("[;/].*", "", gene))]      # gene symbol, probe ID where unannotated
  sva[, hit := fdr_bacon < 0.05]
  thr <- if (any(sva$hit)) max(sva$p_bacon[sva$hit]) else NA_real_                   # largest bacon p still passing FDR < 0.05 (none in males)
  tab <- TAB[[mod]]
  ph <- pheno[sex %in% SEX_OF[[mod]]]
  if (mod == "male") stopifnot(!any(sva$hit), setequal(tab$probe_id, sva[order(p_bacon)][seq_len(nrow(tab)), cpg]))   # males: the table is the strongest CpGs, none significant
  else stopifnot(all(tab$probe_id %in% sva[hit == TRUE, cpg]), nrow(tab) == sum(sva$hit))
  if (mod == "combined") stopifnot(nrow(ph) == stats_comb$n)
  bx <- BETA[tab$probe_id, ph$gsm, drop = FALSE]
  n_grp <- table(ph$group)
  log(sprintf("%s: %d samples (%d Control, %d RA), %s CpGs, %d surrogate variables, %d CpGs at FDR < 0.05, %d in the table", mod, nrow(ph), n_grp[["Control"]], n_grp[["RA"]],
              fmt(nrow(sva)), st$n_sv, sum(sva$hit), nrow(tab)))
  c(list(mod = mod, sva = sva, nosva = nosva, thr = thr, tab = tab, ph = ph, bx = bx, n_grp = n_grp, n_cpg = nrow(sva)), st)
}
MD <- setNames(lapply(MODELS, prep), MODELS)
n_cpg <- unique(vapply(MD, function(m) m$n_cpg, 1L)); stopifnot(length(n_cpg) == 1)

keep  <- unique(c(1:5000, round(10^seq(log10(5000), log10(n_cpg), length.out = 3000))))
expct <- -log10(ppoints(n_cpg))[keep]
band  <- data.table(x = expct, lo = -log10(qbeta(0.975, keep, n_cpg - keep + 1)), hi = -log10(qbeta(0.025, keep, n_cpg - keep + 1)))
XLIM  <- c(0, 6.2); stopifnot(max(expct) < XLIM[2])
bonf_y <- -log10(0.05 / n_cpg)
qq_panel <- function(p, hit, lambda, ylim, line_y, line_col, line_type, digits = 2) {
  ord <- order(p)[keep]
  d <- data.table(x = expct, y = -log10(p[ord]), hit = hit[ord])
  stopifnot(sum(d$hit) == sum(hit))                              # thinning never drops a highlighted CpG
  ggplot() +
    geom_ribbon(data = band, aes(x, ymin = lo, ymax = hi), fill = "grey50", alpha = 0.22) +
    (if (is.na(line_y)) NULL else geom_hline(yintercept = line_y, linetype = line_type, colour = line_col, linewidth = 0.4)) +
    geom_point(data = d[hit == FALSE], aes(x, y), size = 0.5, alpha = 0.65, colour = COL_PT) +
    geom_abline(slope = 1, intercept = 0, colour = INK, linewidth = 0.4) +
    geom_point(data = d[hit == TRUE], aes(x, y), size = 1.4, colour = COL_HIT) +
    annotate("text", x = 0.15, y = ylim[2] * 0.93, hjust = 0, size = TXT, colour = INK, label = sprintf('lambda == "%s"', formatC(lambda, digits = digits, format = "f")), parse = TRUE) +
    coord_cartesian(xlim = XLIM, ylim = ylim, expand = FALSE) + scale_x_continuous(breaks = 0:6) +
    labs(x = expression(Expected ~ -log[10](p)), y = expression(Observed ~ -log[10](p))) + th
}

TABLE_PAD_PT <- 9
table_panel <- function(M, w_pt, size_pt) {
  tab <- M$tab; n <- nrow(tab)
  blank <- function(x) ifelse(is.na(x) | x == "", "-", x)
  cols <- list(probe = c("Probe ID", tab$probe_id), chr = c("Chr", as.character(tab$chr)), position = c("Position", fmt(tab$position)),
               gene = c("Gene", blank(tab$gene)), region = c("Gene region", blank(tab$gene_region)), db = c("Δβ", sprintf("%.3f", tab$delta_beta)),
               p = c("P", sprintf("%.2E", tab$p_value)), adj = c("Adj.P", sprintf("%.2E", tab$adj_p)))
  if (M$mod == "combined") cols <- c(cols, list(dbf = c("Δβ F", sprintf("%.3f", tab$delta_beta_females)), dbm = c("Δβ M", sprintf("%.3f", tab$delta_beta_males)),
               dbmf = c("Δβ M-F", sprintf("%.3f", tab$delta_beta_males_vs_females)), pint = c("P sex", sprintf("%.2E", tab$p_value_interaction)),
               aint = c("Adj.P sex", sprintf("%.2E", tab$adj_p_interaction))))
  right <- !(names(cols) %in% c("probe", "chr", "position", "gene", "region"))      # numeric columns are right-aligned
  tw <- function(x, bold = FALSE) systemfonts::shape_string(x, family = FONT, weight = if (bold) "bold" else "normal", size = size_pt, res = 72)$metrics$width
  w  <- vapply(cols, function(v) max(tw(v[-1]), tw(v[1], TRUE)), 1)
  gap <- (w_pt - 2 * TABLE_PAD_PT - sum(w)) / (length(w) - 1); stopifnot(gap > 6)     # 6 pt: below this the columns would touch
  x0 <- TABLE_PAD_PT + c(0, cumsum(w[-length(w)] + gap))
  ax <- ifelse(right, x0 + w, x0) / w_pt; hj <- as.numeric(right)
  long <- rbindlist(lapply(seq_along(cols), function(k) data.table(x = ax[k], hjust = hj[k], y = n:1, lab = cols[[k]][-1])))
  head <- data.table(x = ax, hjust = hj, y = n + 1, lab = vapply(cols, `[`, "", 1))
  d <- data.table(y = n:1)
  ggplot() +
    geom_rect(data = d[seq(2, n, by = 2)], aes(ymin = y - 0.5, ymax = y + 0.5), xmin = 0, xmax = 1, fill = "grey96") +
    annotate("segment", x = 0, xend = 1, y = n + 0.5, yend = n + 0.5, linewidth = 0.4, colour = "grey35") +
    geom_text(data = long, aes(x = x, y = y, label = lab, hjust = hjust), size = size_pt / .pt, colour = INK) +
    geom_text(data = head, aes(x = x, y = y, label = lab, hjust = hjust), size = size_pt / .pt, fontface = "bold", colour = INK) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, n + 1.6), expand = c(0, 0)) +
    th + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())   # panel.grid.major is set in th, so it must be blanked itself
}

BOX_DEFAULT <- list(ylab = expression("DNA methylation (" * beta * " value)"), xfmt = "%s\n(n = %d)", txt = 0.95,
                    ypos = c(br = 0.06, tick = 0.03, star = 0.11, adj = 0.27, p = 0.40, top = 0.49))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
panels_for <- function(M) {
  sva <- M$sva; nosva <- M$nosva; thr <- M$thr; tab <- M$tab; any_hit <- any(sva$hit)
  red_line <- if (is.na(thr)) NULL else geom_hline(yintercept = -log10(thr), linetype = 2, colour = COL_HIT, linewidth = 0.4)
  ymax <- -log10(min(sva$p_bacon)); ybreaks <- seq(0, floor(ymax), 2)                      # no tick above the data
  crowded <- sum(sva$hit) > 10
  lab_sz <- TXT * (if (crowded) 0.72 else 0.85); lab_force <- if (crowded) 10 else 4; lab_pad <- if (crowded) 0.35 else 0.5
  headroom   <- expansion(mult = c(0.02, if (!any_hit) 0.05 else if (crowded) 0.75 else 0.32))   # room for the labels, only where there are labels
  headroom_m <- expansion(mult = c(0.02, if (!any_hit) 0.05 else if (crowded) 0.90 else 0.35))   # Manhattan labels sit higher
  YLIM <- c(0, ceiling(max(-log10(min(sva$p_raw)), if (!is.null(nosva)) -log10(min(nosva$p_raw)), bonf_y) * 1.18))   # one y-axis for the raw-p QQ panels

  volcano <- ggplot(sva, aes(dbeta, -log10(p_bacon))) +
    geom_point(data = sva[hit == FALSE], size = 0.4, alpha = 0.5, colour = "grey60") + red_line +
    geom_point(data = sva[hit == TRUE], size = 1, alpha = 0.9, colour = COL_HIT) +
    (if (any_hit) geom_text_repel(data = sva[hit == TRUE], aes(label = lab), seed = 1, size = lab_sz, max.overlaps = Inf, bg.colour = "white", bg.r = 0.12,
                                  segment.colour = "grey55", segment.size = 0.25, min.segment.length = 0, box.padding = lab_pad, force = lab_force, force_pull = 0.5,
                                  nudge_y = if (crowded) 1.6 else 0.9, ylim = c(-log10(thr) + 0.35, NA), max.iter = 100000)) +    # labels stay above the red line
    scale_y_continuous(expand = headroom, breaks = ybreaks) +
    labs(x = expression(Delta * beta ~ "(RA - Control)"), y = expression(-log[10] ~ "(p)")) + th

  dens <- ggplot(sva, aes(-log10(p_bacon))) + geom_density(fill = "grey50", alpha = 0.6, colour = "grey30") +
    labs(x = expression(Observed ~ -log[10](p)), y = "Density") + th

  mh <- sva[!is.na(chr_num)]; setorder(mh, chr_num, pos); mh[, idx := .I]
  manhattan <- function(chr_labelled) {
    ax <- mh[, .(mid = mean(idx)), by = chr_num][chr_num %in% chr_labelled]
    ggplot(mh, aes(idx, -log10(p_bacon), colour = factor(chr_num %% 2))) +
      geom_point(size = 0.35, alpha = 0.5) + red_line +
      geom_hline(yintercept = 4, linetype = 2, colour = "darkorange", linewidth = 0.4) +
      (if (any_hit) geom_text_repel(data = mh[hit == TRUE], aes(label = lab), seed = 1, colour = "black", size = lab_sz, max.overlaps = Inf, bg.colour = "white", bg.r = 0.12,
                                    segment.colour = "grey55", segment.size = 0.25, min.segment.length = 0, box.padding = lab_pad, force = lab_force, force_pull = 0.5,
                                    nudge_y = if (crowded) 2.2 else 1.2, max.iter = 100000)) +
      scale_colour_manual(values = c(`0` = "grey40", `1` = "steelblue"), guide = "none") +
      scale_x_continuous(breaks = ax$mid, labels = ax$chr_num, expand = expansion(mult = 0.01)) +
      scale_y_continuous(expand = headroom_m, breaks = ybreaks) +
      labs(x = "Chromosome (autosomes)", y = expression(-log[10] ~ "(p)")) + th +
      theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = BASE - 2.5))
  }

  box_panel <- function(i, o = NULL) {
    o <- modifyList(BOX_DEFAULT, if (is.null(o)) list() else o)
    d <- data.table(gsm = M$ph$gsm, group = factor(M$ph$group, levels = c("Control", "RA")), beta = M$bx[i, ])
    stopifnot(abs(d[, mean(beta[group == "RA"]) - mean(beta[group == "Control"])] - tab$delta_beta[i]) < 1e-10)   # plotted values reproduce the table
    lo <- min(d$beta); hi <- max(d$beta); rng <- hi - lo
    y <- hi + rng * o$ypos
    lab_p   <- sprintf('Delta*beta == "%.3f" * "," ~~ italic(P) == "%.2E"', tab$delta_beta[i], tab$p_value[i])
    lab_adj <- sprintf('"adjusted" ~ italic(P) * "-value" == "%.2E"', tab$adj_p[i])
    ggplot(d, aes(group, beta)) +
      geom_jitter(aes(colour = group), position = position_jitter(width = 0.18, height = 0, seed = i), size = 0.45, alpha = 0.35) +
      geom_boxplot(aes(colour = group), fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.45) +
      annotate("segment", x = c(1, 1, 2), xend = c(2, 1, 2), y = c(y[["br"]], y[["tick"]], y[["tick"]]), yend = c(y[["br"]], y[["br"]], y[["br"]]), linewidth = 0.35) +
      annotate("text", x = 1.5, y = y[["star"]], label = stars(tab$p_value[i]), size = 4) +
      annotate("text", x = 1.5, y = y[["adj"]], label = lab_adj, parse = TRUE, size = TXT * o$txt) +
      annotate("text", x = 1.5, y = y[["p"]], label = lab_p, parse = TRUE, size = TXT * o$txt) +
      geom_blank(data = data.table(group = "RA", beta = y[["top"]])) +
      scale_colour_manual(values = grp_col, guide = "none") +
      scale_x_discrete(labels = setNames(sprintf(o$xfmt, names(grp_col), M$n_grp[names(grp_col)]), names(grp_col))) +
      labs(x = NULL, y = o$ylab) + th + theme(panel.grid.major.x = element_blank())
  }
  strip_of <- function(i) { g <- tab$gene[i]; if (is.na(g) || g == "") tab$probe_id[i] else sprintf("%s (%s)", tab$probe_id[i], sub(";.*", "", g)) }

  table_strip <- NA_character_                       # the table box carries no title; the caption names it
  P <- list(table = function(j) table_panel(M, j$tbl_w, j$tbl_pt), manh = function(j) manhattan(CHR_LAB), volcano = function(j) volcano, dens = function(j) dens,
            qqb = function(j) qq_panel(sva$p_bacon, sva$hit, M$lam_bacon, c(0, ceiling(ymax * 1.18)), if (is.na(thr)) NA_real_ else -log10(thr), COL_HIT, 2, digits = 3))   # three decimals as in the summary figure
  S <- list(table = table_strip, volcano = "Volcano: bacon-corrected p", qqb = "QQ: bacon-corrected p", dens = "Density: bacon-corrected p", manh = "Manhattan: bacon-corrected p")
  if (M$mod == "combined") {
    P$qq1 <- function(j) qq_panel(sva$p_raw, sva$hit, M$lam_sva, YLIM, bonf_y, "grey35", 2); S$qq1 <- sprintf("QQ: raw p, %d surrogate variables", M$n_sv)
    KEYS <- c("table", "qq1", "volcano", "qqb", "dens", "manh")
  } else {
    P$qq0 <- function(j) qq_panel(nosva$p_raw, nosva$fdr_bacon < 0.05, M$lam_nosva, YLIM, bonf_y, "grey35", 2); S$qq0 <- "QQ: without surrogate variables"
    P$qq1 <- function(j) qq_panel(sva$p_raw, sva$hit, M$lam_sva, YLIM, bonf_y, "grey35", 2); S$qq1 <- sprintf("QQ: with %d surrogate variables", M$n_sv)
    KEYS <- c("table", "qq0", "qq1", "volcano", "qqb", "dens", "manh")
  }
  for (i in seq_len(nrow(tab))) { local({ ii <- i; P[[paste0("box", ii)]] <<- function(j) box_panel(ii, j$box); S[[paste0("box", ii)]] <<- strip_of(ii) }) }
  list(P = P, S = S, KEYS = c(KEYS, BOX(nrow(tab))))
}
PN <- lapply(MD, panels_for)
for (j in JOBS) stopifnot(all(j$keys %in% PN[[j$model]]$KEYS), length(unique(grep("[A-Z]", strsplit(j$design, "")[[1]], value = TRUE))) == length(j$keys))   # design cells = panels

NAME_OF <- c(table = "table", qq0 = "qq_without_sva", qq1 = "qq_with_sva", volcano = "volcano_bacon", qqb = "qq_bacon", dens = "density_bacon", manh = "manhattan_bacon")
panel_files <- function(j) {                       # file names (no extension) of the panels of a job, named by design letter
  pn <- PN[[j$model]]; lets <- letters[match(j$keys, pn$KEYS)]
  nm <- vapply(seq_along(j$keys), function(i) { k <- j$keys[i]; sprintf("DMP_%s_%s_%s", j$model, lets[i], if (k %in% names(NAME_OF)) NAME_OF[[k]] else paste0("box_", slug(pn$S[[k]]))) }, "")
  setNames(nm, LETTERS[seq_along(j$keys)])
}
build_figure <- function(j) {
  M <- MD[[j$model]]; pn <- PN[[j$model]]
  lets <- letters[match(j$keys, pn$KEYS)]
  fig <- lapply(seq_along(j$keys), function(i) tag(boxed(pn$P[[j$keys[i]]](j), pn$S[[j$keys[i]]]), lets[i])); names(fig) <- LETTERS[seq_along(fig)]
  ttl <- sprintf("%s differential methylation analysis%s, training fold n = %d (%d controls, %d RA)", WHO[[j$model]], j$part, nrow(M$ph), M$n_grp[["Control"]], M$n_grp[["RA"]])
  ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
  fig <- wrap_plots(fig, design = j$design, widths = rep(1, j$ncol), heights = rep(1, j$nrow))
  if (SHOW_TITLE) fig + plot_annotation(title = ttl, theme = ttl_theme) else fig   # the caption in the thesis replaces the title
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
for (jn in names(JOBS)) {
  j <- JOBS[[jn]]
  fig <- build_figure(j)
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
  outdir <- file.path(DIR$fig, paste0("DMP_", j$model)); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(outdir, j$file)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
  pf <- cut_panels(out, j$design, panel_files(j), outdir, title = SHOW_TITLE, bare = if ("table" %in% j$keys) LETTERS[match("table", j$keys)] else character(0))
  log(sprintf("wrote %d panels of %s to %s/: %s", length(pf), j$file, basename(outdir), paste(sub("\\.png$", "", basename(pf)), collapse = ", ")))
}
for (m in MODELS) {                                               # the Excel table of panel a goes with the figures built from it
  xl <- file.path(DIR$tab, sub("\\.csv$", ".xlsx", TABLE_OF[[m]]))
  stopifnot("workbook missing: run 06_dmp_top_probe_tables.R first" = file.exists(xl))
  file.copy(xl, file.path(DIR$fig, paste0("DMP_", m)), overwrite = TRUE)
  log(sprintf("copied %s to DMP_%s/", basename(xl), m))
}
cat("DONE\n")
