#!/usr/bin/env Rscript
# 10_wgcna_per_sex_composite.R — ONE summary figure per sex for the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(magick) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FONT <- "Arial"                                            # one sans-serif family for every text element
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt                     # axis titles BASE pt, tick labels BASE - 1, in-panel text BASE - 1.5
MARGIN_PX <- 60                                            # white space between the drawing and the canvas edge, all four sides (0.2 in)
HUB_KME <- 0.80; HUB_GS <- 0.20; R2_CUT <- 0.85            # as in 02 and 01
N_ROWS <- 10                                               # module slots in d-f (TARGET_MODULES of 01)
N_KME <- 3                                                 # modules shown in g
XLIM_H <- 1.2                                              # panel h x-range; CpGs beyond it are drawn at the edge and labelled
INK <- "grey15"; MUTED <- "grey45"; SIG <- "firebrick"
## WGCNA colour names are valid R colours; "grey" is the unassigned bucket
modcol <- function(m) ifelse(m == "grey", "grey82", ifelse(m %in% colours(), m, "grey50"))
darken <- function(col, f = 0.6) rgb(t(col2rgb(col)) * f, maxColorValue = 255)
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
update_geom_defaults("text", list(family = FONT))

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1, margin = margin(2.5, 2, 2.5, 2)),
        legend.text = element_text(size = BASE - 1), legend.title = element_text(size = BASE - 1),
        legend.key.size = unit(3.5, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))

sft_all <- fread(file.path(DIR$tab, "softthreshold_fit_by_sex.csv"))
ms_all  <- fread(file.path(DIR$tab, "wgcna_module_summary_by_sex.csv"))
kme_all <- fread(file.path(DIR$tab, "wgcna_kme_gs_all_cpgs.csv"))
powers  <- readRDS(F$wgcna_rds)
pheno   <- readRDS(F$pheno_celltype_rds)
pres_all <- fread(file.path(DIR$tab, "wgcna_module_preservation_cross_sex.csv"))

tree_segments <- function(h, hang = 0.03) {
  n <- length(h$order); xleaf <- match(seq_len(n), h$order); drop <- hang * diff(range(h$height))
  nx <- ny <- numeric(n - 1); out <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    ab <- h$merge[i, ]
    cx <- ifelse(ab < 0, xleaf[abs(ab)], nx[pmax(ab, 1)])
    cy <- ifelse(ab < 0, pmax(h$height[i] - drop, 0), ny[pmax(ab, 1)])
    nx[i] <- mean(cx); ny[i] <- h$height[i]
    out[[i]] <- list(x = c(cx, cx[1]), xend = c(cx, cx[2]), y = c(cy, ny[i]), yend = rep(ny[i], 3))
  }
  rbindlist(out)
}

build_figure <- function(sx) {
  SX <- toupper(substr(sx, 1, 1))
  net  <- readRDS(file.path(DIR$proc, sprintf("wgcna_sexstrat_net_%s.rds", sx)))
  inp  <- readRDS(file.path(DIR$proc, sprintf("wgcna_input_%s.rds", sx)))
  cons <- fread(file.path(DIR$tab, sprintf("module_assignment_%s_merged10.csv", sx)))
  stopifnot(identical(cons$cpg, rownames(inp)), length(net$colors) == nrow(cons))
  grp <- pheno[match(colnames(inp), gsm), group]
  pw <- powers[[sx]]$power   # not `power`: that is a column of the soft-threshold table
  ms <- ms_all[sex == sx & module != "grey"][order(-abs(cor_RA))]
  top <- ms[order(fdr_RA)][1, module]                       # selection rule of 07 / 02
  stopifnot(top == ms$module[1], nrow(ms) <= N_ROWS)
  n_init <- uniqueN(setdiff(net$colors, "grey"))
  other <- setdiff(c("female", "male"), sx)
  log(sprintf("%s: n = %d (%d RA, %d control), power %d, %d -> %d modules, top module %s",
              sx, length(grp), sum(grp == "RA"), sum(grp == "Control"), pw, n_init, nrow(ms), top))
  tag <- function(p, l) p + labs(tag = l)

  ## ---- a, b: soft threshold ---------------------------------------------------
  sft <- sft_all[sex == sx]; sel <- sft[power == pw]
  pa <- ggplot(sft, aes(power, signed_fit)) +
    geom_hline(yintercept = R2_CUT, linetype = "dashed", colour = SIG, linewidth = 0.4) +
    annotate("text", x = 1, y = R2_CUT, label = sprintf("target %.2f", R2_CUT), hjust = 0, vjust = -0.5, size = TXT, colour = MUTED) +
    geom_line(colour = "grey60", linewidth = 0.45) + geom_point(size = 1, colour = INK) +
    geom_point(data = sel, size = 2.3, colour = SIG) +
    geom_text(data = sel, aes(y = -0.66, label = sprintf("power %d used\nR² = %.2f", power, signed_fit)), hjust = 1, vjust = 0, size = TXT, colour = INK, lineheight = 0.9) +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) + scale_y_continuous(limits = c(-0.7, 1), breaks = seq(-0.5, 1, 0.5)) +
    labs(x = "Soft-thresholding power", y = "Scale-free fit (R²)") + th
  pb <- ggplot(sft, aes(power, mean_k)) +
    geom_line(colour = "grey60", linewidth = 0.45) + geom_point(size = 1, colour = INK) +
    geom_point(data = sel, size = 2.3, colour = SIG) +
    geom_text(data = sel, aes(label = sprintf("power %d used\nmean k = %.0f", power, mean_k)), hjust = 1, vjust = -0.5, size = TXT, colour = INK, lineheight = 0.9) +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) + scale_y_continuous(limits = c(0, 11500), labels = fmt) +
    labs(x = "Soft-thresholding power", y = "Mean connectivity") + th

  ## ---- c: preservation of this sex's modules in the network of the other sex (02) --
  pr <- pres_all[reference == sx & !module %in% c("grey", "gold")]
  stopifnot(setequal(pr$module, ms$module))
  zl <- data.table(z = c(2, 10), lab = c("Z = 2", "Z = 10"))
  pcz <- ggplot(pr, aes(moduleSize, Zsummary)) +
    geom_hline(data = zl, aes(yintercept = z), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_text(data = zl, aes(x = 1500, y = z, label = lab), hjust = 1, vjust = -0.4, size = TXT - 0.3, colour = MUTED) +
    geom_point(aes(fill = modcol(module)), shape = 21, colour = "grey20", stroke = 0.3, size = 2) + scale_fill_identity() +
    geom_text(data = pr[module == top], aes(label = module), hjust = 1.25, vjust = 0.4, size = TXT, colour = INK) +
    scale_x_log10(limits = c(10, 1500), breaks = c(10, 100, 1000), labels = fmt) + scale_y_continuous(limits = c(-1, 62), breaks = seq(0, 60, 20)) +
    labs(x = sprintf("CpGs tested in %s network", other), y = "Zsummary") + th

  ## ---- d: dendrograms, one box per main block ------------------------------------
  blocks <- which(lengths(net$blockGenes) >= 1000); stopifnot(length(blocks) == 4)
  dend <- function(b, first) {
    g <- net$blockGenes[[b]][net$dendrograms[[b]]$order]
    bar <- rbind(data.table(x = seq_along(g), y = -0.085, col = modcol(net$colors[g])), data.table(x = seq_along(g), y = -0.235, col = modcol(cons$module[g])))
    seg <- tree_segments(net$dendrograms[[b]]); seg[, lab := "block"]; bar[, lab := "block"]      # one-level facet = a strip above the box
    ggplot() +
      geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.1, colour = "black", lineend = "butt") +
      geom_raster(data = bar, aes(x, y, fill = col)) + scale_fill_identity() +
      geom_hline(yintercept = -0.16, colour = "white", linewidth = 0.6) +
      facet_wrap(~lab, labeller = as_labeller(function(x) sprintf("Block %d (%s CpGs)", b, fmt(length(g))))) +
      scale_x_continuous(expand = c(0, 0)) +
      scale_y_continuous(breaks = c(-0.235, -0.085, seq(0.2, 1, 0.2)), expand = c(0, 0), limits = c(-0.31, 1.02),
                         labels = c("merged", "initial", sprintf("%.1f", seq(0.2, 1, 0.2)))) +
      labs(x = NULL, y = if (first) "Height (1 − TOM)" else NULL) + th +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major = element_blank())
  }
  pdn <- lapply(seq_along(blocks), function(i) dend(blocks[i], i == 1))

  ## ---- e, f, g: one slot per consolidated module, N_ROWS slots in both sexes ------
  ms[, yy := N_ROWS + 1 - seq_len(.N)]
  ms[, lab := sprintf("%s (%s)", module, fmt(n_cpgs))]
  ysc <- scale_y_continuous(limits = c(0.5, N_ROWS + 0.5), breaks = ms$yy, expand = c(0, 0))
  KIND <- c("unadjusted", "SV-adjusted, FDR < 0.05", "SV-adjusted, n.s.")
  pe <- ggplot(ms, aes(y = yy)) +
    geom_tile(aes(x = 0.85, fill = cor_RA), width = 1.3, height = 1, colour = "white", linewidth = 0.5) +
    geom_text(aes(x = 0.85, label = sprintf("%.2f (%.0e)", cor_RA, p_RA)), size = TXT - 0.45, colour = INK) +
    geom_tile(aes(x = 0.1), width = 0.1, height = 0.62, fill = modcol(ms$module), colour = "grey30", linewidth = 0.25) +
    geom_text(aes(x = 0.01, label = lab, fontface = ifelse(module == top, "bold", "plain")), hjust = 1, size = TXT - 0.3, colour = INK) +
    scale_fill_gradient2(low = "#2C6DB2", mid = "white", high = "#C4342B", midpoint = 0, limits = c(-0.4, 0.4), name = "r with RA (panel e)",
                         breaks = c(-0.4, 0, 0.4), guide = guide_colourbar(order = 1, direction = "horizontal", title.position = "top",
                                                                           barwidth = unit(30, "mm"), barheight = unit(2.5, "mm"))) +
    scale_x_continuous(limits = c(-1.3, 1.5), breaks = 0.85, labels = "r (P) with RA", position = "top", expand = c(0, 0)) + ysc +
    labs(x = NULL, y = NULL) + th +
    theme(panel.border = element_blank(), panel.grid.major = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(),
          axis.ticks.length = unit(0, "mm"))
  tt <- rbind(ms[, .(yy, t = t_RA, kind = KIND[1])], ms[, .(yy, t = t_RA_adjSV, kind = ifelse(fdr_RA_adjSV < 0.05, KIND[2], KIND[3]))])
  tt[, kind := factor(kind, KIND)]
  pf <- ggplot(ms, aes(y = yy)) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.35) +
    geom_segment(aes(x = t_RA, xend = t_RA_adjSV, yend = yy), colour = "grey60", linewidth = 0.4) +
    geom_point(data = tt, aes(t, shape = kind, colour = kind), size = 1.7, stroke = 0.45, show.legend = TRUE) +
    scale_shape_manual(values = setNames(c(1, 16, 16), KIND), limits = KIND, drop = FALSE, name = "t-statistic (panel f)") +
    scale_colour_manual(values = setNames(c("grey30", SIG, "grey30"), KIND), limits = KIND, drop = FALSE, name = "t-statistic (panel f)") +
    guides(shape = guide_legend(order = 2, direction = "vertical"), colour = guide_legend(order = 2, direction = "vertical")) +
    scale_x_continuous(limits = c(-6.5, 6.5), breaks = seq(-6, 6, 3)) + ysc +
    labs(x = "t-statistic, RA on eigengene", y = NULL) + th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  bg <- ms_all[sex == sx, 100 * sum(n_in_region) / sum(n_cpgs)]   # all 20,000 network CpGs, unassigned included
  pgr <- ggplot(ms) +
    geom_rect(aes(xmin = 0, xmax = pct_in_region, ymin = yy - 0.31, ymax = yy + 0.31), fill = modcol(ms$module), colour = "grey30", linewidth = 0.25) +
    geom_vline(xintercept = bg, linetype = "dashed", linewidth = 0.35, colour = INK) +
    geom_text(aes(x = pmax(pct_in_region, bg), y = yy, label = fmt(n_in_region)), hjust = -0.3, size = TXT - 0.45, colour = INK) +
    scale_x_continuous(limits = c(0, 118), breaks = seq(0, 100, 25), expand = c(0, 0)) + ysc +
    labs(x = "CpGs inside a region (%)", y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())

  ## ---- h: kME against GS, one box per module, points in the module colour ---------
  k <- kme_all[sex == sx]
  kmods <- ms[order(-n_hubs)][seq_len(N_KME)][order(-abs(cor_RA)), module]       # most hubs; shown in the order of panel e
  kme_box <- function(m, i) {
    d <- k[module == m]; d[, lab := if (m == top) paste(m, "(top module)") else m]
    ggplot(d, aes(kME_own, GS_RA)) +
      annotate("rect", xmin = HUB_KME, xmax = Inf, ymin = c(HUB_GS, -Inf), ymax = c(Inf, -HUB_GS), fill = "grey88") +   # hub zone, as defined in 02
      geom_point(data = d[is_hub == FALSE], shape = 21, fill = modcol(m), colour = darken(modcol(m)), alpha = 0.45, size = 0.6, stroke = 0.08) +
      geom_point(data = d[is_hub == TRUE], shape = 21, fill = modcol(m), colour = darken(modcol(m)), size = 0.8, stroke = 0.1) +
      geom_hline(yintercept = c(-HUB_GS, HUB_GS), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
      geom_vline(xintercept = HUB_KME, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
      annotate("text", x = -0.35, y = 0.41, hjust = 0, vjust = 1, size = TXT, colour = INK, lineheight = 0.9,
               label = sprintf("r = %.2f\n%s hubs", round(d[, cor(kME_own, abs(GS_RA))], 2) + 0, fmt(sum(d$is_hub)))) +   # + 0: no "-0.00"
      facet_wrap(~lab) +
      scale_x_continuous(limits = c(-0.38, 1), breaks = c(0, 0.5, 1)) + scale_y_continuous(limits = c(-0.42, 0.42), breaks = seq(-0.4, 0.4, 0.2)) +
      labs(x = if (i == 2) "Module membership (kME)" else "", y = if (i == 1) "GS (r with RA)" else NULL) + th
  }
  pk <- lapply(seq_along(kmods), function(i) kme_box(kmods[i], i))

  ## ---- i: network CpGs inside a region, by module (candidate pool) ---------------
  dmr <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", sprintf("dmr_%s_full.csv", sx)))[dmr_fdr < 0.05]
  setnames(dmr, "seqnames", "chr"); dmr[, rid := .I]; setkey(dmr, chr, start, end)
  k[, `:=`(start = pos, end = pos)]
  cand <- k[cpg %in% foverlaps(k[!is.na(pos)], dmr, by.x = c("chr", "start", "end"), nomatch = NULL)$cpg]
  dmp <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", sprintf("dmp_%s_full.csv", sx)), select = c("cpg", "logFC_M"))
  cand <- merge(cand, dmp, by = "cpg", all.x = TRUE)
  pool <- fread(list.files(file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE"), pattern = sprintf("^%s_module_x_dmr_common_probes_%s\\.csv$", top, sx), full.names = TRUE))
  stopifnot(setequal(cand[module == top, cpg], pool$cpg), cand[, .N, by = module][ms, on = "module", all(N == n_in_region | (is.na(N) & n_in_region == 0))])
  cand[, layer := fifelse(module == "grey", 1L, fifelse(module == top, 2L, 3L))]
  cand[, xp := pmin(pmax(logFC_M, -XLIM_H), XLIM_H)]
  off <- cand[xp != logFC_M]; cand_in <- cand[xp == logFC_M]
  if (nrow(off)) log(sprintf("%s: beyond the x-range of panel i: %s", sx, paste(sprintf("%s (%s, %.2f)", off$cpg, off$module, off$logFC_M), collapse = "; ")))
  log(sprintf("%s panel i: %d CpGs = %d top module (pool) + %d other modules + %d unassigned", sx, nrow(cand), sum(cand$layer == 2L), sum(cand$layer == 3L), sum(cand$layer == 1L)))
  pi_ <- ggplot(cand_in, aes(xp, GS_RA)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.35) + geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.35) +
    geom_point(data = cand_in[layer == 1L], shape = 1, colour = "grey70", size = 0.6, stroke = 0.25) +
    geom_point(data = cand_in[layer == 2L], aes(fill = modcol(module), colour = darken(modcol(module))), shape = 21, stroke = 0.1, size = 0.8, alpha = 0.8) +
    geom_point(data = cand_in[layer == 3L], aes(fill = modcol(module)), shape = 21, colour = "black", stroke = 0.25, size = 1.2) +
    geom_point(data = off, aes(fill = modcol(module)), shape = 24, colour = "black", stroke = 0.25, size = 1.4) +
    geom_text(data = off, aes(label = sprintf("%.2f", logFC_M)), hjust = 1.35, size = TXT - 0.2, colour = INK) +
    scale_fill_identity() + scale_colour_identity() +
    scale_x_continuous(limits = c(-XLIM_H, XLIM_H), breaks = c(-1, 0, 1)) + scale_y_continuous(limits = c(-0.42, 0.42), breaks = seq(-0.4, 0.4, 0.2)) +
    labs(x = "M difference, RA − control", y = "GS (r with RA)") + th

  ## ---- j, k: how the candidate pool was retained (every column of Table 3.10) -----
  apos <- readRDS(F$cpg_pos_rds)[!is.na(pos) & !is.na(chr), .(cpg, chr, start = pos, end = pos)]
  aov <- foverlaps(apos, dmr, by.x = c("chr", "start", "end"), nomatch = NULL)
  pkk <- k[cpg %in% pool$cpg]; pov <- aov[cpg %in% pool$cpg]
  stopifnot(nrow(pkk) == nrow(pool), !anyDuplicated(pov$cpg))         # every pool CpG lies in exactly one region
  T310 <- list(module = ms[module == top, n_cpgs], regions = nrow(dmr), array_in = uniqueN(aov$cpg), net_in = nrow(cand), pool = nrow(pool),
               regions_hit = uniqueN(pov$rid), pos_gs = sum(pkk$GS_RA > 0), hyper = sum(pov$meandiff > 0), hubs = sum(pkk$is_hub),
               mhc = pkk[chr == "chr6" & pos >= 28.5e6 & pos <= 33.4e6, .N])
  log(sprintf("%s Table 3.10: %s", sx, paste(names(T310), unlist(T310), sep = "=", collapse = " ")))
  ## three boxes left to right on a 0-100 x 0-10 grid: module, regions, pool
  box <- data.table(xmin = c(0, 30.5, 68.5), xmax = c(25, 63, 100), ymin = 1.2, ymax = 8.8, lw = c(0.4, 0.4, 0.8))
  txt <- rbind(
    data.table(x = 4.6, y = 7.3, face = "bold", lab = sprintf("%s module", top)),
    data.table(x = 1.6, y = c(5.4, 3.5), face = "plain", lab = c("top RA-associated module", sprintf("%s CpGs", fmt(T310$module)))),
    data.table(x = 32, y = 7.3, face = "bold", lab = "Regions, FDR < 0.05"),
    data.table(x = 32, y = c(5.4, 3.5), face = "plain", lab = c(sprintf("%s regions, %s array CpGs", fmt(T310$regions), fmt(T310$array_in)), sprintf("(%s of them in the network)", fmt(T310$net_in)))),
    data.table(x = 70, y = 7.3, face = "bold", lab = sprintf("Candidate pool: %s CpGs", fmt(T310$pool))),
    data.table(x = 70, y = c(5.4, 3.5), face = "plain", lab = c(sprintf("%.1f%% of the module", 100 * T310$pool / T310$module),
                                                                 sprintf("in %s of %s regions (%.1f%%)", fmt(T310$regions_hit), fmt(T310$regions), 100 * T310$regions_hit / T310$regions))))
  ## to_k: the arrow that leads on to panel k; only the composite has a k to point at
  flow <- function(to_k) ggplot() +
    geom_rect(data = box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "white", colour = "grey35", linewidth = box$lw) +
    annotate("rect", xmin = 1.6, xmax = 3.8, ymin = 6.6, ymax = 8.0, fill = modcol(top), colour = "grey30", linewidth = 0.25) +
    annotate("text", x = 27.75, y = 5, label = "∩", size = TXT + 1.2, colour = INK) +
    annotate("segment", x = 63, xend = 67.9, y = 5, yend = 5, linewidth = 0.45, colour = "grey35", arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    (if (to_k) annotate("segment", x = 100, xend = 104, y = 5, yend = 5, linewidth = 0.45, colour = "grey35", arrow = arrow(length = unit(1.6, "mm"), type = "closed"))) +
    geom_text(data = txt, aes(x, y, label = lab, fontface = face), hjust = 0, vjust = 0.5, size = TXT - 0.2, colour = INK) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 10), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) + theme_void(base_size = BASE, base_family = FONT) +
    theme(plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
  pj <- flow(TRUE)
  comp <- data.table(what = c("Positive GS", "Hyper. region", "Hub CpG", "Extended MHC"),
                     n = c(T310$pos_gs, T310$hyper, T310$hubs, T310$mhc), y = 4:1)
  comp[, pct := 100 * n / T310$pool]
  pkb <- ggplot(comp) +
    geom_rect(aes(xmin = 0, xmax = pct, ymin = y - 0.38, ymax = y - 0.08), fill = modcol(top), colour = "grey30", linewidth = 0.25) +
    geom_text(aes(x = 1.5, y = y + 0.2, label = what), hjust = 0, size = TXT - 0.3, colour = INK) +
    geom_text(aes(x = 100, y = y + 0.2, label = sprintf("%s (%.1f%%)", fmt(n), pct)), hjust = 1, size = TXT - 0.3, colour = INK) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.04))) + scale_y_continuous(limits = c(0.5, 4.55), expand = c(0, 0)) +
    labs(x = sprintf("Pool CpGs (%%, n = %s)", fmt(T310$pool)), y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())

  ## ---- assemble: one 4 x 5 grid, every box one cell -----------------------------------
  design <- "ABCZ\nDEFG\nTTUV\nHIJL\nMMMN"
  plots <- list(A = tag(pa, "a"), B = tag(pb, "b"), C = tag(pcz, "c"), Z = guide_area(),
                D = tag(pdn[[1]], "d"), E = pdn[[2]], F = pdn[[3]], G = pdn[[4]],
                T = tag(pe, "e"), U = tag(pf, "f"), V = tag(pgr, "g"),
                H = tag(pk[[1]], "h"), I = pk[[2]], J = pk[[3]], L = tag(pi_, "i"),
                M = tag(pj, "j"), N = tag(pkb, "k"))
  fig <- wrap_plots(plots, design = design, widths = rep(1, 4), heights = c(1, 1, 1, 1, 0.8), guides = "collect") +
    plot_annotation(                                 # no figure title: the caption carries it
                    theme = theme(plot.margin = margin(2, 2, 2, 2), legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(3, "mm")))

  ## ---- individual panels: the same objects as above, untagged, one file per grid cell ---------
  key_bottom <- theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left")
  legend_grob <- function(p) cowplot::get_legend(p + key_bottom)
  leg <- wrap_elements(full = cowplot::plot_grid(legend_grob(pe), legend_grob(pf), ncol = 1, rel_heights = c(1, 1.6), align = "v"))
  dend_tab <- function(b) { g <- net$blockGenes[[b]][net$dendrograms[[b]]$order]     # leaves in plotting order, left to right
    data.table(sex = sx, block = b, leaf_position = seq_along(g), cpg = cons$cpg[g], initial_module = net$colors[g], merged_module = cons$module[g]) }
  t_j <- data.table(sex = sx, item = c("module CpGs", "regions, FDR < 0.05", "array CpGs in the regions", "network CpGs in the regions", "candidate pool CpGs",
                                       "pool as % of the module", "regions holding a pool CpG", "regions holding a pool CpG, % of regions"),
                    value = c(T310$module, T310$regions, T310$array_in, T310$net_in, T310$pool, 100 * T310$pool / T310$module, T310$regions_hit, 100 * T310$regions_hit / T310$regions),
                    module = top)
  panels <- list(
    list(file = "a_soft_threshold_fit",       p = pa,          cols = 1, rows = "full",
         d = sft[, .(sex, power, scale_free_fit_signed = signed_fit, scale_free_fit_R2 = fit, slope, power_used = power == pw)]),
    list(file = "b_mean_connectivity",        p = pb,          cols = 1, rows = "full",
         d = sft[, .(sex, power, mean_connectivity = mean_k, power_used = power == pw)]),
    list(file = "c_preservation_zsummary",    p = pcz,         cols = 1, rows = "full",
         d = pr[, .(reference_sex = reference, tested_in_sex = test, module, module_size = moduleSize, Zsummary, Zdensity, Zconnectivity, medianRank, preservation, top_module = module == top)]),
    list(file = "d1_dendrogram_block1",       p = pdn[[1]],    cols = 1, rows = "full", d = dend_tab(blocks[1])),
    list(file = "d2_dendrogram_block2",       p = pdn[[2]],    cols = 1, rows = "full", d = dend_tab(blocks[2])),
    list(file = "d3_dendrogram_block3",       p = pdn[[3]],    cols = 1, rows = "full", d = dend_tab(blocks[3])),
    list(file = "d4_dendrogram_block4",       p = pdn[[4]],    cols = 1, rows = "full", d = dend_tab(blocks[4])),
    list(file = "e_module_RA_correlation",    p = pe + key_bottom, cols = 2, rows = "full",
         d = ms[, .(sex, module, n_cpgs, cor_RA, p_RA, fdr_RA, top_module = module == top)]),
    list(file = "f_module_RA_tstat",          p = pf + key_bottom, cols = 1, rows = "full",
         d = ms[, .(sex, module, t_RA_unadjusted = t_RA, t_RA_adjSV, p_RA_adjSV, fdr_RA_adjSV, significant_adjSV = fdr_RA_adjSV < 0.05)]),
    list(file = "g_module_region_share",      p = pgr,         cols = 1, rows = "full",
         d = ms[, .(sex, module, n_cpgs, n_in_region, pct_in_region, all_network_cpgs_pct_in_region = bg)]),
    lapply(seq_along(pk), function(i) list(file = sprintf("h%d_kME_vs_GS_%s", i, kmods[i]), p = pk[[i]], cols = 1, rows = "full",
                                           d = k[module == kmods[i], .(sex, module, cpg, gene, chr, pos, kME_own, GS_RA, is_hub)])),
    list(file = "i_region_CpGs_by_module",    p = pi_,         cols = 1, rows = "full",
         d = cand[, .(sex, module, cpg, gene, chr, pos, kME_own, GS_RA, is_hub, logFC_M, plotted_x = xp, off_scale = xp != logFC_M,
                      group = c("unassigned", "top module (candidate pool)", "other module")[layer])]),
    list(file = "j_candidate_pool_flow",      p = flow(FALSE), cols = 3, rows = "short", d = t_j),
    list(file = "k_pool_composition",         p = pkb,         cols = 1, rows = "short",
         d = comp[, .(sex = sx, module = top, measure = what, n, pct_of_pool = pct, pool_size = T310$pool)]),
    list(file = "legend_e_f",                 p = leg,         cols = 1, rows = "full", d = NULL))
  panels <- unlist(lapply(panels, function(x) if (is.null(names(x))) x else list(x)), recursive = FALSE)
  stopifnot(length(panels) == length(plots))   # every cell of the composite has exactly one file
  list(fig = fig, panels = panels)
}

render <- function(fig, w_px, h_px) {
  f <- tempfile(fileext = ".png")
  ggsave(f, fig, width = w_px / FIG$res, height = h_px / FIG$res, dpi = FIG$res, bg = "white", device = ragg::agg_png)
  image_trim(image_read(f))
}
box_edges <- function(im) {
  r <- image_data(image_convert(im, colorspace = "gray"), "gray")
  a <- matrix(as.integer(r[1, , ]), nrow = dim(r)[2]) < 140                     # x by y, TRUE = dark
  run <- apply(a, 1, function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L })
  x <- which(run > 250); c(left = min(x), right = max(x), width = nrow(a))
}
CELL_W <- round((FIG$w - 2 * MARGIN_PX) / 4); CELL_H <- round((FIG$h - 2 * MARGIN_PX) / 4.8)   # one grid cell of the composite, px
for (sx in c("female", "male")) {
  built <- build_figure(sx); fig <- built$fig
  w0 <- FIG$w - 2 * MARGIN_PX; h0 <- FIG$h - 2 * MARGIN_PX; dw <- w0; dh <- h0
  for (pass in 1:4) {                                                           # device size -> ink size is not exactly linear, so iterate
    im <- render(fig, dw, dh); ii <- image_info(im); e <- box_edges(im)
    gut_l <- e[["left"]] - 1; gut_r <- e[["width"]] - e[["right"]]              # ink outside the outermost boxes, left and right
    tw <- FIG$w - 2 * MARGIN_PX - (gut_l - gut_r)                               # ink width at which both box gaps equal MARGIN_PX + gut_l
    if (abs(ii$width - tw) <= 1 && abs(ii$height - h0) <= 1) break
    dw <- dw + (tw - ii$width); dh <- dh + (h0 - ii$height)
  }
  stopifnot(abs(ii$width - tw) <= 2, abs(ii$height - h0) <= 2)
  off_x <- round((FIG$w - (e[["right"]] - e[["left"]] + 1)) / 2) - e[["left"]] + 1   # centre the BOXES on the page
  off_y <- (FIG$h - ii$height) %/% 2
  out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
  pdir <- file.path(DIR$fig, sprintf("%s_WGCNA", toupper(sx))); dir.create(pdir, showWarnings = FALSE)
  tdir <- file.path(DIR$tab, sprintf("%s_WGCNA", toupper(sx))); dir.create(tdir, showWarnings = FALSE)   # the data behind each panel, same file names
  unlink(list.files(pdir, pattern = "\\.png$", full.names = TRUE)); unlink(list.files(tdir, pattern = "\\.csv$", full.names = TRUE))
  path <- file.path(pdir, sprintf("%s_WGCNA.png", toupper(sx)))
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))

  ## individual panels next to the composite
  for (pn in built$panels) {
    w_px <- pn$cols * CELL_W; h_px <- if (pn$rows == "full") CELL_H else round(0.8 * CELL_H)
    ggsave(file.path(pdir, paste0(pn$file, ".png")), pn$p, width = w_px / FIG$res, height = h_px / FIG$res, dpi = FIG$res, bg = "white", device = ragg::agg_png)
    if (!is.null(pn$d)) fwrite(pn$d, file.path(tdir, paste0(pn$file, ".csv")))
  }
  log(sprintf("wrote %d individual panels to %s and %d tables to %s", length(built$panels), pdir, length(list.files(tdir)), tdir))
}
