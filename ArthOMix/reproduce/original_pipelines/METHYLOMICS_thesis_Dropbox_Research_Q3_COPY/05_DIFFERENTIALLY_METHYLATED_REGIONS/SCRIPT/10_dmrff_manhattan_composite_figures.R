#!/usr/bin/env Rscript
# 10_dmrff_manhattan_composite_figures.R -- two-panel Manhattan figures, one
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) adjustcolor(col, alpha.f = a)

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

HG19 <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431, 135534747,
          135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520, 48129895, 51304566)
OFFSET <- c(0, cumsum(as.numeric(HG19)))[1:22]
MHC <- c(28477797, 33448354)
INK <- "black"

## ---- prepare one analysis's region table for plotting -----------------------------------
prep <- function(tag, dmr_label) {
  d <- fread(file.path(DIR$tab, sprintf("dmrff_%s_full.csv", tag)))
  d[, chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))]
  d <- d[!is.na(chr_num) & chr_num >= 1 & chr_num <= 22]
  d[, `:=`(x = OFFSET[chr_num] + (start + end) / 2, y = -log10(p_region), sig = q_bh_alltests < 0.05)]
  thr_bonf <- -log10(0.05 / d$number.tests[1])
  thr_fdr  <- if (any(d$sig)) -log10(max(d[sig == TRUE, p_region])) else NA
  base_col <- ifelse(d$chr_num %% 2 == 1, "grey35", "steelblue4")
  d[, col := ifelse(sig, "firebrick", alpha(base_col, 0.35))]
  d[, cex := pmin(0.35 + 0.16 * log2(pmax(n_cpgs, 1)), 1.4)]
  list(d = d, thr_bonf = thr_bonf, thr_fdr = thr_fdr, n_tests = d$number.tests[1], dmr_label = dmr_label)
}

## ---- draw one panel into the currently open plotting region -----------------------------
panel <- function(p, letter, header, ylim, bottom) {
  d <- p$d
  par(mar = c(if (bottom) 4.4 else 1.2, 4.6, 2.2, 0.6), mgp = c(2.6, 0.7, 0))
  plot(NA, xlim = c(0, sum(as.numeric(HG19))), ylim = ylim, xaxs = "i", yaxs = "i", xlab = "", xaxt = "n",
       ylab = expression(-log[10] ~ "(region" ~ italic(p) ~ ")"))
  rect(OFFSET[6] + MHC[1], 0, OFFSET[6] + MHC[2], ylim[2], col = alpha("goldenrod1", 0.18), border = NA)
  abline(v = OFFSET[-1], col = alpha("grey70", 0.6), lwd = 0.4)
  setorder(d, sig, y)
  points(d$x, d$y, pch = 16, cex = d$cex, col = d$col)
  abline(h = p$thr_bonf, lty = 2, col = "firebrick", lwd = 1.2)
  if (!is.na(p$thr_fdr)) abline(h = p$thr_fdr, lty = 3, col = "grey25", lwd = 1.2)
  mid <- OFFSET + HG19 / 2; odd <- seq(1, 22, 2); even <- seq(2, 22, 2)
  if (bottom) {
    axis(1, at = mid[odd],  labels = odd,  cex.axis = 0.7, tick = FALSE, line = -0.6)
    axis(1, at = mid[even], labels = even, cex.axis = 0.7, tick = FALSE, line = 0.2)
    axis(1, at = OFFSET[-1], labels = FALSE, tcl = -0.25)
  } else axis(1, at = OFFSET[-1], labels = FALSE, tcl = -0.25)
  # gene labels for every DMR, with simple collision avoidance (as in the single-panel version)
  top <- d[sig == TRUE][order(p_region)]; top[, gene := sub(";.*$", "", genes)]; top <- top[!is.na(gene) & gene != ""]
  placed <- list(); xr <- diff(par("usr")[1:2])
  for (i in seq_len(nrow(top))) {
    lab <- top$gene[i]; w <- strwidth(lab, cex = 0.62); h <- strheight(lab, cex = 0.62) * 1.4
    lx <- min(max(top$x[i], par("usr")[1] + w / 2 + 0.003 * xr), par("usr")[2] - w / 2 - 0.003 * xr)
    ly <- top$y[i] + 0.05 * diff(ylim)
    repeat {
      clash <- any(abs(ly - c(p$thr_bonf, p$thr_fdr)) < h, na.rm = TRUE)
      for (q in placed) if (abs(lx - q$x) < (w + q$w) / 2 + 0.004 * xr && abs(ly - q$y) < h) { clash <- TRUE; break }
      if (!clash) break
      ly <- ly + h
    }
    placed[[length(placed) + 1]] <- list(x = lx, y = ly, w = w)
    segments(top$x[i], top$y[i], lx, ly - h * 0.45, col = "grey50", lwd = 0.5)
    text(lx, ly, lab, cex = 0.62, font = 3, adj = c(0.5, 0.5))
  }
  mtext(letter, side = 3, adj = 0, line = 0.6, font = 2, cex = 1.25, col = INK)
  mtext(header, side = 3, line = 0.6, cex = 0.95, col = INK)
}

## ---- two-panel composite: female (A) / male (B) -----------------------------------------
pF <- prep("female", "DMR"); pM <- prep("male", "DMR")
ylim <- c(0, max(pF$d$y, pM$d$y, pF$thr_bonf, pM$thr_bonf) * 1.16)
logmsg(sprintf("female: %d candidates, %d DMRs | male: %d candidates, %d DMRs -- shared y-axis to %.1f",
              nrow(pF$d), sum(pF$d$sig), nrow(pM$d), sum(pM$d$sig), ylim[2]))

legend_row <- function(dmr_label = "DMR") {
  plot.new()
  legend(x = 0.5, y = 0.92, xjust = 0.5, yjust = 1, horiz = TRUE, bty = "n", cex = 0.68, text.col = INK, x.intersp = 0.7, seg.len = 1.3,
         pt.cex = c(1, 1, NA, NA, 1), pch = c(16, 16, NA, NA, 15), lty = c(NA, NA, 2, 3, NA), lwd = c(NA, NA, 1.2, 1.2, NA),
         col = c("firebrick", alpha("grey35", 0.35), "firebrick", "grey25", alpha("goldenrod1", 0.6)),
         legend = c(sprintf("%s (BH q < 0.05)  ", dmr_label), "not significant  ", "Bonferroni p = 0.05  ", "BH q = 0.05  ", "extended MHC"))
  legend(x = 0.5, y = 0.32, xjust = 0.5, yjust = 1, horiz = TRUE, bty = "n", cex = 0.62, text.col = INK, x.intersp = 0.7, seg.len = 1.3,
         pt.cex = 0.35 + 0.16 * log2(c(2, 5, 10)), pch = 16, col = "grey35",
         title = "region size", title.adj = 0, legend = c("2 CpGs  ", "5 CpGs  ", "10 CpGs"))
}

png(file.path(DIR$fig, "dmrff_manhattan_sexstratified_composite.png"), FIG$w, FIG$h, res = FIG$res)
# three stacked cells (legend, panel A, panel B), sized by layout() so none can overlap another
layout(matrix(1:3, ncol = 1), heights = c(1.35, 4.4, 4.4))
par(oma = c(3.4, 0, 0.3, 0), bg = "white", mar = c(0, 0, 0, 0))
legend_row()
panel(pF, "A", sprintf("Female stratum (n = 345; %d candidate regions)", nrow(pF$d)), ylim, bottom = FALSE)
panel(pM, "B", sprintf("Male stratum (n = 138; %d candidate regions)", nrow(pM$d)), ylim, bottom = TRUE)
mtext("Chromosome (hg19, autosomes)", side = 1, outer = TRUE, line = 1.9, cex = 0.95, col = INK)
dev.off()
logmsg("wrote dmrff_manhattan_sexstratified_composite.png")

## ---- single-panel composite: combined (both sexes pooled) model, matching style ---------
if (file.exists(file.path(DIR$tab, "dmrff_combined_full.csv"))) {
  pC <- prep("combined", "DMR")
  ylimC <- c(0, max(pC$d$y, pC$thr_bonf) * 1.18)
  logmsg(sprintf("combined: %d candidates, %d DMRs", nrow(pC$d), sum(pC$d$sig)))
  png(file.path(DIR$fig, "dmrff_manhattan_combined.png"), FIG$w, FIG$h, res = FIG$res)
  layout(matrix(1:2, ncol = 1), heights = c(1.35, 8.7))
  par(oma = c(3.4, 0, 0.3, 0), bg = "white", mar = c(0, 0, 0, 0))
  legend_row()
  panel(pC, "", sprintf("Combined model, both sexes pooled (n = 483; %d candidate regions)", nrow(pC$d)), ylimC, bottom = TRUE)
  dev.off()
  logmsg("wrote dmrff_manhattan_combined.png")
}

## ---- single-panel composite: sex x group interaction (noSV model only) ------------------
if (file.exists(file.path(DIR$tab, "dmrff_interaction_noSV_full.csv"))) {
  pI <- prep("interaction_noSV", "sex x group interaction region")
  ylimI <- c(0, max(pI$d$y, pI$thr_bonf) * 1.18)
  logmsg(sprintf("interaction (noSV): %d candidates, %d regions at BH q<0.05", nrow(pI$d), sum(pI$d$sig)))
  png(file.path(DIR$fig, "dmrff_manhattan_interaction.png"), FIG$w, FIG$h, res = FIG$res)
  layout(matrix(1:2, ncol = 1), heights = c(1.35, 8.7))
  par(oma = c(3.4, 0, 0.3, 0), bg = "white", mar = c(0, 0, 0, 0))
  legend_row("interaction region")
  panel(pI, "", sprintf("Sex x group interaction, pooled model without surrogate variables (n = 483; %d candidate regions)", nrow(pI$d)), ylimI, bottom = TRUE)
  dev.off()
  logmsg("wrote dmrff_manhattan_interaction.png")
}
logmsg("done")
