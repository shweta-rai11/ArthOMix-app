# 05_dmrff_manhattan_figures.R -- region-level Manhattan plots of the dmrff
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) adjustcolor(col, alpha.f = a)   # vectorised over col (02's helper keeps only the first colour)

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

# hg19 (GRCh37) autosome lengths, in bp
HG19 <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
          159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
          115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
          59128983, 63025520, 48129895, 51304566)
OFFSET <- c(0, cumsum(as.numeric(HG19)))[1:22]
MHC <- c(28477797, 33448354)   # extended MHC, hg19

dmrff_manhattan <- function(sex, dmr_label = "DMR") {
  f <- file.path(DIR$tab, sprintf("dmrff_%s_full.csv", sex))
  if (!file.exists(f)) { logmsg(sprintf("%s: table not found, skipped", sex)); return(invisible(NULL)) }
  d <- fread(f)
  d[, chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))]
  d <- d[!is.na(chr_num) & chr_num >= 1 & chr_num <= 22]
  d[, `:=`(x = OFFSET[chr_num] + (start + end) / 2, y = -log10(p_region), sig = q_bh_alltests < 0.05)]
  thr_bonf <- -log10(0.05 / d$number.tests[1])
  thr_fdr  <- if (any(d$sig)) -log10(max(d[sig == TRUE, p_region])) else NA
  logmsg(sprintf("%s: %d candidate regions, %d at BH q<0.05, %d at Bonferroni p<0.05",
                 sex, nrow(d), sum(d$sig), sum(d$p_bonferroni < 0.05)))

  base_col <- ifelse(d$chr_num %% 2 == 1, "grey35", "steelblue4")
  d[, col := ifelse(sig, "firebrick", alpha(base_col, 0.35))]
  d[, cex := pmin(0.35 + 0.16 * log2(pmax(n_cpgs, 1)), 1.4)]
  ylim <- c(0, max(c(d$y, thr_bonf)) * 1.18)

  png(file.path(DIR$fig, sprintf("dmrff_manhattan_%s.png", sex)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4.2, 4.4, 1.2, 4.4) + 0.1, mgp = c(2.6, 0.7, 0))
  plot(NA, xlim = c(0, sum(as.numeric(HG19))), ylim = ylim, xaxs = "i", yaxs = "i",
       xlab = "Chromosome (hg19, autosomes)", xaxt = "n",
       ylab = expression(-log[10] ~ "(region" ~ italic(p) ~ ")"))
  rect(OFFSET[6] + MHC[1], 0, OFFSET[6] + MHC[2], ylim[2], col = alpha("goldenrod1", 0.18), border = NA)
  text(OFFSET[6] + mean(MHC), ylim[2] * 0.97, "extended MHC", cex = 0.7, col = "goldenrod4", adj = c(0.5, 1))
  abline(v = OFFSET[-1], col = alpha("grey70", 0.6), lwd = 0.4)
  setorder(d, sig, y)
  points(d$x, d$y, pch = 16, cex = d$cex, col = d$col)
  abline(h = thr_bonf, lty = 2, col = "firebrick", lwd = 1.2)
  if (!is.na(thr_fdr)) abline(h = thr_fdr, lty = 3, col = "grey25", lwd = 1.2)
  mid <- OFFSET + HG19 / 2
  odd <- seq(1, 22, 2); even <- seq(2, 22, 2)
  axis(1, at = mid[odd],  labels = odd,  cex.axis = 0.7, tick = FALSE, line = -0.6)
  axis(1, at = mid[even], labels = even, cex.axis = 0.7, tick = FALSE, line = 0.2)
  axis(1, at = OFFSET[-1], labels = FALSE, tcl = -0.25)

  # label every significant region with its first gene; same collision avoidance as 02
  top <- d[sig == TRUE][order(p_region)]
  top[, gene := sub(";.*$", "", genes)]
  top <- top[!is.na(gene) & gene != ""]
  placed <- list(); xr <- diff(par("usr")[1:2])
  for (i in seq_len(nrow(top))) {
    lab <- top$gene[i]
    w <- strwidth(lab, cex = 0.62); h <- strheight(lab, cex = 0.62) * 1.4
    lx <- min(max(top$x[i], par("usr")[1] + w / 2 + 0.003 * xr), par("usr")[2] - w / 2 - 0.003 * xr)
    ly <- top$y[i] + 0.04 * diff(ylim)
    repeat {
      clash <- any(abs(ly - c(thr_bonf, thr_fdr)) < h, na.rm = TRUE)   # keep labels off the threshold lines
      for (p in placed) if (abs(lx - p$x) < (w + p$w) / 2 + 0.004 * xr && abs(ly - p$y) < h) { clash <- TRUE; break }
      if (!clash) break
      ly <- ly + h
    }
    placed[[length(placed) + 1]] <- list(x = lx, y = ly, w = w)
    segments(top$x[i], top$y[i], lx, ly - h * 0.45, col = "grey50", lwd = 0.5)
    text(lx, ly, lab, cex = 0.62, font = 3, adj = c(0.5, 0.5))
  }
  legend("topleft", inset = c(0.01, 0.02), bty = "n", cex = 0.72, pt.cex = c(1, 1, NA, NA, 1),
         pch = c(16, 16, NA, NA, 15), lty = c(NA, NA, 2, 3, NA), lwd = c(NA, NA, 1.2, 1.2, NA),
         col = c("firebrick", alpha("grey35", 0.35), "firebrick", "grey25", alpha("goldenrod1", 0.4)),
         legend = c(sprintf("%s (BH q < 0.05 over all tests)", dmr_label), "candidate region, not significant",
                    sprintf("Bonferroni p = 0.05 (%s tests)", format(d$number.tests[1], big.mark = ",")),
                    if (is.na(thr_fdr)) "BH q = 0.05 (no region passes)" else sprintf("BH q = 0.05 (region p = %.2g)", 10^-thr_fdr),
                    "extended MHC (chr6:28.5-33.4 Mb)"))
  # one row at the top centre: clear of the threshold lines wherever they fall
  legend("top", inset = c(0, 0.02), horiz = TRUE, bty = "n", cex = 0.66, pch = 16, col = "grey35",
         pt.cex = c(0.35 + 0.16 * log2(2), 0.35 + 0.16 * log2(5), 0.35 + 0.16 * log2(10)),
         legend = c("2 CpGs", "5 CpGs", "10 CpGs"), title = "region size")
  dev.off()
  invisible(d)
}

for (sx in c("female", "male")) dmrff_manhattan(sx)
dmrff_manhattan("combined")
dmrff_manhattan("interaction_noSV", "sex x group interaction region")
logmsg("done")
