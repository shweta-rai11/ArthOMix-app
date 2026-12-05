# 02_dmr_manhattan_figures.R -- redraw the region-level (DMR) Manhattan plots
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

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

dmr_manhattan <- function(sex, n_label = 10) {
  d <- fread(file.path(DIR$tab, sprintf("dmr_%s_full.csv", sex)))
  d[, chr_num := suppressWarnings(as.integer(sub("^chr", "", as.character(seqnames))))]
  d <- d[!is.na(chr_num) & chr_num >= 1 & chr_num <= 22]
  d[, `:=`(x = OFFSET[chr_num] + (start + end) / 2, y = -log10(Stouffer), sig = dmr_fdr < 0.05)]
  thr <- -log10(max(d[sig == TRUE, Stouffer]))     # BH-FDR<0.05 expressed on the Stouffer scale
  log(sprintf("%s: %d regions, %d at region-level FDR<0.05; FDR<0.05 corresponds to Stouffer p <= %.3g",
              sex, nrow(d), sum(d$sig), 10^-thr))

  # alternating chromosome colours; significant regions solid, the rest faint
  base_col <- ifelse(d$chr_num %% 2 == 1, "grey35", "steelblue4")
  d[, col := ifelse(sig, base_col, alpha(base_col, 0.22))]
  d[, cex := pmin(0.35 + 0.16 * log2(pmax(no.cpgs, 1)), 1.4)]
  ylim <- c(0, max(d$y) * 1.18)

  png(file.path(DIR$fig, sprintf("dmr_manhattan_%s.png", sex)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4.2, 4.4, 1.2, 4.4) + 0.1, mgp = c(2.6, 0.7, 0))   # right margin = left margin: the plot frame sits centred on the canvas
  plot(NA, xlim = c(0, sum(as.numeric(HG19))), ylim = ylim, xaxs = "i", yaxs = "i",
       xlab = "Chromosome (hg19, autosomes)", xaxt = "n",
       ylab = expression(-log[10] ~ "(region Stouffer" ~ italic(p) ~ ")"))
  # extended MHC band
  rect(OFFSET[6] + MHC[1], 0, OFFSET[6] + MHC[2], ylim[2], col = alpha("goldenrod1", 0.18), border = NA)
  text(OFFSET[6] + mean(MHC), ylim[2] * 0.97, "extended MHC", cex = 0.7, col = "goldenrod4", adj = c(0.5, 1))
  # chromosome boundaries
  abline(v = OFFSET[-1], col = alpha("grey70", 0.6), lwd = 0.4)
  # non-significant first, significant on top
  setorder(d, sig, y)
  points(d$x, d$y, pch = 16, cex = d$cex, col = d$col)
  abline(h = thr, lty = 2, col = "firebrick", lwd = 1.2)
  # chromosome labels, staggered so the short chromosomes stay legible
  mid <- OFFSET + HG19 / 2
  odd <- seq(1, 22, 2); even <- seq(2, 22, 2)
  axis(1, at = mid[odd],  labels = odd,  cex.axis = 0.7, tick = FALSE, line = -0.6)
  axis(1, at = mid[even], labels = even, cex.axis = 0.7, tick = FALSE, line = 0.2)
  axis(1, at = OFFSET[-1], labels = FALSE, tcl = -0.25)
  # label the top regions with their first overlapping gene
  top <- d[sig == TRUE][order(Stouffer)]
  top[, gene := sub(",.*$", "", overlapping.genes)]
  top <- top[!is.na(gene) & gene != ""][1:min(n_label, .N)]
  # simple collision avoidance: move a label up until it clears the ones already placed
  placed <- list(); xr <- diff(par("usr")[1:2])
  for (i in seq_len(nrow(top))) {
    lab <- top$gene[i]
    w <- strwidth(lab, cex = 0.62); h <- strheight(lab, cex = 0.62) * 1.4
    # keep the label inside the plotting region (chr1 / chr22 regions otherwise clip)
    lx <- min(max(top$x[i], par("usr")[1] + w / 2 + 0.003 * xr), par("usr")[2] - w / 2 - 0.003 * xr)
    ly <- top$y[i] + 0.06 * diff(ylim)
    repeat {
      clash <- FALSE
      for (p in placed) if (abs(lx - p$x) < (w + p$w) / 2 + 0.004 * xr && abs(ly - p$y) < h) { clash <- TRUE; break }
      if (!clash) break
      ly <- ly + h
    }
    placed[[length(placed) + 1]] <- list(x = lx, y = ly, w = w)
    segments(top$x[i], top$y[i], lx, ly - h * 0.45, col = "grey50", lwd = 0.5)
    text(lx, ly, lab, cex = 0.62, font = 3, adj = c(0.5, 0.5))
  }
  legend("topleft", inset = c(0.01, 0.02), bty = "n", cex = 0.72, pt.cex = c(1, 1, NA, 1),
         pch = c(16, 16, NA, 15), lty = c(NA, NA, 2, NA), lwd = c(NA, NA, 1.2, NA),
         col = c("grey35", alpha("grey35", 0.22), "firebrick", alpha("goldenrod1", 0.4)),
         legend = c("region-level FDR < 0.05", "not significant",
                    sprintf("FDR = 0.05 cut-off (Stouffer p = %.3g)", 10^-thr),
                    "extended MHC (chr6:28.5-33.4 Mb)"))
  legend("topleft", inset = c(0.01, 0.15), bty = "n", cex = 0.66, pch = 16, col = "grey35",
         pt.cex = c(0.35 + 0.16 * log2(3), 0.35 + 0.16 * log2(10), 0.35 + 0.16 * log2(40)),
         legend = c("3 CpGs", "10 CpGs", "40 CpGs"), title = "region size")
  dev.off()
  invisible(d)
}

for (sx in c("female", "male")) dmr_manhattan(sx)
log("done")
