# 04_dmp_manhattan_figures.R -- redraw the per-CpG Manhattan plots of the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

HG19 <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
          159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
          115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
          59128983, 63025520, 48129895, 51304566)
OFFSET <- c(0, cumsum(as.numeric(HG19)))[1:22]
MHC <- c(28477797, 33448354)
SUGG <- 1e-4

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
anno <- data.table(cpg = rownames(pf), chr_num = suppressWarnings(as.integer(as.character(pf$CHR))),
                   pos = as.integer(pf$MAPINFO), gene = as.character(pf$gene))
anno[is.na(gene), gene := ""]
anno[, gene := sub(";.*$", "", gene)]          # first listed symbol only
anno <- anno[!is.na(chr_num) & chr_num >= 1 & chr_num <= 22 & !is.na(pos)]

dmp_manhattan <- function(sex, n_label_sugg = 10) {
  tt <- fread(file.path(DIR$tab, sprintf("dmp_%s_full.csv", sex)))
  d <- merge(tt, anno, by = "cpg")
  d[, `:=`(x = OFFSET[chr_num] + pos, y = -log10(p_bacon), sig = fdr_bacon < 0.05, sugg = p_bacon < SUGG)]
  setorder(d, x)
  n_sig <- sum(d$sig); thr_fdr <- if (n_sig > 0) -log10(max(d[sig == TRUE, p_bacon])) else NA
  log(sprintf("%s: %d CpGs plotted | FDR<0.05: %d%s | suggestive p_bacon<1e-4: %d", sex, nrow(d), n_sig,
              if (n_sig > 0) sprintf(" (bacon p <= %.3g)", 10^-thr_fdr) else "", sum(d$sugg)))

  base_col <- ifelse(d$chr_num %% 2 == 1, "grey35", "steelblue4")
  d[, col := ifelse(sig, "firebrick", ifelse(sugg, base_col, alpha(base_col, 0.35)))]
  d[, cex := ifelse(sig, 1.1, ifelse(sugg, 0.55, 0.25))]
  ylim <- c(0, max(d$y, -log10(SUGG)) * 1.42)   # headroom for labels + top-right legend

  png(file.path(DIR$fig, sprintf("manhattan_%s.png", sex)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4.2, 4.4, 1.2, 4.4) + 0.1, mgp = c(2.6, 0.7, 0))   # right margin = left margin: the plot frame sits centred on the canvas
  plot(NA, xlim = c(0, sum(as.numeric(HG19))), ylim = ylim, xaxs = "i", yaxs = "i", xaxt = "n",
       xlab = "Chromosome (hg19, autosomes)", ylab = expression(-log[10] ~ "(bacon-corrected" ~ italic(p) ~ ")"))
  rect(OFFSET[6] + MHC[1], 0, OFFSET[6] + MHC[2], ylim[2], col = alpha("goldenrod1", 0.18), border = NA)
  text(OFFSET[6] + mean(MHC), ylim[2] * 0.97, "extended MHC", cex = 0.7, col = "goldenrod4", adj = c(0.5, 1))
  abline(v = OFFSET[-1], col = alpha("grey70", 0.6), lwd = 0.4)
  # draw the dense null cloud first, then suggestive, then significant on top
  setorder(d, sig, sugg)
  points(d$x, d$y, pch = 16, cex = d$cex, col = d$col)
  abline(h = -log10(SUGG), lty = 2, col = "darkorange", lwd = 1.2)
  if (n_sig > 0) abline(h = thr_fdr, lty = 2, col = "firebrick", lwd = 1.2)
  mid <- OFFSET + HG19 / 2; odd <- seq(1, 22, 2); even <- seq(2, 22, 2)
  axis(1, at = mid[odd],  labels = odd,  cex.axis = 0.7, tick = FALSE, line = -0.6)
  axis(1, at = mid[even], labels = even, cex.axis = 0.7, tick = FALSE, line = 0.2)
  axis(1, at = OFFSET[-1], labels = FALSE, tcl = -0.25)

  lab <- if (n_sig > 0) d[sig == TRUE][order(p_bacon)] else d[sugg == TRUE][order(p_bacon)][1:min(n_label_sugg, .N)]
  lab[, txt := ifelse(gene == "", cpg, paste0(gene, "\n", cpg))]
  placed <- list(); xr <- diff(par("usr")[1:2])
  for (i in seq_len(nrow(lab))) {
    w <- strwidth(lab$txt[i], cex = 0.6); h <- strheight("Xg\nXg", cex = 0.6) * 1.25
    lx <- min(max(lab$x[i], par("usr")[1] + w / 2 + 0.003 * xr), par("usr")[2] - w / 2 - 0.003 * xr)
    ly <- lab$y[i] + 0.07 * diff(ylim)
    repeat {
      clash <- FALSE
      for (p in placed) if (abs(lx - p$x) < (w + p$w) / 2 + 0.004 * xr && abs(ly - p$y) < h) { clash <- TRUE; break }
      if (!clash) break
      ly <- ly + h * 0.55
    }
    ly <- min(ly, ylim[2] * 0.80)
    placed[[length(placed) + 1]] <- list(x = lx, y = ly, w = w)
    segments(lab$x[i], lab$y[i], lx, ly - h * 0.5, col = "grey50", lwd = 0.5)
    text(lx, ly, lab$txt[i], cex = 0.6, adj = c(0.5, 0.5))
  }
  log(sprintf("%s labelled: %s", sex, paste(ifelse(lab$gene == "", lab$cpg, paste0(lab$gene, "/", lab$cpg)), collapse = ", ")))

  leg_txt <- c(if (n_sig > 0) sprintf("BH-FDR < 0.05 on bacon p (n = %d; bacon p <= %.2g)", n_sig, 10^-thr_fdr) else "no CpG reaches BH-FDR < 0.05",
               sprintf("suggestive, bacon p < 1e-4 (n = %d)", sum(d$sugg)), "other CpGs", "extended MHC (chr6:28.5-33.4 Mb)")
  legend("topright", inset = c(0.01, 0.02), bty = "n", cex = 0.72,
         pch = c(16, 16, 16, 15), pt.cex = c(1.1, 0.7, 0.5, 1),
         col = c(if (n_sig > 0) "firebrick" else "white", "grey35", alpha("grey35", 0.35), alpha("goldenrod1", 0.4)),
         legend = leg_txt)
  legend("topright", inset = c(0.01, 0.15), bty = "n", cex = 0.66, lty = 2, lwd = 1.2,
         col = c("firebrick", "darkorange")[c(n_sig > 0, TRUE)],
         legend = c("FDR = 0.05 cut-off", "p = 1e-4 (suggestive)")[c(n_sig > 0, TRUE)])
  dev.off()
  invisible(d)
}
for (sx in c("female", "male")) dmp_manhattan(sx)
log("done")
