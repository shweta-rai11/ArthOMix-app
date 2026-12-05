#!/usr/bin/env Rscript
# 05_qq_before_after_sva.R — one QQ figure per sex, showing the association
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

DIR_NOSVA <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE")
STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. load ----------------------------------------------------------------------
cols <- c("cpg", "t", "p_raw", "p_bacon", "fdr_bacon")
rd   <- function(dir, f) { logmsg("loading", f); fread(file.path(dir, f), select = cols) }
sva_meta <- readRDS(F$dmp_sva_rds)
res <- list(
  female      = list(nosva = rd(DIR_NOSVA, "dmp_female_full.csv"), sva = rd(DIR$tab, "dmp_female_full.csv"), n_sv = sva_meta$n_sv_female),
  male        = list(nosva = rd(DIR_NOSVA, "dmp_male_full.csv"),   sva = rd(DIR$tab, "dmp_male_full.csv"),   n_sv = sva_meta$n_sv_male),
  interaction = list(nosva = rd(DIR_NOSVA, "interaction_dmp_full.csv"))
)
rm(sva_meta); gc()

## ---- 2. calibration statistics (all five models of Table 3.4) ----------------------
gc_lambda <- function(p) median(qchisq(p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)

bacon_params <- function(tt) {
  far <- abs(tt$t) > 3
  z   <- sign(tt$t[far]) * -qnorm(tt$p_bacon[far] / 2)
  cf  <- coef(lm(z ~ tt$t[far]))
  infl <- unname(1 / cf[2]); bias <- unname(-cf[1] * infl)
  stopifnot(max(abs(2 * pnorm(-abs(tt$t - bias) / infl) - tt$p_bacon)) < 1e-8)
  c(bias = bias, inflation = infl)
}
stat_row <- function(tt, model, n_sv) {
  bonf <- 0.05 / nrow(tt); bp <- bacon_params(tt)
  data.table(model = model, n_sv = n_sv, n_cpg = nrow(tt),
             bacon_bias = bp[["bias"]], bacon_inflation = bp[["inflation"]],
             lambda_raw = gc_lambda(tt$p_raw), lambda_bacon = gc_lambda(tt$p_bacon),
             n_bonf_raw = sum(tt$p_raw < bonf), n_bonf_bacon = sum(tt$p_bacon < bonf),
             n_fdr_raw = sum(p.adjust(tt$p_raw, "BH") < 0.05), n_fdr_bacon = sum(tt$fdr_bacon < 0.05),
             min_fdr_bacon = min(tt$fdr_bacon),
             prop_p05_raw = mean(tt$p_raw < 0.05), prop_p05_bacon = mean(tt$p_bacon < 0.05))
}
stats <- rbind(
  stat_row(res$female$nosva,      "female_nosva",      0L),
  stat_row(res$male$nosva,        "male_nosva",        0L),
  stat_row(res$interaction$nosva, "interaction_nosva", 0L),
  stat_row(res$female$sva,        "female_sva",        res$female$n_sv),
  stat_row(res$male$sva,          "male_sva",          res$male$n_sv)
)
print(stats)
fwrite(stats, file.path(DIR$tab, "qq_calibration_stats.csv"))

## ---- 3. figures ---------------------------------------------------------------------
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
COL_PT <- "#2a78d6"; COL_SIG <- "#eb6834"   # validated pair (CVD-safe on a light surface)

n_cpg <- unique(stats$n_cpg); stopifnot(length(n_cpg) == 1)
keep  <- unique(c(1:5000, round(10^seq(log10(5000), log10(n_cpg), length.out = 3000))))
expct <- -log10(ppoints(n_cpg))[keep]
ci_lo <- -log10(qbeta(0.975, keep, n_cpg - keep + 1))
ci_hi <- -log10(qbeta(0.025, keep, n_cpg - keep + 1))
bonf_y <- -log10(0.05 / n_cpg)
XLIM <- c(0, 6.2); stopifnot(max(expct) < XLIM[2])

panel <- function(tt, pcol, hl, ylim, letter, header, lambda, left) {
  ord <- order(tt[[pcol]])[keep]
  obs <- -log10(tt[[pcol]][ord])
  sig <- hl[ord]
  stopifnot(sum(sig) == sum(hl))   # thinning never drops a highlighted CpG
  plot(NA, xlim = XLIM, ylim = ylim, xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  abline(h = pretty(ylim), v = 0:6, col = GRID, lwd = .6)
  polygon(c(expct, rev(expct)), c(ci_lo, rev(ci_hi)), col = alpha(INK2, .22), border = NA)
  abline(h = bonf_y, lty = 2, col = INK2, lwd = 1)
  points(expct, obs, pch = 16, cex = .5, col = alpha(COL_PT, .65))
  segments(0, 0, min(XLIM[2], ylim[2]), min(XLIM[2], ylim[2]), col = INK, lwd = 1.2)
  points(expct[sig], obs[sig], pch = 21, cex = 1.15, bg = COL_SIG, col = "white", lwd = .6)
  axis(1, at = 0:6, col = INK2, col.axis = INK2, tcl = -.3)
  axis(2, at = pretty(ylim), labels = if (left) pretty(ylim) else FALSE, col = INK2, col.axis = INK2, tcl = -.3, las = 1)
  box(bty = "l", col = INK2)
  mtext(letter, side = 3, adj = 0, line = .5, font = 2, cex = 1.25, col = INK)
  mtext(header, side = 3, line = .55, cex = 1, col = INK)
  usr <- par("usr")
  text(usr[1] + diff(usr[1:2]) * .05, usr[4] - diff(usr[3:4]) * .045,
       bquote("Genomic inflation factor" ~ lambda == .(sprintf("%.2f", lambda))), adj = c(0, .5), cex = 1.2, col = INK)
  any(sig)
}

top_all <- max(sapply(res[c("female", "male")], function(r) -log10(min(r$nosva$p_raw, r$sva$p_raw))),
               -log10(min(res$interaction$nosva$p_raw, res$interaction$nosva$p_bacon)), bonf_y)
YLIM    <- c(0, ceiling(top_all * 1.18))   # shared by every panel of all three figures

# pa / pb: list(tt, pcol, hl, header, lambda) for panels A and B
qq_pair <- function(pa, pb, path) {
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mfrow = c(1, 2), oma = c(3.2, 4.4, 3.2, .6), mar = c(1.6, 1.4, 2.4, 1.4), mgp = c(2, .6, 0), bg = "white")
  h0 <- panel(pa$tt, pa$pcol, pa$hl, YLIM, "A", pa$header, pa$lambda, left = TRUE)
  mtext(expression("Observed " * -log[10](italic(p))), side = 2, line = 2.8, cex = 1.05, col = INK)
  h1 <- panel(pb$tt, pb$pcol, pb$hl, YLIM, "B", pb$header, pb$lambda, left = FALSE)
  mtext(expression("Expected " * -log[10](italic(p)) * " under the null hypothesis"), side = 1, outer = TRUE, line = 1.9, cex = 1.05, col = INK)

  lg <- data.table(lab = c("CpG", "CpG at FDR < 0.05", "Null expectation", "95% null interval", "Bonferroni threshold"),
                   pch = c(16, 21, NA, 15, NA), ptcex = c(1.1, 1.4, NA, 2.2, NA),
                   col = c(COL_PT, "white", INK, alpha(INK2, .3), INK2), bg = c(NA, COL_SIG, NA, NA, NA),
                   lty = c(NA, NA, 1, NA, 2), lwd = c(NA, NA, 1.2, NA, 1))
  if (!(h0 || h1)) lg <- lg[lab != "CpG at FDR < 0.05"]   # no such CpG in either panel
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, .4, 0), new = TRUE)
  plot.new()
  legend("top", horiz = TRUE, bty = "n", cex = .95, text.col = INK, x.intersp = .8, seg.len = 1.5, text.width = NA,
         legend = paste0(lg$lab, "      "), pch = lg$pch, pt.cex = lg$ptcex, col = lg$col, pt.bg = lg$bg, lty = lg$lty, lwd = lg$lwd)
  dev.off()
  logmsg(sprintf("lambda A %.2f | B %.2f | highlighted A %d | B %d | %s", pa$lambda, pb$lambda, sum(pa$hl), sum(pb$hl), path))
}

for (tag in c("female", "male")) {
  r <- res[[tag]]
  qq_pair(list(tt = r$nosva, pcol = "p_raw", hl = r$nosva$fdr_bacon < 0.05, header = "Without surrogate variables",
               lambda = stats[model == paste0(tag, "_nosva"), lambda_raw]),
          list(tt = r$sva,   pcol = "p_raw", hl = r$sva$fdr_bacon < 0.05,   header = sprintf("With %d surrogate variables", r$n_sv),
               lambda = stats[model == paste0(tag, "_sva"), lambda_raw]),
          file.path(DIR$fig, sprintf("qq_before_after_sva_%s.png", tag)))
}

ti <- res$interaction$nosva; si <- stats[model == "interaction_nosva"]
qq_pair(list(tt = ti, pcol = "p_raw",   hl = p.adjust(ti$p_raw, "BH") < 0.05, header = "Uncorrected p-values",     lambda = si$lambda_raw),
        list(tt = ti, pcol = "p_bacon", hl = ti$fdr_bacon < 0.05,             header = "bacon-corrected p-values", lambda = si$lambda_bacon),
        file.path(DIR$fig, "qq_interaction_bacon.png"))
logmsg("DONE")
