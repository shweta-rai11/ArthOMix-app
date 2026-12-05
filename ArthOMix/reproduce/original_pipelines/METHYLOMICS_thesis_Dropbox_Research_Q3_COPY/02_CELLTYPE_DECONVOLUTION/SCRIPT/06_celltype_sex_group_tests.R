#!/usr/bin/env Rscript
# 06_celltype_sex_group_tests.R — cell-type fractions by sex x disease group
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. load the per-sample fractions ---------------------------------------
d <- fread(file.path(DIR$tab, "celltype_fractions.csv"))
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
stopifnot(all(celltypes %in% names(d)),
          setequal(d$group, c("Control", "RA")), setequal(d$sex, c("F", "M")))
d[, group := factor(group, levels = c("Control", "RA"))]
d[, sex   := factor(sex,   levels = c("F", "M"))]
log(sprintf("%d samples: %s", nrow(d),
            paste(d[, .N, by = .(sex, group)][order(sex, group), sprintf("%s-%s n=%d", sex, group, N)],
                  collapse = ", ")))

## ---- 2. means and tests, one row per cell type ------------------------------
wilcox_p <- function(x, g) wilcox.test(x ~ g)$p.value
res <- rbindlist(lapply(celltypes, function(k) {
  mu <- function(s, g) d[sex == s & group == g, mean(get(k))]
  fit <- lm(d[[k]] ~ group * sex, data = d)
  data.table(
    cell              = k,
    mean_F_Control    = mu("F", "Control"), mean_F_RA = mu("F", "RA"),
    mean_M_Control    = mu("M", "Control"), mean_M_RA = mu("M", "RA"),
    shift_F           = mu("F", "RA") - mu("F", "Control"),
    shift_M           = mu("M", "RA") - mu("M", "Control"),
    p_RAvsControl_F   = d[sex == "F", wilcox_p(get(k), group)],
    p_RAvsControl_M   = d[sex == "M", wilcox_p(get(k), group)],
    p_FvsM_Control    = d[group == "Control", wilcox_p(get(k), sex)],
    p_FvsM_RA         = d[group == "RA",      wilcox_p(get(k), sex)],
    interaction_coef  = unname(coef(fit)["groupRA:sexM"]),
    p_interaction     = summary(fit)$coefficients["groupRA:sexM", "Pr(>|t|)"]
  )
}))

# BH within each family of tests, matching how the text reports them
fdr_sex <- p.adjust(c(res$p_FvsM_Control, res$p_FvsM_RA), method = "BH")
res[, fdr_FvsM_Control := fdr_sex[seq_len(.N)]]
res[, fdr_FvsM_RA      := fdr_sex[.N + seq_len(.N)]]
res[, fdr_interaction  := p.adjust(p_interaction, method = "BH")]

## ---- 3. figure: RA vs Control within each sex, one panel per cell type ------
ct_label <- c(B = "B cells", NK = "NK cells", CD4T = "CD4+ T cells", CD8T = "CD8+ T cells",
              Mono = "Monocytes", Neutro = "Neutrophils", Eosino = "Eosinophils")
# significance marks over each pair; exact p-values are in the results table
p_stars <- function(p) if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
grp4  <- factor(paste(d$sex, d$group), levels = c("F Control", "F RA", "M Control", "M RA"))
at    <- c(1, 2, 3.6, 4.6)

DIR$fig <- file.path(STAGE_DIR, "FIGURE")
png(file.path(DIR$fig, "celltype_fractions.png"), FIG$w, FIG$h, res = FIG$res)
par(mfrow = c(3, 3), mar = c(4.5, 4.2, 1, 1), mgp = c(2.6, .7, 0))
for (k in celltypes) {
  x  <- d[[k]]
  yr <- range(x)
  boxplot(x ~ grp4, at = at, xlim = c(.4, 5.2), ylim = c(yr[1], yr[2] + .22 * diff(yr)),
          col = c("steelblue", "firebrick"), border = "grey25", boxwex = .62, medlwd = 2,
          outpch = 16, outcex = .45, outcol = adjustcolor("grey25", .5),
          xaxt = "n", xlab = "", ylab = sprintf("%s (fraction)", ct_label[[k]]), las = 1, cex.axis = .8)
  axis(1, at = at, labels = rep(c("Control", "RA"), 2), tick = FALSE, line = -.6, cex.axis = .8)
  mtext(c("Female", "Male"), side = 1, line = 2.1, at = c(1.5, 4.1), cex = .75, font = 2)
  # bracket + p-value over each within-sex pair
  yb <- yr[2] + .07 * diff(yr); tk <- .025 * diff(yr)
  for (s in c("F", "M")) {
    xs <- if (s == "F") at[1:2] else at[3:4]
    segments(c(xs[1], xs[1], xs[2]), c(yb, yb - tk, yb - tk), c(xs[2], xs[1], xs[2]), yb, col = "grey25")
    mark <- p_stars(res[cell == k][[paste0("p_RAvsControl_", s)]])
    text(mean(xs), yb + (if (mark == "ns") .06 else .035) * diff(yr), mark,
         cex = if (mark == "ns") .9 else 1.3)
  }
}
plot.new()
legend("center", c("Control", "RA"), fill = c("steelblue", "firebrick"), border = "grey25",
       bty = "n", cex = 1.2)
dev.off()

## ---- 4. save ----------------------------------------------------------------
out <- file.path(DIR$tab, "celltype_sex_group_tests.csv")
fwrite(res, out)
log(sprintf("smallest sex x disease interaction p = %.3f (%s); %d of %d at FDR < 0.05",
            min(res$p_interaction), res[which.min(p_interaction), cell],
            sum(res$fdr_interaction < 0.05), nrow(res)))
log(sprintf("DONE. wrote %s", out))
