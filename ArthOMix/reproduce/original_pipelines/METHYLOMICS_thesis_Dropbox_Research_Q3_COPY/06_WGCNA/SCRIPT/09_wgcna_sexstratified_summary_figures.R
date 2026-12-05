#!/usr/bin/env Rscript
# 09_wgcna_sexstratified_summary_figures.R — summary figures of the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
SEXLAB <- c(female = "Female (n = 345)", male = "Male (n = 138)")
save_fig <- function(g, name, w = 10, h = 5) {
  ggsave(file.path(DIR$fig, name), g, width = w, height = h, dpi = FIG$res, bg = "white"); log("wrote", name)
}
## WGCNA colour names are valid R colours except the label "grey" kept for unassigned CpGs
modcol <- function(m) ifelse(m %in% colours(), m, "grey50")

## ---- 1. soft threshold --------------------------------------------------------
lg <- sort(list.files(DIR$log, pattern = "06_01_wgcna.*\\.log$", full.names = TRUE), decreasing = TRUE)[1]
ln <- readLines(lg)
hd <- grep("Power SFT.R.sq", ln)
stopifnot(length(hd) == 2)
sft <- rbindlist(lapply(1:2, function(i) {
  rows <- ln[(hd[i] + 1):(hd[i] + 15)]
  d <- fread(text = rows, header = FALSE)[, .(power = V2, fit = V3, slope = V4, mean_k = V6)]
  d[, sex := c("female", "male")[i]]
}))
sft[, signed_fit := -sign(slope) * fit]
fwrite(sft, file.path(DIR$tab, "softthreshold_fit_by_sex.csv"))
long <- melt(sft, id.vars = c("sex", "power"), measure.vars = c("signed_fit", "mean_k"))
long[, variable := factor(variable, c("signed_fit", "mean_k"), c("Scale-free fit, signed R^2", "Mean connectivity"))]
hl <- data.table(variable = factor("Scale-free fit, signed R^2", levels(long$variable)), y = 0.85)
g <- ggplot(long, aes(power, value)) + geom_line(colour = "grey60") + geom_point(size = 1.8) +
  geom_hline(data = hl, aes(yintercept = y), linetype = "dashed", colour = "firebrick") +
  facet_grid(variable ~ sex, scales = "free_y", labeller = labeller(sex = SEXLAB)) +
  labs(x = "Soft-thresholding power", y = NULL) + theme_bw(base_size = 11)
save_fig(g, "fig_wgcna_sexstrat_soft_threshold.png", 9, 6)

## ---- 2. RA association without / with surrogate variables ----------------------
ms <- fread(file.path(DIR$tab, "wgcna_module_summary_by_sex.csv"))[module != "grey"]
ms[, lab := sprintf("%s (%s)", module, format(n_cpgs, big.mark = ",", trim = TRUE))]
ms <- ms[order(sex, abs(cor_RA))]; ms[, lab := factor(lab, unique(lab))]   # strongest unadjusted r at the top of each panel
ms[, sig_adj := fdr_RA_adjSV < 0.05]
g <- ggplot(ms) +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_segment(aes(x = t_RA, xend = t_RA_adjSV, y = lab, yend = lab), colour = "grey55") +
  geom_point(aes(t_RA, lab, shape = "unadjusted"), size = 2.6, colour = "grey35") +
  geom_point(aes(t_RA_adjSV, lab, shape = "SV-adjusted", colour = sig_adj), size = 2.8) +
  scale_shape_manual(values = c(unadjusted = 1, `SV-adjusted` = 16), name = NULL) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "steelblue4"),
                      labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "not significant"), name = "SV-adjusted") +
  facet_wrap(~sex, scales = "free_y", labeller = labeller(sex = SEXLAB)) +
  labs(x = "t-statistic of RA status on the module eigengene", y = NULL) + theme_bw(base_size = 11)
save_fig(g, "fig_wgcna_sexstrat_sv_sensitivity.png", 10, 4.6)

## ---- 3. cross-sex preservation ------------------------------------------------
pr <- fread(file.path(DIR$tab, "wgcna_module_preservation_cross_sex.csv"))[!module %in% c("grey", "gold")]
pr[, panel := sprintf("%s modules tested in the %s network", reference, test)]
g <- ggplot(pr, aes(moduleSize, Zsummary)) +
  geom_hline(yintercept = 2, linetype = "dashed", colour = "steelblue4") +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "firebrick") +
  geom_point(aes(fill = modcol(module)), shape = 21, size = 3.4) + scale_fill_identity() +
  ggrepel::geom_text_repel(aes(label = module), size = 3, seed = 1) +
  scale_x_log10() + facet_wrap(~panel) +
  labs(x = "CpGs tested (log scale)", y = "Preservation Zsummary") + theme_bw(base_size = 11)
save_fig(g, "fig_wgcna_sexstrat_preservation.png", 10, 4.8)

## ---- 4. module membership against RA correlation --------------------------------
k <- fread(file.path(DIR$tab, "wgcna_kme_gs_all_cpgs.csv"))
keep <- data.table(sex = c("female", "female", "female", "male", "male"),
                   module = c("blue", "brown", "yellow", "darkgrey", "blue"))
kk <- merge(k, keep, by = c("sex", "module"))
kk[, panel := factor(sprintf("%s %s", sex, module), sprintf("%s %s", keep$sex, keep$module))]
rr <- kk[, .(lab = sprintf("r = %.2f\n%s hubs", cor(kME_own, abs(GS_RA)), format(sum(is_hub), big.mark = ","))), by = panel]
g <- ggplot(kk, aes(kME_own, GS_RA)) +
  geom_point(aes(colour = is_hub), alpha = 0.35, size = 0.6) +
  geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = 0.8, linetype = "dashed", colour = "grey40") +
  geom_text(data = rr, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.2, size = 3.1) +
  scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "firebrick"), labels = c("other CpG", "hub"), name = NULL) +
  facet_wrap(~panel, nrow = 1) + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = "Module membership (kME)", y = "Correlation of CpG with RA status") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
save_fig(g, "fig_wgcna_sexstrat_kme_vs_gs.png", 12, 4.4)

## ---- 5. share of module CpGs inside a nominally seeded region -------------------
rs <- fread(file.path(DIR$tab, "wgcna_module_summary_by_sex.csv"))
rs[, lab := sprintf("%s (%s)", ifelse(module == "grey", "unassigned", module), format(n_cpgs, big.mark = ",", trim = TRUE))]
rs <- rs[order(sex, pct_in_region)]; rs[, lab := factor(lab, unique(lab))]
bg <- rs[, .(bg = 100 * sum(n_in_region) / sum(n_cpgs)), by = sex]
g <- ggplot(rs, aes(pct_in_region, lab)) +
  geom_col(aes(fill = modcol(module)), colour = "grey30", linewidth = 0.2) + scale_fill_identity() +
  geom_vline(data = bg, aes(xintercept = bg), linetype = "dashed") +
  geom_text(aes(label = n_in_region), hjust = -0.2, size = 3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  facet_wrap(~sex, scales = "free_y", labeller = labeller(sex = SEXLAB)) +
  labs(x = "Module CpGs inside a nominally seeded region (%)", y = NULL) + theme_bw(base_size = 11)
save_fig(g, "fig_wgcna_sexstrat_region_share.png", 10, 4.6)
