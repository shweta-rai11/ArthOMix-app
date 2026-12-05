#!/usr/bin/env Rscript
# 01_adalimumab_composite.R -- Figure_adalimumab_joint_multiomics_composite.png
# Rebuilds the existing cowplot Figure1_composite_adalimumab.jpg
# (ARCHIVE_SCRIPTS_AND_DATA/MULTIOMICS/analyses/01_female_male_adalimumab/scripts/99c_assemble_figure1.R)
# in the methylomics house style: pure-ggplot panels, patchwork layout, letter
# tags, magick trim+center onto a fixed canvas. Reads only already-computed
# result tables/RDS fits -- no new statistics.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/13_joint_models_adalimumab_by_sex/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE   <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/13_joint_models_adalimumab_by_sex"
ARCH   <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/13_joint_models_adalimumab_by_sex"
TAB    <- file.path(LIVE, "tables", "script_output")
COL_SEX <- c(female = "#8E4BA8", male = "#2E9D5B")

## -----------------------------------------------------------------------
## Panel A -- AUROC, all methods, both sexes
## -----------------------------------------------------------------------
auroc <- fread(file.path(TAB, "Table_AllMethods_AUROC_comparison_adalimumab.csv"))
auroc[, method := factor(method, levels = rev(unique(method)))]
panel_A <- ggplot(auroc, aes(x = auroc, y = method, colour = sex)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.5), size = 0.45, linewidth = 0.6) +
  scale_colour_manual(values = COL_SEX) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "AUROC (leave-one-out cross-validation)", y = NULL, colour = "Sex") + th +
  theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel B -- concordance-NMI heatmap, faceted by sex
## -----------------------------------------------------------------------
conc <- fread(file.path(TAB, "Table_SNFjoint_concordanceNMI_adalimumab.csv"))
conc[, `:=`(view_row = factor(view_row, levels = c("expression", "methylation", "fused")),
            view_col = factor(view_col, levels = c("expression", "methylation", "fused")),
            sex = factor(sex, levels = c("female", "male"), labels = c("Female", "Male")))]
panel_B <- ggplot(conc, aes(view_col, view_row, fill = nmi)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", nmi)), size = TXT * 0.85, colour = "white", fontface = "bold") +
  facet_wrap(vars(sex)) +
  scale_fill_gradient(low = "grey85", high = "grey10", limits = c(0, 1), guide = "none") +
  labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())

## -----------------------------------------------------------------------
## Panel C -- omics-comparison heatmap, female, methylation + fused
## -----------------------------------------------------------------------
snf_fit <- readRDS(file.path(ARCH, "saved_fits_and_logs", "SNFjoint_adalimumab_fit.rds"))
res_f <- snf_fit$female
ord <- order(res_f$cluster_tbl$snf_cluster)
ids <- sub("^BIO-20-", "", res_f$cluster_tbl$patient_id[ord], ignore.case = TRUE)
clamp_diag <- function(W) { diag(W) <- max(W[row(W) != col(W)]); W }
melt_W <- function(W, label) {
  Wc <- clamp_diag(W[ord, ord]); rownames(Wc) <- colnames(Wc) <- ids
  d <- as.data.table(as.table(Wc)); setnames(d, c("row", "col", "w")); d[, view := label]; d
}
Wlong <- rbindlist(list(melt_W(res_f$W_meth, "Methylation"), melt_W(res_f$W_fused, "Fused")))
Wlong[, `:=`(row = factor(row, levels = ids), col = factor(col, levels = rev(ids)),
             view = factor(view, levels = c("Methylation", "Fused")))]
Wlong[, w_scaled := (w - min(w)) / (max(w) - min(w)), by = view]   # each view's own 0-1 range, matching pheatmap's per-matrix scaling
panel_C <- ggplot(Wlong, aes(row, col, fill = w_scaled)) +
  geom_raster() + facet_wrap(vars(view)) +
  scale_fill_gradient(low = "white", high = "grey10", guide = "none") +
  labs(x = "Patient (ordered by SNF cluster)", y = NULL) + th +
  theme(axis.text.x = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())

## -----------------------------------------------------------------------
## Panel D -- DIABLO methylation loadings, both sexes, cg26365776 flagged
## -----------------------------------------------------------------------
panel30 <- fread(file.path(TAB, "Table30_diablo_panel_adalimumab_ANNOTATED_methylation.csv"))
panel30[, `:=`(sex = factor(sex, levels = c("female", "male"), labels = c("Female", "Male")),
               hit = cpg == "cg26365776", lab = sprintf("%s (%s)", cpg, gene_symbol))]
panel30 <- panel30[order(sex, loading)]
panel30[, lab := factor(lab, levels = unique(lab))]
panel_D <- ggplot(panel30, aes(loading, lab, fill = hit)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_wrap(vars(sex), scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
  labs(x = "DIABLO component-1 loading (methylation block)", y = NULL) + th +
  theme(axis.text.y = element_text(size = BASE - 3), strip.text = element_text(size = BASE - 1.9))

## -----------------------------------------------------------------------
## NOTE: an earlier revision added a fifth panel here (DIABLO component-1
## vs component-2 sample scores, the canonical mixOmics plotIndiv view).
## It has been deliberately removed: that panel is a full-cohort
## descriptive-only fit (Section 4.4.8), and plotting its training-fit
## class separation next to this analysis's real finding -- that every
## LOOCV AUROC in panel A is at chance -- risks exactly the training/test
## discrepancy the biomarker literature flags as a signature of
## overfitting, not evidence of a real signal. Publication figures for a
## null classifier result should not include a panel that visually
## contradicts the validated (held-out) performance metric.
## -----------------------------------------------------------------------
## Assemble: A full width / B / C / D, stacked, tags A-D
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/13_joint_models_adalimumab_by_sex/figures", "Figure_A4.1__Figure_adalimumab_joint_multiomics_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C, panel_D), c("A", "B", "C", "D"),
                   design = "A\nB\nC\nD", heights = c(1, 1.05, 1.05, 1.15), out_path = out_path)
cat("DONE\n")
