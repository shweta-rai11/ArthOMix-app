#!/usr/bin/env Rscript
# 17_MOFA_37genes_composite.R -- Figure_MOFA_37genes_composite.png
# Rebuilds analysis 17 (MOFA+ on the 37-gene panel, 4 model configurations:
# pooled multi-group, pooled single-group, sex-stratified female, sex-
# stratified male) in house style.
#   A) variance-explained (R2) heatmap, factor x view, faceted over the 5
#      model x group cells (Table72)
#   B) factor-response association: estimate per factor, faceted by model
#      (Table73) -- clean null, annotated directly: 0/38 factor-tests
#      survive BH-FDR<0.10 anywhere (min FDR across all models = 0.35)
#   C) top-loading features for the factor most associated with response in
#      each sex-stratified model (Table74) -- gives the "weights" half of
#      the original Figure22 without duplicating panel B's content
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/27_MOFA_on_susceptibility_panel/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/27_MOFA_on_susceptibility_panel"
TAB  <- file.path(LIVE, "tables", "script_output")

model_lab <- function(model, group) {
  fifelse(model == "A_pooled_multigroup", sprintf("A: pooled, %s group", group),
  fifelse(model == "B_pooled_singlegroup", "B: pooled (no groups)",
  fifelse(model == "C_stratified_female", "C: female-stratified",
  fifelse(model == "C_stratified_male", "D: male-stratified", paste(model, group)))))
}

## -----------------------------------------------------------------------
## Panel A -- variance-explained heatmap, factor x view, per model cell
## -----------------------------------------------------------------------
ve <- fread(file.path(TAB, "Table72_mofa_variance_explained.csv"))
ve[, cell := model_lab(model, group)]
ve[, cell := factor(cell, levels = c("A: pooled, female group", "A: pooled, male group",
                                       "B: pooled (no groups)", "C: female-stratified", "D: male-stratified"))]
ve[, factor := factor(factor, levels = paste0("Factor", 1:10))]
panel_A <- ggplot(ve, aes(factor, view, fill = r2)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", r2)), size = TXT * 0.68, colour = "grey10") +
  facet_wrap(vars(cell), ncol = 1) +
  scale_fill_gradient(low = "white", high = "#2166AC", name = expression(R^2~"(%)")) +
  labs(x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = BASE - 2.3), panel.grid = element_blank(),
        strip.text = element_text(hjust = 0), legend.key.height = unit(11, "pt"), legend.key.width = unit(11, "pt"))

## -----------------------------------------------------------------------
## Panel B -- factor-response association, per model (clean null)
## -----------------------------------------------------------------------
fr <- fread(file.path(TAB, "Table73_mofa_factor_response_association.csv"))
model_lv <- c("A_pooled_multigroup", "B_pooled_singlegroup", "C_stratified_female", "C_stratified_male")
model_labs <- c("A: pooled\n(sex groups)", "B: pooled\n(no groups)", "C: female-\nstratified", "D: male-\nstratified")
fr[, cellm := factor(model, levels = model_lv, labels = model_labs)]
fr[, fnum := as.integer(sub("Factor", "", factor))]
fr[, sig := fdr < 0.1]
n_test <- nrow(fr); n_sig <- sum(fr$sig)
panel_B <- ggplot(fr, aes(factor(fnum), estimate, fill = sig)) +
  geom_col(colour = "black", linewidth = 0.2, width = 0.7, na.rm = TRUE) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_wrap(vars(cellm), nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
  labs(x = "Factor", y = "Response association (estimate)",
       caption = sprintf("%d/%d factor-tests survive BH-FDR<0.10 across all 4 model configurations (min FDR=%.2f)", n_sig, n_test, min(fr$fdr, na.rm = TRUE))) +
  th + theme(plot.caption = element_text(size = BASE - 3, colour = INK, hjust = 0), strip.text = element_text(size = BASE - 2.3))

## -----------------------------------------------------------------------
## Panel C -- top-loading features, most response-associated factor per
## sex-stratified model (female: Factor1; male: Factor4, per Table74)
## -----------------------------------------------------------------------
tl <- fread(file.path(TAB, "Table74_mofa_top_loading_features.csv"))
tl1 <- tl[model %in% c("C_stratified_female", "C_stratified_male")]
tl1[, sex_lab := factor(paste0(ifelse(model == "C_stratified_female", "Female-stratified, ", "Male-stratified, "), factor),
                          levels = c(paste0("Female-stratified, ", tl1[model == "C_stratified_female"]$factor[1]),
                                     paste0("Male-stratified, ", tl1[model == "C_stratified_male"]$factor[1])))]
# top 8 by |weight| per model x view keeps the panel legible; label by the
# probe/feature id (unique) with its gene, since several CpGs map to one gene
tl1 <- tl1[order(sex_lab, view, -abs(weight)), .SD[1:8], by = .(sex_lab, view)]
tl1[, feat_lab := ifelse(feature == gene, feature, sprintf("%s (%s)", feature, gene))]
tl1[, row_id := paste(sex_lab, view, feat_lab)]
tl1[, row_id := factor(row_id, levels = rev(unique(row_id)))]
panel_C <- ggplot(tl1, aes(weight, row_id, fill = view)) +
  geom_col(colour = "black", linewidth = 0.25, width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  scale_y_discrete(labels = setNames(tl1$feat_lab, tl1$row_id)) +
  facet_wrap(vars(sex_lab), scales = "free_y") +
  scale_fill_manual(values = c(expression = "#B2182B", methylation = "#2166AC"), name = "View") +
  labs(x = "MOFA weight", y = NULL) + th +
  theme(legend.position = "bottom", legend.margin = margin(t = -6), axis.text.y = element_text(size = BASE - 2.2))

## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/27_MOFA_on_susceptibility_panel/figures", "Figure_A4.8__Figure_MOFA_37genes_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C), c("A", "B", "C"), design = "A\nB\nC",
                   heights = c(1.5, 0.9, 0.9), out_path = out_path)
cat("DONE\n")
