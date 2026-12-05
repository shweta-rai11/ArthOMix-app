#!/usr/bin/env Rscript
# 13_cross_omics_39_response_composite.R -- Figure_cross_omics_39_response_composite.png
# The project's strongest positive result: HLA-DMA methylation, sex-opposite
# association with response (female FWER=0.012, sex x response interaction
# FWER=0.005). Rebuilds Figure16a-d + Figure17 in house style; HLA-DMA is
# flagged (firebrick diamond / bold red label) wherever it appears.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/24_susceptibility_genes_vs_response/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/24_susceptibility_genes_vs_response"
TAB  <- file.path(LIVE, "tables", "script_output")
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B")

## -----------------------------------------------------------------------
## Panel A -- forest, methylation response effect for all 39 genes, by sex
## (ordered by sex x response interaction p; HLA-DMA flagged, firebrick diamond)
## -----------------------------------------------------------------------
meth <- fread(file.path(TAB, "Table52b_methylation_gene_score_response_39genes.csv"))
ord  <- meth[order(interaction_p), gene]
longA <- rbindlist(list(
  meth[, .(gene, sex = "Female", logFC = female_logFC, CI.L = female_CI.L, CI.R = female_CI.R)],
  meth[, .(gene, sex = "Male",   logFC = male_logFC,   CI.L = male_CI.L,   CI.R = male_CI.R)]
))
longA[, gene := factor(gene, levels = rev(ord))]
longA[, hit := gene == "HLA-DMA"]

panel_A <- ggplot(longA, aes(logFC, gene, colour = sex)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = CI.L, xmax = CI.R), position = position_dodge(width = 0.6), size = 0.4, linewidth = 0.55) +
  geom_point(data = longA[hit == TRUE], aes(group = sex), shape = 18, size = 3.4, colour = "firebrick", position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = COL_SEX, name = "Sex") +
  labs(x = "Methylation response effect (M-value)", y = NULL,
       title = "39-gene methylation forest, by sex\n(HLA-DMA flagged; ordered by interaction p)") +
  th + ttl_theme + theme(axis.text.y = element_text(size = BASE - 1), legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel B -- RA-risk-score AUROC (39-gene panel), by omic / gene-set / sex
## -----------------------------------------------------------------------
risk <- fread(file.path(TAB, "Table53b_RA_risk_score_vs_response.csv"))
risk[, `:=`(sex_lab = tools::toTitleCase(sex), lab = sprintf("%s\n%s", tools::toTitleCase(omic), set))]
risk[, lab := factor(lab, levels = rev(unique(lab[order(omic, set)])))]

panel_B <- ggplot(risk, aes(AUROC_lower_score_resp, lab, colour = sex_lab)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = AUROC_CI_L, xmax = AUROC_CI_R), position = position_dodge(width = 0.5), size = 0.4, linewidth = 0.6) +
  scale_colour_manual(values = COL_SEX, name = "Sex") +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "AUROC (RA risk score vs response)", y = NULL, title = "RA risk-score AUROC,\nby omic, gene set & sex") +
  th + ttl_theme + theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel C -- eQTM coupling of the 39-gene set vs random background
## -----------------------------------------------------------------------
eqtm <- fread(file.path(TAB, "Table55b_eQTM_39genes_vs_random_background.csv"))
eqtm[, set_lab := factor(set, levels = c("MHC20", "nonMHC19", "all39"),
                          labels = c("MHC (20 genes)", "non-MHC (19 genes)", "All 39 genes"))]

panel_C <- ggplot(eqtm, aes(y = set_lab)) +
  geom_segment(aes(x = median_rho_background, xend = median_rho_set, yend = set_lab), colour = "grey60", linewidth = 1) +
  geom_point(aes(x = median_rho_background), colour = "grey55", size = 2.6) +
  geom_point(aes(x = median_rho_set), colour = "firebrick", size = 2.6) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.22))) +
  geom_text(aes(x = pmax(median_rho_set, median_rho_background), label = sprintf("p=%.2f", wilcox_p_vs_background)),
            hjust = -0.25, size = TXT * 0.85, colour = "grey20") +
  labs(x = "Median eQTM rho (grey = background, red = gene set)", y = NULL,
       title = "eQTM coupling: 39-gene panel\nvs random background") +
  th + ttl_theme

## -----------------------------------------------------------------------
## Panel D -- estimated cell-lineage fraction by response, per sex
## -----------------------------------------------------------------------
cellc <- fread(file.path(TAB, "Table51b_cell_lineage_vs_response_by_sex.csv"))
longD <- rbindlist(list(
  cellc[, .(sex, lineage, resp = "Responder", frac = mean_resp)],
  cellc[, .(sex, lineage, resp = "Non-responder", frac = mean_non)]
))
longD[, sex_lab := factor(tools::toTitleCase(sex), levels = c("Female", "Male"))]

panel_D <- ggplot(longD, aes(lineage, frac, fill = resp)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, colour = "black", linewidth = 0.2) +
  facet_wrap(vars(sex_lab)) +
  scale_fill_manual(values = c(Responder = "grey20", `Non-responder` = "grey75"), name = NULL) +
  labs(x = NULL, y = "Cell fraction (epiDISH)", title = "Cell composition by\nresponse, per sex") +
  th + ttl_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = BASE - 2.3), legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel E -- per-sex gene x layer effect-size heatmap (pooled-drug model),
## HLA-DMA row bold/red
## -----------------------------------------------------------------------
lay <- fread(file.path(TAB, "Table57a_per_sex_drug_layer_effects_39genes.csv"))
lay <- lay[drug == "both"]
lay[, `:=`(sex_lab = factor(tools::toTitleCase(sex), levels = c("Female", "Male")),
           layer_lab = factor(layer, levels = c("PBMC_expression", "PBMC_methylation", "CD14_expression", "CD4_expression"),
                               labels = c("PBMC\nexpr", "PBMC\nmeth", "CD14\nexpr", "CD4\nexpr")))]
gene_lvls <- sort(unique(lay$gene), decreasing = TRUE)
lay[, gene := factor(gene, levels = gene_lvls)]
axis_cols  <- ifelse(gene_lvls == "HLA-DMA", "firebrick", INK)
axis_faces <- ifelse(gene_lvls == "HLA-DMA", "bold", "plain")
maxabs <- max(abs(lay$logFC), na.rm = TRUE)

panel_E <- ggplot(lay, aes(layer_lab, gene, fill = logFC)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  geom_text(data = lay[p < 0.05], label = "*", colour = "black", size = TXT, vjust = 0.75) +
  facet_wrap(vars(sex_lab)) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                        limits = c(-maxabs, maxabs), name = "logFC / effect") +
  labs(x = NULL, y = NULL, title = "Per-sex, per-layer response effect, all 39 genes (pooled-drug model; * p<0.05; HLA-DMA flagged)") +
  th + ttl_theme + theme(axis.text.y = element_text(size = BASE - 1, colour = axis_cols),
                          panel.grid = element_blank(), legend.position = "right")

## -----------------------------------------------------------------------
## Assemble: A (full width, 39-row forest needs the room) / B+C+D across / E
## (full width, 39-row heatmap needs the room)
## -----------------------------------------------------------------------


CLEAN <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/24_susceptibility_genes_vs_response/figures"
FIG <- list(w = 3300, h = 4300, res = 300)   # tall page: two 39-row panels side by side, three small panels below
panel_E <- panel_E + theme(legend.position = "bottom", legend.key.width = unit(28, "pt"), legend.key.height = unit(8, "pt"))
panel_B <- panel_B + theme(axis.text.y = element_text(size = BASE - 1.5))
panel_D <- panel_D + facet_wrap(vars(sex_lab), ncol = 1)
assemble_and_save(list(panel_A, panel_E, panel_B, panel_C, panel_D), c("A", "B", "C", "D", "E"),
                   design = "AAABBB\nCCDDEE", heights = c(2.35, 1), out_path = file.path(CLEAN, "Figure_4.13__Figure_39genes_response_combined.png"))
cat("DONE\n")
