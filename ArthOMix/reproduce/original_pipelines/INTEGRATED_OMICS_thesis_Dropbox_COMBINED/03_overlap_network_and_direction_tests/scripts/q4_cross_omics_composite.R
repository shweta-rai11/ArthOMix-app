#!/usr/bin/env Rscript
# q4_cross_omics_composite.R -- Figure_cross_omics_biomarkers_composite.png
# First composite figure for Research_Q4_cross_Omics_sexstratified_COPY (no
# prior figure exists for this chapter). Reads only already-computed
# CROSS_OMICS_BIOMARKERS result tables -- no new statistics -- and follows
# the same house style (pure-ggplot panels, patchwork layout, letter tags,
# magick trim+center) as the MULTIOMICS composite scripts in this directory.
# Narrative source: CROSS_OMICS_RESULTS_REPORT.md (built 2026-09-21).
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/03_overlap_network_and_direction_tests/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

ROOT <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS"
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B")

## -----------------------------------------------------------------------
## Panel A -- formal DEG x DMR / network-overlap Fisher tests, both sexes
## -----------------------------------------------------------------------
ftest <- fread(file.path(ROOT, "03_overlap_network_and_direction_tests", "tables", "script_output", "CROSS_OMICS_formal_tests.csv"))
ftest <- ftest[test %in% c("A DEG x DMR overlap", "G DEGnWGCNA x DMRnWGCNA overlap")]
ftest[, `:=`(test_lab = fifelse(grepl("^A ", test), "DEG x DMR overlap (all genes)", "Co-expression x co-methylation\ncandidate overlap"),
             sex = factor(sex, levels = c("female", "male"), labels = c("Female", "Male")),
             sig = fifelse(p_BH < 0.05, "BH p < 0.05", "n.s."),
             lab = sprintf("OR %.2f, BH p = %s", estimate, formatC(p_BH, format = "g", digits = 2)))]
ftest[, row_lab := factor(paste(test_lab, sex, sep = " | "), levels = rev(paste(test_lab, sex, sep = " | ")))]
panel_A <- ggplot(ftest, aes(x = estimate, y = row_lab, colour = sex, alpha = sig)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.5, linewidth = 0.7) +
  geom_text(aes(label = lab), hjust = 0, nudge_y = 0.28, size = TXT * 0.78, colour = INK, alpha = 1) +
  scale_colour_manual(values = COL_SEX, guide = "none") +
  scale_alpha_manual(values = c("BH p < 0.05" = 1, "n.s." = 0.4), guide = "none") +
  scale_x_continuous(limits = c(0.4, 2.1)) +
  labs(x = "Odds ratio (95% CI), Fisher's exact test", y = NULL) + th

## -----------------------------------------------------------------------
## Panel B -- 39 cross-omics biomarker genes: robustness to cell-composition
## adjustment, per sex
## -----------------------------------------------------------------------
rob <- fread(file.path(ROOT, "05_robustness_to_cell_composition", "tables", "script_output", "CROSS_OMICS_39_robustness.csv"))
# H2AC15 is NA in the robustness table only because the cell-adjusted DEG
# tables carry it under its former symbol HIST1H2AK (female FDR_adj 0.085,
# male FDR_adj 0.042, same direction); fill from DEG_celladjusted_{sex}.csv
rob[gene == "H2AC15" & sex == "female", celladj_robust := FALSE]
rob[gene == "H2AC15" & sex == "male",   celladj_robust := TRUE]
rob[, robust_lab := fcase(celladj_robust == TRUE, "Robust (FDR<0.05, same direction)",
                           celladj_robust == FALSE, "Not robust",
                           default = "Not testable")]
rob[, sex := factor(sex, levels = c("female", "male"), labels = c("Female", "Male"))]
n_robust <- rob[, .(n_robust = sum(celladj_robust %in% TRUE)), by = gene]
gene_ord <- n_robust[order(-n_robust, gene)]$gene
rob[, gene := factor(gene, levels = gene_ord)]
# genes on x (rotated labels, plenty of horizontal room across 39 columns),
# sex on y -- avoids cramming 39 gene names down a short y-axis
panel_B <- ggplot(rob, aes(gene, sex, fill = robust_lab)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = c("Robust (FDR<0.05, same direction)" = "#2E9D5B",
                                "Not robust" = "#C9553D", "Not testable" = "grey85"), name = NULL) +
  labs(x = "39 cross-omics biomarker genes (ordered by robustness)", y = NULL) + th +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = BASE - 3.2),
        panel.grid = element_blank(), legend.position = "bottom", legend.margin = margin(t = -6),
        legend.text = element_text(size = BASE - 2.5))

## -----------------------------------------------------------------------
## Panel C -- sex x disease interaction test for the 39 cross-omics genes:
## none reach the pre-specified FDR<0.05 threshold (best of 3 evidence layers)
## -----------------------------------------------------------------------
sxsp <- fread(file.path(ROOT, "06_sex_specificity_tests", "tables", "script_output", "SEX_SPECIFICITY_39_cross_omics.csv"))
sxsp[, `:=`(neglog10_fdr = -log10(pmax(min_int_FDR39, 1e-4)),
            found_in = factor(found_in, levels = c("both", "female", "male"),
                               labels = c("Both sexes", "Female only", "Male only")))]
lab_genes <- c("LAX1", "SLC46A3", "PEX13", "C6orf136")
sxsp[, show_lab := gene %in% lab_genes]
panel_C <- ggplot(sxsp, aes(expr_int_logFC, neglog10_fdr, colour = found_in)) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey40") +
  geom_point(size = 1.6, alpha = 0.85) +
  geom_text(data = sxsp[show_lab == TRUE], aes(label = gene), size = TXT * 0.75, colour = INK,
            vjust = -0.7, show.legend = FALSE) +
  scale_colour_manual(values = c("Both sexes" = "#2E6F9E", "Female only" = unname(COL_SEX["Female"]), "Male only" = unname(COL_SEX["Male"])), name = "Found in") +
  labs(x = "Expression x sex interaction, log fold-change", y = expression(-log[10]*"(interaction FDR)")) +
  th + theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel D -- 155 genes that are DEG + DMR in BOTH sexes independently:
## direction pattern and between-sex concordance
## -----------------------------------------------------------------------
both <- fread(file.path(ROOT, "07_concordance_between_sexes", "tables", "script_output", "CROSS_OMICS_155_DEG_DMR_both_sexes.csv"))
patn <- both[, .N, by = .(pattern, concordant_both_sexes)]
patn[, pattern := factor(pattern, levels = patn[order(-N)]$pattern[!duplicated(patn[order(-N)]$pattern)])]
patn[, conc_lab := fifelse(concordant_both_sexes, "Concordant direction, F & M", "Discordant between sexes")]
panel_D <- ggplot(patn, aes(x = pattern, y = N, fill = conc_lab)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.25) +
  geom_text(aes(label = N), position = position_stack(vjust = 0.5), size = TXT * 0.85, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("Concordant direction, F & M" = "#2E6F9E", "Discordant between sexes" = "grey55"), name = NULL) +
  labs(x = NULL, y = "N genes (of 155)") + th +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = BASE - 2.5), legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Assemble: A / B / C / D, stacked, tags A-D
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/03_overlap_network_and_direction_tests/figures", "Figure_4.3__Figure_cross_omics_biomarkers_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C, panel_D), c("A", "B", "C", "D"),
                   design = "A\nB\nC\nD", heights = c(0.85, 1.35, 1.05, 0.95), out_path = out_path)
cat("DONE\n")
