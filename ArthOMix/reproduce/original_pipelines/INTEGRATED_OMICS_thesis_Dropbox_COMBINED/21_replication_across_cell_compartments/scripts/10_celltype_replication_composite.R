#!/usr/bin/env Rscript
# 10_celltype_replication_composite.R -- Figure_celltype_replication_composite.png
# Rebuilds Figure13_PBMC_vs_CD14_CD4_response_logFC.jpg and
# Figure14_celltype_concordance_permutation_null.jpg in house style.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/21_replication_across_cell_compartments/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/21_replication_across_cell_compartments"
TAB  <- file.path(LIVE, "tables", "script_output")
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B")

## -----------------------------------------------------------------------
## Panel A -- PBMC vs CD14/CD4 response logFC, candidate genes
## -----------------------------------------------------------------------
cand <- fread(file.path(TAB, "Table49_candidate_celltype_replication.csv"))
long <- rbindlist(list(
  cand[, .(sex, gene, tier, PBMC_logFC, ct_logFC = CD14_logFC, ct_p = CD14_p, tissue = "CD14")],
  cand[, .(sex, gene, tier, PBMC_logFC, ct_logFC = CD4_logFC,  ct_p = CD4_p,  tissue = "CD4")]
))
long <- long[!is.na(ct_logFC)]
long[, sex_lab := factor(tools::toTitleCase(sex), levels = c("Female", "Male"))]
long[, hit := gene == "COMTD1"]

panel_A <- ggplot(long, aes(PBMC_logFC, ct_logFC, colour = sex_lab)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40", linewidth = 0.35) +
  geom_point(data = long[hit == FALSE], size = 1.1, alpha = 0.55) +
  geom_point(data = long[hit == TRUE], colour = "firebrick", size = 2.4, shape = 18) +
  facet_wrap(vars(tissue)) +
  scale_colour_manual(values = COL_SEX, name = "Candidate\nsex") +
  labs(x = "PBMC response log-fold-change", y = "Compartment response log-fold-change",
       title = "Compartment replication of PBMC candidate genes (COMTD1 flagged, diamond)") +
  th + ttl_theme + theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel B -- signature-level same-sign concordance vs permutation null
## -----------------------------------------------------------------------
conc <- fread(file.path(TAB, "Table49b_signature_concordance_observed_vs_null.csv"))
conc <- conc[comparison == "same sex"]
conc[, grp := sprintf("%s\n%s", tools::toTitleCase(signature_sex), tissue)]
conc[, grp := factor(grp, levels = grp[order(signature_sex, tissue)])]

panel_B <- ggplot(conc, aes(x = grp)) +
  geom_linerange(aes(ymin = 50, ymax = null_q95_frac * 100), colour = "grey75", linewidth = 3.2) +
  geom_point(aes(y = null_mean_frac * 100), shape = 4, size = 3, stroke = 1, colour = "grey35") +
  geom_point(aes(y = frac_same_sign * 100), colour = "firebrick", size = 3) +
  geom_text(aes(y = frac_same_sign * 100, label = sprintf("%.0f%%", frac_same_sign * 100)),
            vjust = -1.1, size = TXT * 0.85, colour = "firebrick") +
  geom_hline(yintercept = 50, linetype = 3, colour = "grey50") +
  labs(x = NULL, y = "Same-sign concordance with PBMC signature (%)",
       title = "Observed concordance (red) vs permutation null mean (X) / 95th pctile (grey band)") +
  th + ttl_theme

## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/21_replication_across_cell_compartments/figures", "Figure_4.10__Figure_celltype_replication_composite.png")
assemble_and_save(list(panel_A, panel_B), c("A", "B"), design = "A\nB", heights = c(1.1, 0.9), out_path = out_path)
cat("DONE\n")
