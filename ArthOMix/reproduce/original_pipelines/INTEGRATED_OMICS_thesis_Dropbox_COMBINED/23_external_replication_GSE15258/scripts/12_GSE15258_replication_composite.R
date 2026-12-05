#!/usr/bin/env Rscript
# 12_GSE15258_replication_composite.R -- Figure_GSE15258_replication_composite.png
# Rebuilds Figure16_GSE15258_sex_inference.jpg and
# Figure17_GSE15258_external_signature_AUROC.jpg in house style.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/23_external_replication_GSE15258/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/23_external_replication_GSE15258"
TAB  <- file.path(LIVE, "tables", "script_output")
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B")

## -----------------------------------------------------------------------
## Panel A -- sex inference: XIST vs Y-chromosome gene score
## -----------------------------------------------------------------------
meta <- fread(file.path(TAB, "Table51_GSE15258_sample_metadata_inferred_sex.csv"))
meta[, sex_lab := factor(tools::toTitleCase(sex), levels = c("Female", "Male"))]

panel_A <- ggplot(meta, aes(xist, ychr, colour = sex_lab)) +
  geom_point(size = 1.6, alpha = 0.75) +
  scale_colour_manual(values = COL_SEX, name = "Inferred sex") +
  labs(x = "XIST expression", y = "Y-chromosome gene score (4-gene mean)",
       title = sprintf("Sex inference in GSE15258 (n=%d: %d F, %d M, %d unresolved)", nrow(meta),
                        sum(meta$sex == "female", na.rm = TRUE), sum(meta$sex == "male", na.rm = TRUE), sum(is.na(meta$sex)))) +
  th + ttl_theme + theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel B -- external signature AUROC (same-sex comparisons only)
## -----------------------------------------------------------------------
sig <- fread(file.path(TAB, "Table51c_signature_external_replication.csv"))
sig <- sig[comparison == "same sex"]
sig[, lab := sprintf("%s (%s)", tools::toTitleCase(signature), tools::toTitleCase(signature_sex))]
sig[, lab := factor(lab, levels = rev(lab[order(signature_sex, signature)]))]
sig[, sex_lab := factor(tools::toTitleCase(signature_sex), levels = c("Female", "Male"))]

panel_B <- ggplot(sig, aes(x = auroc, y = lab, colour = sex_lab)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = auroc_ci_lo, xmax = auroc_ci_hi), size = 0.5, linewidth = 0.7) +
  geom_text(aes(label = sprintf("AUROC=%.2f, p=%.2f", auroc, p_perm_auroc)), hjust = -0.15, vjust = -0.9, size = TXT * 0.8, colour = "grey20") +
  scale_colour_manual(values = COL_SEX, guide = "none") +
  scale_x_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
  labs(x = "AUROC in GSE15258 (external cohort)", y = NULL,
       title = "External replication of PBMC signatures: no signature reaches p<0.05") +
  th + ttl_theme

## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/23_external_replication_GSE15258/figures", "Figure_4.12__Figure_GSE15258_replication_composite.png")
assemble_and_save(list(panel_A, panel_B), c("A", "B"), design = "A\nB", heights = c(1, 0.85), out_path = out_path)
cat("DONE\n")
