#!/usr/bin/env Rscript
# 14_37genes_sex_drug_composite.R -- Figure_37genes_sex_drug_composite.png
# Rebuilds analysis 14 (37-gene DIABLO + block.plsda, sex x drug stratified)
# in house style. No .rds fits needed -- everything lives in results/tables/.
#   A) nested-CV AUROC, all methods, all 6 strata (Table60)
#   B) transfer AUROC train->test across sex/drug (Table63)
#   C) gene_score block sex x drug x response contrasts, 37 genes x 9
#      contrasts (Table64) -- PRR3 flagged (98-100% male DIABLO selection
#      frequency per Table61, the panel's most stable multivariate feature)
#   D) sparsity-removal test (Table80): sparse DIABLO vs block.plsda (noFS)
#      AUROC per stratum, paired points + line -- makes visible that the
#      female "signal" (0.654, p=0.085) COLLAPSES to 0.521 (p=0.473) once
#      sparsity is removed, i.e. was a feature-selection artifact, while
#      male-Etanercept holds up/improves (0.800 -> 0.871, p=0.025/0.025)
#      but is fragile (n=13).
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/25_panel_restricted_multivariate_models/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/25_panel_restricted_multivariate_models"
TAB  <- file.path(LIVE, "tables", "script_output")

strat_lv  <- c("female", "male", "female_Adalimumab", "female_Etanercept", "male_Adalimumab", "male_Etanercept")
strat_lab <- c("Female (pooled)", "Male (pooled)", "Female-ADA", "Female-ETN", "Male-ADA", "Male-ETN")

## -----------------------------------------------------------------------
## Panel A -- nested-CV AUROC, all methods x all 6 strata
## -----------------------------------------------------------------------
perf <- fread(file.path(TAB, "Table60_multiomics_nestedCV_performance.csv"))
perf[, `:=`(stratum = factor(stratum, levels = strat_lv, labels = strat_lab),
            model   = factor(model, levels = rev(c("DIABLO", "EN_concatenated", "EN_methylation", "EN_expression"))),
            sig     = perm_p < 0.1)]
panel_A <- ggplot(perf, aes(x = AUROC_mean_repeats, y = model, colour = sig)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = DeLong_CI_L, xmax = DeLong_CI_R), size = 0.35, linewidth = 0.55) +
  facet_wrap(vars(stratum), ncol = 3) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey45"), guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Nested-CV AUROC (mean over repeats, DeLong 95% CI)", y = NULL) + th +
  theme(axis.text.y = element_text(size = BASE - 1))

## -----------------------------------------------------------------------
## Panel B -- transfer AUROC between sex and drug strata
## -----------------------------------------------------------------------
tr <- fread(file.path(TAB, "Table63_transfer_between_sex_and_drug.csv"))
abbr <- c(female = "F", male = "M", female_Adalimumab = "F-ADA", female_Etanercept = "F-ETN",
          male_Adalimumab = "M-ADA", male_Etanercept = "M-ETN")
tr[, route := sprintf("%s -> %s", abbr[train], abbr[test])]
tr[, route := factor(route, levels = rev(unique(route)))]
panel_B <- ggplot(tr, aes(x = AUROC, y = route, colour = model)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = CI_L, xmax = CI_R), position = position_dodge(width = 0.5),
                   size = 0.4, linewidth = 0.6, na.rm = TRUE) +
  scale_colour_manual(values = c(DIABLO = "#B2182B", EN_concatenated = "#2166AC")) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Transfer AUROC (train stratum -> test stratum)", y = NULL, colour = NULL) + th +
  theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel C -- gene-level sex x drug x response contrasts (gene_score block)
## PRR3 flagged: most stable male multivariate feature (Table61, 98-100%)
## -----------------------------------------------------------------------
ctr <- fread(file.path(TAB, "Table64_feature_sex_drug_response_contrasts.csv"))
gs  <- ctr[block == "gene_score"]
contrast_lv  <- c("resp_F_ADA", "resp_F_ETA", "resp_M_ADA", "resp_M_ETA",
                   "drug_x_resp_F", "drug_x_resp_M", "sex_x_resp_ADA", "sex_x_resp_ETA", "sex_x_drug_x_resp")
contrast_lab <- c("Resp | F-ADA", "Resp | F-ETN", "Resp | M-ADA", "Resp | M-ETN",
                   "Drug x Resp | F", "Drug x Resp | M", "Sex x Resp | ADA", "Sex x Resp | ETN", "Sex x Drug x Resp")
gs[, contrast := factor(contrast, levels = contrast_lv, labels = contrast_lab)]
gs[, gene_lab := ifelse(gene == "PRR3", "PRR3 *", gene)]
gene_ord <- sort(unique(gs$gene_lab), decreasing = TRUE)
gs[, gene_lab := factor(gene_lab, levels = gene_ord)]
# NOTE: this panel previously packed 37 gene rows into a short panel with a
# vectorized `face=` theme argument (unsupported by ggplot2 -- silently
# breaks rather than errors), which together produced visibly overlapping
# y-axis gene labels. Fixed by: dropping the broken face vector (PRR3 is
# already flagged unambiguously by its black outline box + the "*" in its
# label) and giving this panel far more of the page (see the `heights`
# vector in assemble_and_save below), so 37 rows have real breathing room.
panel_C <- ggplot(gs, aes(contrast, gene_lab, fill = effect)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  geom_tile(data = gs[gene == "PRR3"], fill = NA, colour = "black", linewidth = 0.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Effect\n(gene score)") +
  labs(x = NULL, y = NULL, caption = "* PRR3: most stable male multivariate feature (98-100% DIABLO selection frequency, Table61)") + th +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = BASE - 1.8),
        axis.text.y = element_text(size = BASE - 1.8),
        panel.grid = element_blank(), plot.caption = element_text(size = BASE - 3, colour = INK, hjust = 0),
        legend.key.height = unit(10, "pt"), legend.key.width = unit(10, "pt"))

## -----------------------------------------------------------------------
## Panel D -- sparsity-removal test: sparse DIABLO vs block.plsda (noFS)
## -----------------------------------------------------------------------
sp <- fread(file.path(TAB, "Table80_multiomics_37genes_noFS_vs_sparse_performance.csv"))
noFS <- sp[model == "block.plsda_noFS"]
long <- rbindlist(list(
  noFS[, .(stratum, cond = "Sparse\n(DIABLO)", AUROC = AUROC_sparse_DIABLO, p = perm_p_sparse_DIABLO)],
  noFS[, .(stratum, cond = "No sparsity\n(block.plsda)", AUROC = AUROC_mean_repeats, p = perm_p)]
))
long[, stratum := factor(stratum, levels = strat_lv, labels = strat_lab)]
long[, cond := factor(cond, levels = c("Sparse\n(DIABLO)", "No sparsity\n(block.plsda)"))]
long[, plab := sprintf("p=%.3f", p)]
panel_D <- ggplot(long, aes(cond, AUROC, colour = stratum, group = stratum)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_line(linewidth = 0.55, alpha = 0.8) +
  geom_point(size = 2.3) +
  ggrepel::geom_text_repel(aes(label = plab), size = TXT * 0.8, show.legend = FALSE,
                            min.segment.length = 0, segment.size = 0.2, colour = "grey20", seed = 1) +
  scale_colour_brewer(palette = "Dark2", name = "Stratum") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "AUROC") + th

## -----------------------------------------------------------------------
## Panel E -- stability of DIABLO feature selection (Table61): the eight most
## frequently selected features of each block in the two sex strata
## -----------------------------------------------------------------------
stab <- fread(file.path(TAB, "Table61_DIABLO_feature_selection_stability.csv"))
stab <- stab[stratum %in% c("female", "male")]
stab[, lab := ifelse(block == "expression", feature, paste0(gene, " (", feature, ")"))]
stab[, block_lab := factor(block, levels = c("expression", "methylation"), labels = c("Expression", "Methylation (CpG)"))]
stab[, sex_lab := factor(stratum, levels = c("female", "male"), labels = c("Women", "Men"))]
top <- stab[order(-sel_freq)][, head(.SD, 8), by = .(block_lab, sex_lab)]
top[, panel := factor(paste(block_lab, sex_lab, sep = " | "),
                      levels = c("Expression | Women", "Expression | Men", "Methylation (CpG) | Women", "Methylation (CpG) | Men"))]
top[, lab_f := paste0(lab, "___", panel)]
top <- top[order(as.integer(panel), sel_freq)]
top[, lab_f := factor(lab_f, levels = unique(lab_f))]
panel_E <- ggplot(top, aes(x = sel_freq, y = lab_f, fill = sex_lab)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * sel_freq)), hjust = -0.15, size = TXT * 0.75, colour = INK) +
  facet_wrap(vars(panel), scales = "free_y", ncol = 4) +
  scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  scale_fill_manual(values = c(Women = "#8E4BA8", Men = "#2E9D5B"), guide = "none") +
  scale_x_continuous(limits = c(0, 1.25), breaks = c(0, 0.5, 1), labels = c("0", "50%", "100%")) +
  labs(x = "Selection frequency across outer folds", y = NULL) + th +
  theme(axis.text.y = element_text(size = BASE - 2.5), strip.text = element_text(size = BASE - 1.5))

## -----------------------------------------------------------------------
## NOTE: a fifth panel (DIABLO component-1 score by response, the sparse
## fit's plotIndiv-style view) was deliberately removed here. Panel D
## already shows precisely why: this sparse fit's apparent AUROC signal
## (0.654, p=0.085) collapses once sparsity is removed (0.521, p=0.473),
## confirming it was a feature-selection artefact. A training-fit score
## panel showing separation in the sparse fit would visually contradict
## that conclusion rather than support it; see 01_adalimumab_composite.R
## for the general rationale.
## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------


CLEAN <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/25_panel_restricted_multivariate_models/figures"
FIG <- list(w = 3300, h = 5400, res = 300)
panel_C <- panel_C + theme(legend.position = "bottom", legend.key.width = unit(28, "pt"), legend.key.height = unit(8, "pt"))
assemble_and_save(list(panel_A, panel_B, panel_C, panel_E), c("A", "B", "C", "D"),
                   design = "AAAAA\nBBCCC\nDDDDD", heights = c(1, 2.1, 0.9), out_path = file.path(CLEAN, "Figure_4.15__Figure_37genes_panel_combined.png"))
cat("DONE\n")
