#!/usr/bin/env Rscript
# 06_male_response_composite.R -- Figure_male_response_composite.png
# Male-only, drug-pooled response classifier (DIABLO vs RF): AUROC comparison,
# DIABLO ROC curve, DIABLO panel loadings. Mirror of 05_female_response_composite.R.
# Reads only already-computed result tables -- no new statistics. Neither
# model excludes chance (master catalog section 6): DIABLO AUROC 0.523, RF AUROC 0.576.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/16_joint_models_men_drugs_pooled/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/16_joint_models_men_drugs_pooled"
TAB  <- file.path(LIVE, "tables", "script_output")

## -----------------------------------------------------------------------
## Panel A -- AUROC, DIABLO vs RF, male response
## -----------------------------------------------------------------------
auroc <- fread(file.path(TAB, "Table_AllMethods_AUROC_comparison_male_response.csv"))
auroc[, method := factor(method, levels = rev(method))]
panel_A <- ggplot(auroc, aes(x = auroc, y = method)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), colour = "#2E9D5B", size = 0.5, linewidth = 0.7) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "AUROC (male response, drug-pooled, n=23)", y = NULL) + th

## -----------------------------------------------------------------------
## Panel B -- DIABLO ROC curve, per-patient scores (responder = not "no")
## -----------------------------------------------------------------------
scores <- fread(file.path(TAB, "Table34b_diablo_scores_male.csv"))
scores[, y := as.integer(response != "no")]

compute_roc <- function(score, y) {
  agg <- data.table(score = score, y = y)[, .(P = sum(y == 1), N = sum(y == 0)), by = score][order(-score)]
  agg[, `:=`(TPR = cumsum(P) / sum(P), FPR = cumsum(N) / sum(N))]
  rbind(data.table(TPR = 0, FPR = 0), agg[, .(TPR, FPR)])
}
roc_m <- compute_roc(scores$score, scores$y)
auc_lab <- sprintf("AUROC = %.3f", auroc[method == "DIABLO", auroc])
panel_B <- ggplot(roc_m, aes(FPR, TPR)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_step(colour = "#2E9D5B", linewidth = 0.7, direction = "hv") +
  annotate("text", x = 0.98, y = 0.05, label = auc_lab, hjust = 1, size = TXT, colour = INK) +
  coord_equal() +
  labs(x = "False positive rate", y = "True positive rate", title = "DIABLO ROC curve (responder = moderate/good vs no)") + th + ttl_theme

## -----------------------------------------------------------------------
## Panel C -- DIABLO panel loadings (expression + methylation), male
## Expression features come only as Ensembl IDs in Table35; map to gene
## symbols via org.Hs.eg.db for readability. cg02760103 (top methylation
## loading) is genuinely unannotated to any gene in this project's own
## CpG-gene annotation table (Section 4.5.8 text) -- left as the probe ID,
## not a gap in this mapping step.
## -----------------------------------------------------------------------
suppressMessages({ library(org.Hs.eg.db); library(AnnotationDbi) })
panel35 <- fread(file.path(TAB, "Table35_diablo_panel_male.csv"))
ens_ids <- panel35[view == "expression", feature]
sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = ens_ids, keytype = "ENSEMBL", columns = "SYMBOL"))
sym_map <- as.data.table(sym_map)[!is.na(SYMBOL), .SD[1], by = ENSEMBL]
panel35[view == "expression", symbol := sym_map$SYMBOL[match(feature, sym_map$ENSEMBL)]]
panel35[, label := ifelse(view == "expression", ifelse(is.na(symbol), feature, symbol), feature)]
panel35[, view := factor(view, levels = c("expression", "methylation"), labels = c("Expression", "Methylation"))]
panel35 <- panel35[order(view, loading)]
panel35[, label := factor(label, levels = unique(label))]
panel_C <- ggplot(panel35, aes(loading, label)) +
  geom_col(width = 0.7, fill = "grey55", colour = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_wrap(vars(view), scales = "free_y") +
  labs(x = "DIABLO component-1 loading", y = NULL) + th +
  theme(axis.text.y = element_text(size = BASE - 3), strip.text = element_text(size = BASE - 1.9))

## -----------------------------------------------------------------------
## NOTE: a fourth panel (DIABLO sample scores, plotIndiv-style) was
## deliberately removed here -- it is a training-fit-only view and would
## visually contradict this analysis's own validated (nested-CV) null
## result; see 01_adalimumab_composite.R for the full rationale.
## -----------------------------------------------------------------------
## Assemble: A / B / C, stacked, tags A-C
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/16_joint_models_men_drugs_pooled/figures", "Figure_A4.4__Figure_male_response_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C), c("A", "B", "C"),
                   design = "A\nB\nC", heights = c(0.75, 1, 1.1), out_path = out_path)
cat("DONE\n")
