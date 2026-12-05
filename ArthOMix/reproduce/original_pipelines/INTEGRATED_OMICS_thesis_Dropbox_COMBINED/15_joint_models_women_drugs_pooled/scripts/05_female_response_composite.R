#!/usr/bin/env Rscript
# 05_female_response_composite.R -- Figure_female_response_composite.png
# Female-only, drug-pooled response classifier (DIABLO vs RF): AUROC comparison,
# DIABLO ROC curve, DIABLO panel loadings. Reads only already-computed result
# tables -- no new statistics. Neither model excludes chance (see master
# catalog section 5): DIABLO AUROC 0.466, RF AUROC 0.563.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/15_joint_models_women_drugs_pooled/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/15_joint_models_women_drugs_pooled"
TAB  <- file.path(LIVE, "tables", "script_output")
COL_VIEW <- c(expression = "#2E6F9D", methylation = "#C0682E")

## -----------------------------------------------------------------------
## Panel A -- AUROC, DIABLO vs RF, female response
## -----------------------------------------------------------------------
auroc <- fread(file.path(TAB, "Table_AllMethods_AUROC_comparison_female_response.csv"))
auroc[, method := factor(method, levels = rev(method))]
panel_A <- ggplot(auroc, aes(x = auroc, y = method)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), colour = "#8E4BA8", size = 0.5, linewidth = 0.7) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "AUROC (female response, drug-pooled, n=56)", y = NULL) + th

## -----------------------------------------------------------------------
## Panel B -- DIABLO ROC curve, per-patient scores (responder = not "no")
## -----------------------------------------------------------------------
scores <- fread(file.path(TAB, "Table34b_diablo_scores_female.csv"))
scores[, y := as.integer(response != "no")]

compute_roc <- function(score, y) {
  agg <- data.table(score = score, y = y)[, .(P = sum(y == 1), N = sum(y == 0)), by = score][order(-score)]
  agg[, `:=`(TPR = cumsum(P) / sum(P), FPR = cumsum(N) / sum(N))]
  rbind(data.table(TPR = 0, FPR = 0), agg[, .(TPR, FPR)])
}
roc_f <- compute_roc(scores$score, scores$y)
auc_lab <- sprintf("AUROC = %.3f", auroc[method == "DIABLO", auroc])
panel_B <- ggplot(roc_f, aes(FPR, TPR)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_step(colour = "#8E4BA8", linewidth = 0.7, direction = "hv") +
  annotate("text", x = 0.98, y = 0.05, label = auc_lab, hjust = 1, size = TXT, colour = INK) +
  coord_equal() +
  labs(x = "False positive rate", y = "True positive rate", title = "DIABLO ROC curve (responder = moderate/good vs no)") + th + ttl_theme

## -----------------------------------------------------------------------
## Panel C -- DIABLO panel loadings (expression + methylation), female
## Expression features come only as Ensembl IDs in Table35; map to gene
## symbols via org.Hs.eg.db for readability (methylation features are CpG
## probe IDs, kept as-is, matching the rest of this chapter's convention).
## -----------------------------------------------------------------------
suppressMessages({ library(org.Hs.eg.db); library(AnnotationDbi) })
panel35 <- fread(file.path(TAB, "Table35_diablo_panel_female.csv"))
ens_ids <- panel35[view == "expression", feature]
sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = ens_ids, keytype = "ENSEMBL", columns = "SYMBOL"))
sym_map <- as.data.table(sym_map)[!is.na(SYMBOL), .SD[1], by = ENSEMBL]
panel35[view == "expression", symbol := sym_map$SYMBOL[match(feature, sym_map$ENSEMBL)]]
panel35[, label := ifelse(view == "expression", ifelse(is.na(symbol), feature, symbol), feature)]
panel35[, `:=`(view = factor(view, levels = c("expression", "methylation"), labels = c("Expression", "Methylation")),
               hit = feature == "cg26365776")]
panel35 <- panel35[order(view, loading)]
panel35[, label := factor(label, levels = unique(label))]
panel_C <- ggplot(panel35, aes(loading, label, fill = hit)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_wrap(vars(view), scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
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
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/15_joint_models_women_drugs_pooled/figures", "Figure_A4.3__Figure_female_response_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C), c("A", "B", "C"),
                   design = "A\nB\nC", heights = c(0.75, 1, 1.1), out_path = out_path)
cat("DONE\n")
