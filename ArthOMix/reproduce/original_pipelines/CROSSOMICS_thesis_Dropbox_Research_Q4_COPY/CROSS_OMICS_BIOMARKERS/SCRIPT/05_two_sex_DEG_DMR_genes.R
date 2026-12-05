#!/usr/bin/env Rscript
# 05_two_sex_DEG_DMR_genes.R -- genes that are DEG (limma, pipeline sig) AND carry a significant DMR (DMRcate FDR<0.05)
# in BOTH sexes. Females and males are different individuals, so each gene is observed in two independent
# sample sets in each omics layer. "Concordant" = same expression direction AND same DMR direction in both sexes.
suppressMessages(library(data.table))
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)
TH <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters"
Q4 <- file.path(TH, "Research_Q4_cross_Omics_sexstratified_COPY"); B <- file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE")
TR <- file.path(TH, "Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY", "02_DIFFERENTIAL_GENE_EXPRESSION", "TABLE")
m  <- fread(file.path(B, "MASTER_cross_omics_gene_by_sex.csv"))[X_both_measured == TRUE]
keep <- c("gene", "MHC", "E_logFC", "E_DEG_FDR", "E_DEG_dir", "E_module", "E_NET", "E_MR", "M_n_sig_DMR", "M_DMR_best", "M_DMR_meandiff", "M_DMR_FDR", "M_DMR_dir", "M_NET", "M_MR", "M_MRext_credible")
f <- m[sex == "female" & E_DEG & M_DMR, ..keep]; ml <- m[sex == "male" & E_DEG & M_DMR, ..keep]
x <- merge(f, ml, by = c("gene", "MHC"), suffixes = c("_F", "_M"))
ca <- lapply(c(F = "female", M = "male"), function(s) tryCatch(fread(file.path(TR, sprintf("DEG_celladjusted_%s.csv", s)))[, .(gene, FDR_adj, logFC_adj)], error = function(e) NULL))
for (s in c("F", "M")) if (!is.null(ca[[s]])) { setnames(ca[[s]], c("gene", paste0("celladj_FDR_", s), paste0("celladj_logFC_", s))); x <- merge(x, ca[[s]], by = "gene", all.x = TRUE) }
x[, expr_same_dir := sign(E_logFC_F) == sign(E_logFC_M)]
x[, dmr_same_dir  := M_DMR_dir_F == M_DMR_dir_M & M_DMR_dir_F != "mixed"]
x[, concordant_both_sexes := expr_same_dir & dmr_same_dir]
x[, celladj_robust_both := celladj_FDR_F < 0.05 & sign(celladj_logFC_F) == sign(E_logFC_F) & celladj_FDR_M < 0.05 & sign(celladj_logFC_M) == sign(E_logFC_M)]
x[, pattern := fifelse(concordant_both_sexes, paste0(fifelse(M_DMR_dir_F == "hyper", "hypermethylated", "hypomethylated"), " / expression ", fifelse(E_logFC_F > 0, "up", "down")), "discordant between sexes")]
x[, in_MR_shortlist39 := E_MR_F | E_MR_M | M_MR_F | M_MR_M | M_MRext_credible_F | M_MRext_credible_M]
setcolorder(x, c("gene", "concordant_both_sexes", "celladj_robust_both", "pattern", "MHC"))
setorder(x, -concordant_both_sexes, -celladj_robust_both, E_DEG_FDR_F)
fwrite(x, file.path(Q4, "CROSS_OMICS_155_DEG_DMR_both_sexes.csv"))
cat("genes DEG+DMR in both sexes:", nrow(x), "| concordant (same expr + DMR direction in F and M):", sum(x$concordant_both_sexes),
    "| + robust to cell adjustment in both sexes:", sum(x$concordant_both_sexes & x$celladj_robust_both, na.rm = TRUE), "| MHC:", sum(x$MHC), "\n")
print(x[, .N, by = pattern][order(-N)])
cat("expr same dir:", sum(x$expr_same_dir), "| DMR same dir:", sum(x$dmr_same_dir), "| overlap with the 39:", sum(x$in_MR_shortlist39), "\n")
core <- x[concordant_both_sexes & celladj_robust_both %in% TRUE & !MHC]
cat("\nconcordant, cell-adjustment-robust, non-MHC:", nrow(core), "\n"); print(core[, .(gene, pattern, logFC_F = round(E_logFC_F, 2), logFC_M = round(E_logFC_M, 2), dmr_F = round(M_DMR_meandiff_F, 4), dmr_M = round(M_DMR_meandiff_M, 4))])
