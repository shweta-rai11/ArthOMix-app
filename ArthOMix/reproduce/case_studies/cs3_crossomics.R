## cs3_crossomics.R - Case study 3: Cross-Omics integration of two INDEPENDENT cohorts
##   expression: CS1 live differential-expression runs (GSE55457, synovium; limma, annotation-collapsed genes)
##   methylation: CS2 live SVA-DMP table (GSE71841, CD4+ T cells; sva -> limma -> bacon -> BH)
## Inputs are the objects those two case studies produced through the app's own functions
## (cs1_dge_runs.rds, cs2_methyl_results_published.rds). The integration below repeats, line for line,
## what mod_cross_integration.R does when "Run Integration" is pressed on the "My analysis results" path.
## Run with the working directory = ArthOMix app root:  Rscript cs3_crossomics.R
source("reproduce/case_studies/00_setup.R")
cs_header("CS3 Cross-Omics: environment"); cs_git_state()
cs_versions(c("shiny", "AnnotationDbi", "org.Hs.eg.db", "ggplot2", "data.table"))
suppressPackageStartupMessages(library(ggplot2))

dge_runs <- readRDS(cs_out("cs1_dge_runs.rds"))
mres <- readRDS(cs_out("cs2_methyl_results_published.rds"))
stopifnot(all(c("cx_build_live_expr_df", "cx_build_live_meth_df", "cx_aggregate_methylation", "cx_classify") %in% ls(globalenv())))

## defaults of the Integration Setup panel (mod_cross_integration.R lines 30-38)
P <- list(expr_thresh = 0.585, expr_fdr_thresh = 0.05, meth_thresh = 0.02, meth_fdr_thresh = 0.05, padj = "BH")
cat("Integration defaults: |log2FC| >=", P$expr_thresh, "| expr FDR <", P$expr_fdr_thresh,
    "| |dbeta| >=", P$meth_thresh, "| meth FDR <", P$meth_fdr_thresh, "| default aggregation: mean\n")

meth_live <- cx_build_live_meth_df(list(table = mres$dmp_table), array_type = mres$dmp$array_type)
stopifnot(isTRUE(meth_live$ok))
cat("Methylation layer (live adapter): ", nrow(meth_live$df), " CpG rows with a gene annotation, ",
    length(unique(meth_live$df$gene)), " genes; p column used = ",
    if (any(!is.na(mres$dmp_table$p_bacon))) "p_bacon" else "p_raw", "\n", sep = "")

run_integration <- function(dge_run, agg_method, label) {
  expr_live <- cx_build_live_expr_df(dge_run)
  stopifnot(isTRUE(expr_live$ok))
  raw_expr <- expr_live$df; raw_meth <- meth_live$df
  id_harm <- cx_harmonize_gene_ids(c(raw_expr$gene, unique(raw_meth$gene)))
  expr_h <- raw_expr; meth_h <- raw_meth
  if (isTRUE(id_harm$ok)) {
    expr_h$gene <- cx_apply_harmonization(expr_h$gene, id_harm$df)
    expr_h <- cx_dedup_by_gene(expr_h)
    meth_h$gene <- cx_apply_harmonization(meth_h$gene, id_harm$df)
  }
  agg <- cx_aggregate_methylation(meth_h, method = agg_method, meth_thresh = P$meth_thresh, meth_fdr_thresh = P$meth_fdr_thresh)
  if (!agg$ok) stop(agg$error)
  expr_j <- data.frame(gene = expr_h$gene, log2fc = expr_h$log2fc, expr_pvalue = expr_h$pvalue,
                       expr_fdr = expr_h$fdr, stringsAsFactors = FALSE)
  meth_j <- agg$df
  colnames(meth_j)[colnames(meth_j) == "pvalue"] <- "meth_pvalue"
  colnames(meth_j)[colnames(meth_j) == "fdr"] <- "meth_fdr"
  joined <- merge(expr_j, meth_j, by = "gene", all = TRUE)
  if (all(is.na(joined$expr_fdr)) && any(!is.na(joined$expr_pvalue))) joined$expr_fdr <- cx_adjust_p(joined$expr_pvalue, P$padj)
  if (all(is.na(joined$meth_fdr)) && any(!is.na(joined$meth_pvalue))) joined$meth_fdr <- cx_adjust_p(joined$meth_pvalue, P$padj)
  classified <- cx_classify(joined, P$expr_thresh, P$expr_fdr_thresh, P$meth_thresh, P$meth_fdr_thresh)
  ## independent cohorts: no shared sample columns, so the sample-level correlation refinement is not available
  classified$evidence_level <- cx_classify_evidence(classified, has_correlation = FALSE)
  both_layers <- !is.na(classified$log2fc) & !is.na(classified$dbeta)
  list(label = label, df = classified, id_harm_ok = isTRUE(id_harm$ok),
       n_expr_genes = sum(!is.na(classified$log2fc)), n_meth_genes = sum(!is.na(classified$dbeta)),
       n_both_layers = sum(both_layers),
       sig_expr = sum(classified$sig_expression, na.rm = TRUE), sig_meth = sum(classified$sig_methylation, na.rm = TRUE),
       sig_both = sum(classified$sig_expression & classified$sig_methylation, na.rm = TRUE))
}

grid <- expand.grid(dge = c("run1", "run2"), agg = c("mean", "min_fdr"), stringsAsFactors = FALSE)
dge_label <- c(run1 = "naive (RA vs HC)", run2 = "sex-adjusted (RA vs HC, sex covariate)")
res <- list(); rows <- list()
for (i in seq_len(nrow(grid))) {
  key <- paste(grid$dge[i], grid$agg[i], sep = "|")
  cat("\n--- running:", dge_label[[grid$dge[i]]], "| aggregation =", grid$agg[i], "\n")
  r <- run_integration(dge_runs[[grid$dge[i]]], grid$agg[i], key)
  res[[key]] <- r
  cat("  gene-ID harmonisation (org.Hs.eg.db) ok:", r$id_harm_ok, "\n")
  cat(sprintf("  genes with expression result: %d | with methylation result: %d | in both layers: %d\n",
              r$n_expr_genes, r$n_meth_genes, r$n_both_layers))
  cat(sprintf("  significant in expression: %d | in methylation: %d | in both: %d\n", r$sig_expr, r$sig_meth, r$sig_both))
  print(table(r$df$category))
  print(table(r$df$evidence_level))
  rows[[key]] <- data.frame(expression_run = dge_label[[grid$dge[i]]], aggregation = grid$agg[i],
    genes_expression = r$n_expr_genes, genes_methylation = r$n_meth_genes, genes_both = r$n_both_layers,
    sig_expression = r$sig_expr, sig_methylation = r$sig_meth, sig_both = r$sig_both,
    hyper_down = sum(r$df$category == "Hyper + Down"), hypo_up = sum(r$df$category == "Hypo + Up"),
    hyper_up = sum(r$df$category == "Hyper + Up"), hypo_down = sum(r$df$category == "Hypo + Down"),
    stringsAsFactors = FALSE)
}
summary_tbl <- do.call(rbind, rows); rownames(summary_tbl) <- NULL
write.csv(summary_tbl, cs_out("cs3_summary.csv"), row.names = FALSE)
cs_header("CS3 summary table"); print(summary_tbl)

## convergent genes for every configuration
conv <- do.call(rbind, lapply(names(res), function(k) {
  d <- res[[k]]$df; d <- d[d$sig_expression & d$sig_methylation, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  parts <- strsplit(k, "|", fixed = TRUE)[[1]]
  data.frame(expression_run = dge_label[[parts[1]]], aggregation = parts[2], gene = d$gene,
             log2fc = d$log2fc, expr_fdr = d$expr_fdr, dbeta = d$dbeta, meth_fdr = d$meth_fdr,
             n_cpgs = if ("n_cpgs" %in% names(d)) d$n_cpgs else NA_real_, category = as.character(d$category), evidence_level = as.character(d$evidence_level),
             stringsAsFactors = FALSE)
}))
if (!is.null(conv)) { write.csv(conv, cs_out("cs3_convergent_genes.csv"), row.names = FALSE); cs_header("CS3 genes significant in both layers"); print(conv, digits = 3) }

## quadrant plot for the primary configuration: sex-adjusted expression + min_fdr aggregation
prim <- res[["run2|min_fdr"]]$df
d <- prim[!is.na(prim$log2fc) & !is.na(prim$dbeta), ]
d$status <- ifelse(d$sig_expression & d$sig_methylation, "Significant in both layers",
            ifelse(d$sig_expression, "Expression only", ifelse(d$sig_methylation, "Methylation only", "Neither")))
d$status <- factor(d$status, levels = c("Neither", "Expression only", "Methylation only", "Significant in both layers"))
lab <- d[d$status == "Significant in both layers", ]
cols <- c("Neither" = "grey80", "Expression only" = "#2b6cb0", "Methylation only" = "#c05621", "Significant in both layers" = "#c53030")
p <- ggplot(d[order(d$status), ], aes(dbeta, log2fc, colour = status)) +
  geom_hline(yintercept = c(-P$expr_thresh, P$expr_thresh), linetype = 2, colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = c(-P$meth_thresh, P$meth_thresh), linetype = 2, colour = "grey55", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_point(aes(size = status != "Neither"), alpha = 0.75, show.legend = c(colour = TRUE, size = FALSE)) +
  scale_size_manual(values = c(`FALSE` = 0.7, `TRUE` = 1.8)) +
  scale_colour_manual(values = cols, name = NULL) +
  labs(x = expression("Gene-level methylation change ("*Delta*beta*"), GSE71841 CD4+ T cells"),
       y = expression(log[2]*" fold-change, GSE55457 synovium (sex-adjusted)"),
       title = "Cross-Omics: two independent RA cohorts") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", panel.grid = element_blank())
if (nrow(lab)) p <- p + ggrepel::geom_text_repel(data = lab, aes(label = gene), size = 3.4, colour = "black", max.overlaps = 30, show.legend = FALSE)
ggsave(cs_out("cs3_quadrant_sex_adjusted_min_fdr.png"), p, width = 7.2, height = 6, dpi = 300, bg = "white")
saveRDS(res, cs_out("cs3_results.rds"))
cat("\nDone.\n")
