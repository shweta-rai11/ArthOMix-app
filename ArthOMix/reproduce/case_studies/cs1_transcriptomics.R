## cs1_transcriptomics.R - Case study 1: GSE55457 differential expression (naive vs sex-adjusted).
## Run:  cd <ArthOMix app root> && Rscript <this file>
## Drives the app's real Differential Expression module server (mod_dge_server, limma path) headlessly
## with shiny::testServer(), emulating the DE tab's "Upload your own data" path. No statistics are
## re-implemented here; the only non-app computation is the descriptive group x sex Fisher exact test.

.args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", .args[grepl("^--file=", .args)])
source(file.path(dirname(normalizePath(.self)), "00_setup.R"))

cs_header("CS1 Transcriptomics - GSE55457")
cs_git_state()

EXPR  <- "data/examples/transcriptomics_upload/probelevel/GSE55457_probe_expression_matrix.csv"
META  <- "data/examples/transcriptomics_upload/probelevel/GSE55457_sample_metadata.csv"
ANNOT <- "data/examples/transcriptomics_upload/probelevel/GPL96_probe_to_gene_annotation.csv"
cat("md5:\n"); print(tools::md5sum(c(EXPR, META, ANNOT)))

## ---- Cohort description (descriptive only) ----
meta_raw <- dge_read_table_upload(META, basename(META))
cat("\nSamples in metadata: ", nrow(meta_raw), "\n", sep = "")
gs_tab <- table(group = meta_raw$group, sex = meta_raw$sex)
cat("group x sex:\n"); print(addmargins(gs_tab))
ft <- stats::fisher.test(gs_tab)
cat(sprintf("Fisher exact test (two-sided) group vs sex: p = %.6g, odds ratio = %.4g\n", ft$p.value, ft$estimate))
write.csv(as.data.frame.matrix(addmargins(gs_tab)), cs_out("cs1_group_by_sex.csv"))

## ---- UI defaults, read from the same helpers the UI uses ----
annot_raw <- dge_read_table_upload(ANNOT, basename(ANNOT))
map_sample_id <- guess_column_by_name(colnames(meta_raw), c("sample", "sample_id", "id", "geo_accession", "accession"))
map_annot_feature_id <- guess_column_by_name(colnames(annot_raw), c("probe", "probe_id", "feature", "feature_id", "id"))
map_annot_symbol <- guess_column_by_name(colnames(annot_raw), c("gene_symbol", "symbol", "gene", "genesymbol"))
lvls <- sort(unique(na.omit(as.character(meta_raw$group))))
PARAMS <- list(
  data_source = "upload", dge_declared_data_type = "normalized",   # UI default radio selection
  map_sample_id = map_sample_id, map_annot_feature_id = map_annot_feature_id, map_annot_symbol = map_annot_symbol,
  method = "limma", contrast_col = "group", ref_group = lvls[1], comp_group = lvls[2],
  padj_cut = 0.05, lfc_cut = 0.5, effect_mode = "posthoc"
)
cat("\nInputs (app defaults / auto-detected mappings):\n"); str(PARAMS)

raw_expr <- dge_read_expr_upload(EXPR, basename(EXPR))
cat(sprintf("Raw matrix: %d probes x %d samples; range %.3g - %.3g; any negative: %s\n",
            nrow(raw_expr), ncol(raw_expr), min(raw_expr, na.rm = TRUE), max(raw_expr, na.rm = TRUE), any(raw_expr < 0, na.rm = TRUE)))

RES <- list()
capture_run <- function(label, fit_result, sig_table, input) {
  fr <- tryCatch(fit_result(), error = function(e) e)
  if (inherits(fr, "error")) {
    kind <- if (inherits(fr, "validation")) "APP REFUSED (shiny validation)" else "ERROR"
    cat(sprintf("\n[%s] %s: %s\n", label, kind, conditionMessage(fr)))
    return(list(ok = FALSE, error = conditionMessage(fr), validation = inherits(fr, "validation")))
  }
  df <- sig_table()
  cat(sprintf("\n[%s]\n  contrast label : %s\n  model          : %s\n  test           : %s\n  n comp vs ref  : %d vs %d\n  log2 for fit   : %s\n",
              label, fr$label, fr$design_formula, fr$test_label, fr$n_comp, fr$n_ref, fr$log2_transformed_for_fit))
  cat(sprintf("  genes tested   : %d\n  significant    : %d (Up %d / Down %d) at adj.P.Val < %s & |logFC| > %s\n",
              nrow(df), sum(df$significant), sum(df$direction == "Up"), sum(df$direction == "Down"),
              format(input$padj_cut), format(input$lfc_cut)))
  n_at <- function(thr) sum(!is.na(df$adj.P.Val) & df$adj.P.Val < input$padj_cut & abs(df$logFC) > thr)
  cat(sprintf("  sensitivity    : |log2FC|>0.1: %d ; >0.5: %d ; >1.0: %d ; adj.P<0.05 only: %d\n",
              n_at(0.1), n_at(0.5), n_at(1), sum(!is.na(df$adj.P.Val) & df$adj.P.Val < input$padj_cut)))
  list(ok = TRUE, table = df, label = fr$label, design_formula = fr$design_formula, test_label = fr$test_label,
       n_ref = fr$n_ref, n_comp = fr$n_comp, samples = colnames(fr$expr))
}

dataset <- shiny::reactiveValues(expr = NULL, meta = NULL, source = NULL)
results <- shiny::reactiveValues()

shiny::testServer(mod_dge_server, args = list(id = "dge", dataset = dataset, results = results), {
  session$setInputs(data_source = PARAMS$data_source, dge_declared_data_type = PARAMS$dge_declared_data_type)
  session$setInputs(dge_expr_file = cs_mkfile(EXPR), dge_meta_file = cs_mkfile(META), dge_annot_file = cs_mkfile(ANNOT))
  session$setInputs(map_sample_id = PARAMS$map_sample_id,
                    map_annot_feature_id = PARAMS$map_annot_feature_id, map_annot_symbol = PARAMS$map_annot_symbol)
  session$setInputs(method = PARAMS$method, contrast_col = PARAMS$contrast_col,
                    ref_group = PARAMS$ref_group, comp_group = PARAMS$comp_group,
                    covariate_col = "(none)", padj_cut = PARAMS$padj_cut, lfc_cut = PARAMS$lfc_cut,
                    effect_mode = PARAMS$effect_mode, heatmap_n = 30)
  session$setInputs(run_btn = 0)

  up <- active_upload_input()
  cat("\nUpload clean-up (active_upload_input):\n")
  cat(sprintf("  source label: %s\n  cleaned matrix: %d genes x %d samples\n", up$source_label, nrow(up$expr), ncol(up$expr)))
  cat("  clean notes:\n"); cat(paste0("    - ", up$clean_notes), sep = "\n")
  cat(sprintf("  rows still carrying a probe ID (no gene symbol in annotation): %d\n",
              sum(grepl("_at$|_st$|^AFFX", rownames(up$expr)))))
  cat("  contrast columns offered by the UI: ", paste(candidate_columns(), collapse = ", "), "\n", sep = "")
  RES$upload <<- list(n_genes = nrow(up$expr), n_samples = ncol(up$expr), notes = up$clean_notes)

  ## (a) naive: group only, all samples
  session$setInputs(run_btn = 1)
  RES$naive <<- capture_run("naive: RA vs HC, all samples, no covariate", fit_result, sig_table, input)

  ## (b) sex-adjusted: "Second column" = sex, "Adjust for this column as a covariate"
  session$setInputs(covariate_col = "sex", covariate_mode = "adjust")
  session$setInputs(run_btn = 2)
  RES$adj <<- capture_run("sex-adjusted: RA vs HC, all samples, + sex covariate", fit_result, sig_table, input)
  p_vol <- volcano_plot_obj()   # the app's own volcano (same object its PNG download saves)
  ggplot2::ggsave(cs_out("cs1_volcano_sex_adjusted.png"), plot = p_vol, width = 7, height = 6, dpi = 300, bg = "white")
  cat("  volcano written (app's volcano_plot_obj(), 7x6 in @ 300 dpi)\n")

  ## (b') same model via the "Additional covariates" selector, as a consistency check
  session$setInputs(covariate_col = "(none)", extra_covariates = "sex", interaction_with = "(none)")
  session$setInputs(run_btn = 3)
  RES$adj_extra <<- capture_run("sex-adjusted via 'Additional covariates' = sex (consistency check)", fit_result, sig_table, input)
  session$setInputs(extra_covariates = character(0))

  ## (c) female only: "Second column" = sex, "Filter to one level" = F
  session$setInputs(covariate_col = "sex", covariate_mode = "filter", covariate_level = "F")
  session$setInputs(run_btn = 4)
  RES$female <<- capture_run("female only: RA vs HC, sex = F", fit_result, sig_table, input)

  ## (d) male only
  session$setInputs(covariate_level = "M")
  session$setInputs(run_btn = 5)
  RES$male <<- capture_run("male only: RA vs HC, sex = M", fit_result, sig_table, input)

  RES$dge_runs <<- shiny::isolate(shiny::reactiveValuesToList(results))$dge_runs
})

## ---- Tables ----
naive <- RES$naive$table; adj <- RES$adj$table
write.csv(naive, cs_out("cs1_de_naive.csv"), row.names = FALSE)
write.csv(adj, cs_out("cs1_de_sex_adjusted.csv"), row.names = FALSE)
if (isTRUE(RES$male$ok)) write.csv(RES$male$table, cs_out("cs1_de_male_only.csv"), row.names = FALSE)
if (isTRUE(RES$female$ok)) write.csv(RES$female$table, cs_out("cs1_de_female_only.csv"), row.names = FALSE)
saveRDS(RES$dge_runs, cs_out("cs1_dge_runs.rds"))   # exactly what the app keeps in results$dge_runs (input to CS3)

cs_header("CS1 summary")
sig_naive <- naive$gene[naive$significant]; sig_adj <- adj$gene[adj$significant]
ov <- intersect(sig_naive, sig_adj)
dir_n <- setNames(naive$direction, naive$gene); dir_a <- setNames(adj$direction, adj$gene)
cat(sprintf("Naive DEGs: %d (Up %d / Down %d)\n", length(sig_naive), sum(naive$direction == "Up"), sum(naive$direction == "Down")))
cat(sprintf("Sex-adjusted DEGs: %d (Up %d / Down %d)\n", length(sig_adj), sum(adj$direction == "Up"), sum(adj$direction == "Down")))
cat(sprintf("Overlap: %d ; %% of naive that survive adjustment: %.1f%% ; naive-only: %d ; adjusted-only: %d ; same direction among overlap: %d\n",
            length(ov), 100 * length(ov) / length(sig_naive), length(setdiff(sig_naive, sig_adj)),
            length(setdiff(sig_adj, sig_naive)), sum(dir_n[ov] == dir_a[ov])))
cat(sprintf("Consistency check ('Additional covariates' route): identical table to 'Second column -> adjust': %s\n",
            isTRUE(all.equal(RES$adj$table, RES$adj_extra$table))))
if (isTRUE(RES$male$ok)) {
  m <- RES$male$table
  cat(sprintf("Male-only DEGs: %d (Up %d / Down %d); overlap with sex-adjusted: %d\n", sum(m$significant),
              sum(m$direction == "Up"), sum(m$direction == "Down"), length(intersect(m$gene[m$significant], sig_adj))))
}
if (!isTRUE(RES$female$ok)) cat("Female-only: app refused -> ", RES$female$error, "\n", sep = "")

top10 <- head(adj[order(adj$adj.P.Val, adj$P.Value), c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "direction")], 10)
cat("\nTop 10 genes, sex-adjusted run (by adj.P.Val):\n"); print(top10, row.names = FALSE, digits = 4)
top10sig <- head(adj[adj$significant, ][order(adj$adj.P.Val[adj$significant]), c("gene", "logFC", "adj.P.Val", "direction")], 10)
cat("\nTop 10 significant genes (passing both cutoffs), sex-adjusted run:\n"); print(top10sig, row.names = FALSE, digits = 4)
write.csv(top10, cs_out("cs1_top10_sex_adjusted.csv"), row.names = FALSE)

summary_df <- data.frame(
  run = c("naive", "sex_adjusted", "female_only", "male_only"),
  ok = c(RES$naive$ok, RES$adj$ok, RES$female$ok, RES$male$ok),
  n_comp = c(RES$naive$n_comp, RES$adj$n_comp, RES$female$n_comp %||% NA, RES$male$n_comp %||% NA),
  n_ref = c(RES$naive$n_ref, RES$adj$n_ref, RES$female$n_ref %||% NA, RES$male$n_ref %||% NA),
  genes_tested = c(nrow(naive), nrow(adj), if (isTRUE(RES$female$ok)) nrow(RES$female$table) else NA, if (isTRUE(RES$male$ok)) nrow(RES$male$table) else NA),
  n_sig = c(length(sig_naive), length(sig_adj), if (isTRUE(RES$female$ok)) sum(RES$female$table$significant) else NA, if (isTRUE(RES$male$ok)) sum(RES$male$table$significant) else NA),
  n_up = c(sum(naive$direction == "Up"), sum(adj$direction == "Up"), if (isTRUE(RES$female$ok)) sum(RES$female$table$direction == "Up") else NA, if (isTRUE(RES$male$ok)) sum(RES$male$table$direction == "Up") else NA),
  n_down = c(sum(naive$direction == "Down"), sum(adj$direction == "Down"), if (isTRUE(RES$female$ok)) sum(RES$female$table$direction == "Down") else NA, if (isTRUE(RES$male$ok)) sum(RES$male$table$direction == "Down") else NA),
  note = c(RES$naive$design_formula, RES$adj$design_formula, RES$female$error %||% RES$female$design_formula, RES$male$error %||% RES$male$design_formula),
  stringsAsFactors = FALSE
)
write.csv(summary_df, cs_out("cs1_summary.csv"), row.names = FALSE)
print(summary_df, row.names = FALSE)

cs_header("Session")
cs_versions(c("limma", "shiny", "data.table", "ggplot2", "ggrepel", "dplyr"))
cat("Seed: none (the DE module sets no seed; limma arrayWeights/lmFit/eBayes are deterministic)\n")
cat("Finished: ", format(Sys.time()), "\n", sep = "")
