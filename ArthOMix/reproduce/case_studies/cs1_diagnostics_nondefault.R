## cs1_diagnostics_nondefault.R - NOT part of the reported CS1 result.
## Purpose: see whether any other obvious way of feeding the same three files to the same DE module
## gives the remembered 2026-09-08 counts (2319 naive / 821 sex-adjusted). Same engine (mod_dge_server),
## same cutoffs (adj.P < 0.05, |log2FC| > 0.5); only the upload choices differ.
.args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", .args[grepl("^--file=", .args)])
source(file.path(dirname(normalizePath(.self)), "00_setup.R"))

EXPR  <- "data/examples/transcriptomics_upload/probelevel/GSE55457_probe_expression_matrix.csv"
META  <- "data/examples/transcriptomics_upload/probelevel/GSE55457_sample_metadata.csv"
ANNOT <- "data/examples/transcriptomics_upload/probelevel/GPL96_probe_to_gene_annotation.csv"

one_variant <- function(label, declared, use_annot, lfc_cut = 0.5) {
  out <- NULL
  shiny::testServer(mod_dge_server, args = list(id = "dge", dataset = shiny::reactiveValues(expr = NULL, meta = NULL, source = NULL),
                                                results = shiny::reactiveValues()), {
    session$setInputs(data_source = "upload", dge_declared_data_type = declared)
    session$setInputs(dge_expr_file = cs_mkfile(EXPR), dge_meta_file = cs_mkfile(META))
    session$setInputs(map_sample_id = "sample")
    if (use_annot) {
      session$setInputs(dge_annot_file = cs_mkfile(ANNOT))
      session$setInputs(map_annot_feature_id = "probe", map_annot_symbol = "gene_symbol")
    }
    session$setInputs(method = "limma", contrast_col = "group", ref_group = "HC", comp_group = "RA",
                      covariate_col = "(none)", padj_cut = 0.05, lfc_cut = lfc_cut, effect_mode = "posthoc")
    session$setInputs(run_btn = 0)
    session$setInputs(run_btn = 1)
    a <- tryCatch(sig_table(), error = function(e) e)
    session$setInputs(covariate_col = "sex", covariate_mode = "adjust")
    session$setInputs(run_btn = 2)
    b <- tryCatch(sig_table(), error = function(e) e)
    out <<- list(a = a, b = b)
  })
  if (inherits(out$a, "error")) { cat(sprintf("%-70s -> refused: %s\n", label, conditionMessage(out$a))); return(invisible()) }
  sa <- out$a$gene[out$a$significant]; sb <- out$b$gene[out$b$significant]
  cat(sprintf("%-70s tested %5d | naive %4d | sex-adj %4d | overlap %4d (%.1f%% of naive)\n",
              label, nrow(out$a), length(sa), length(sb), length(intersect(sa, sb)), 100 * length(intersect(sa, sb)) / max(1, length(sa))))
}

cat("Variant                                                                | counts at adj.P < 0.05 & |log2FC| > lfc_cut\n")
one_variant("DEFAULT: declared normalized (log2(x+1)), with annotation, lfc 0.5", "normalized", TRUE)
one_variant("declared normalized, NO annotation file (probe level), lfc 0.5", "normalized", FALSE)
one_variant("declared logtransformed (no log2 applied), with annotation, lfc 0.5", "logtransformed", TRUE)
one_variant("declared logtransformed (no log2 applied), NO annotation, lfc 0.5", "logtransformed", FALSE)
one_variant("declared raw counts, with annotation, lfc 0.5", "raw", TRUE)
one_variant("declared normalized, with annotation, lfc 0.1", "normalized", TRUE, 0.1)
one_variant("declared normalized, NO annotation, lfc 0.1", "normalized", FALSE, 0.1)
one_variant("declared normalized, with annotation, lfc 0 (FDR only)", "normalized", TRUE, 0)
one_variant("declared normalized, NO annotation, lfc 0 (FDR only)", "normalized", FALSE, 0)
