## cs2_methylomics.R - Case study 2: GSE71841 differential methylation (SVA + bacon, and plain DMP).
## Run:  cd <ArthOMix app root> && Rscript <this file>
## Drives the app's real module servers headlessly with shiny::testServer():
##   1. mod_methyl_dataset_server  - Methylomics Dataset tab, "Upload your own data" (matrix + sample sheet)
##   2. mod_methyl_dmp_server      - DMP tab "DMP" (plain limma) and tab "SVA" (sva -> limma -> bacon -> BH)
## No statistics are re-implemented. The app sets NO seed on the SVA path (sva's num.sv permutations and
## bacon's Gibbs sampler are stochastic), so this script sets one before each SVA click to be reproducible
## and repeats the run under other seeds to show the run-to-run spread.

.args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", .args[grepl("^--file=", .args)])
source(file.path(dirname(normalizePath(.self)), "00_setup.R"))

cs_header("CS2 Methylomics - GSE71841")
cs_git_state()

MAT   <- "data/examples/methylomics_upload/gse71841_expression_matrix.csv"   # a beta matrix despite the name
SHEET <- "data/examples/methylomics_upload/gse71841_sample_metadata.csv"
cat("md5:\n"); print(tools::md5sum(c(MAT, SHEET)))

PRIMARY_SEED <- 1234L          # script-level choice (the app sets none here)
EXTRA_SEEDS  <- c(1L, 2L, 3L, 4L, 5L)

sheet_raw <- methyl_parse_sample_sheet(SHEET, basename(SHEET))$df
cols <- colnames(sheet_raw)
## Same lookups the Dataset tab's column-mapping selectors default to (mod_methyl_dataset.R, guess_col()).
first_match <- function(cols, terms, fallback) {
  for (t in terms) { h <- cols[tolower(cols) == tolower(t)]; if (length(h)) return(h[1]) }
  for (t in terms) { h <- cols[grepl(t, cols, ignore.case = TRUE)]; if (length(h)) return(h[1]) }
  fallback
}
UPLOAD <- list(
  upload_format = "matrix",
  array_type = "450K",         # NOT the UI default ("EPIC"): GSE71841 is GPL13534 = HumanMethylation450
  input_scale = "beta",        # UI default
  map_id = first_match(cols, c("sample", "sample_id", "id", "geo_accession", "accession"), cols[1]),
  map_group = first_match(cols, c("group", "diagnosis", "phenotype", "disease", "condition", "status"), cols[1]),
  map_sex = first_match(cols, c("sex", "gender"), "(none)"),
  map_batch = first_match(cols, c("batch", "chip", "plate", "slide", "sentrix", "cohort", "dataset"), "(none)")
)
cat("\nDataset-tab upload inputs:\n"); str(UPLOAD)

## ---- 1. Upload through the Dataset tab's server ----
methyl_dataset <- shiny::reactiveValues()
t0 <- Sys.time()
shiny::testServer(mod_methyl_dataset_server, args = list(id = "mds", methyl_dataset = methyl_dataset), {
  session$setInputs(upload_format = UPLOAD$upload_format, array_type = UPLOAD$array_type, input_scale = UPLOAD$input_scale)
  session$setInputs(matrix_file = cs_mkfile(MAT))
  session$setInputs(sheet_file = cs_mkfile(SHEET))
  session$setInputs(map_id = UPLOAD$map_id, map_group = UPLOAD$map_group, map_sex = UPLOAD$map_sex, map_batch = UPLOAD$map_batch)
  session$setInputs(load_btn = 1)
})
ds <- shiny::isolate(shiny::reactiveValuesToList(methyl_dataset))
if (is.null(ds$beta)) stop("The Dataset tab did not load the matrix (methyl_dataset$beta is NULL) - upload was rejected.")
cat(sprintf("\nUpload took %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat(sprintf("Loaded: %s\n  beta: %d probes x %d samples; input_scale = %s; array_type = %s; source_type = %s\n",
            ds$source, nrow(ds$beta), ncol(ds$beta), ds$input_scale, ds$array_type, ds$source_type))
cat(sprintf("  value range %.4g - %.4g; NA cells: %d (%.4f%%); probes with any NA: %d\n",
            min(ds$beta, na.rm = TRUE), max(ds$beta, na.rm = TRUE), sum(is.na(ds$beta)),
            100 * mean(is.na(ds$beta)), sum(rowSums(is.na(ds$beta)) > 0)))
sheet <- ds$sample_sheet
cat("  sample sheet columns: ", paste(colnames(sheet), collapse = ", "), "\n", sep = "")
gs_tab <- table(group = sheet$group, sex = sheet$sex)
cat("\ngroup x sex:\n"); print(addmargins(gs_tab))
ft <- stats::fisher.test(gs_tab)
cat(sprintf("Fisher exact test (two-sided) group vs sex: p = %.6g\n", ft$p.value))
cat("age by group (mean, sd, range):\n")
print(aggregate(age ~ group, data = sheet, FUN = function(x) c(mean = mean(x), sd = sd(x), min = min(x), max = max(x))))
write.csv(as.data.frame.matrix(addmargins(gs_tab)), cs_out("cs2_group_by_sex.csv"))

## What the DMP tab offers as defaults / covariates for this sheet
id_cols <- intersect(c("sample", "Sample", "sample_id", "Sample_ID", "gsm", "GSM"), colnames(sheet))
group_col <- intersect(c("group", "Group", "disease", "Disease"), colnames(sheet))[1]
lv <- sort(unique(as.character(stats::na.omit(sheet[[group_col]]))))
cov_available <- mod_methyl_dmp_covariate_cols(sheet, c(id_cols, group_col))
cat("\nDMP tab defaults: group column = ", group_col, "; reference = ", lv[1], "; comparison = ", lv[2], "\n", sep = "")
cat("Sex choices offered: ", paste(names(mod_methyl_dmp_sex_choices(sheet, mod_methyl_dmp_sex_col(sheet))), collapse = ", "), "\n", sep = "")
cat("Covariates offered (optional, none ticked by default): ", paste(cov_available, collapse = ", "), "\n", sep = "")
cat("Covariates used in this case study: none (default)\n")

summarise_run <- function(r, fdr_col = "fdr", fdr_max = 0.05, dbeta_min = 0) {
  df <- r$df
  sig <- !is.na(df[[fdr_col]]) & df[[fdr_col]] <= fdr_max & abs(df$dbeta) >= dbeta_min   # the tab's own "Significant (FDR + Δβ)" rule
  list(n_tested = r$n_probes_tested, n_before = r$n_probes_before_filter, n_ref = r$n_ref, n_comp = r$n_comp,
       n_sig = sum(sig), n_hyper = sum(sig & df$dbeta > 0), n_hypo = sum(sig & df$dbeta < 0),
       n_sig_strict = sum(!is.na(df[[fdr_col]]) & df[[fdr_col]] < fdr_max),
       n_sig_db002 = sum(sig & abs(df$dbeta) >= 0.02), n_sig_db005 = sum(sig & abs(df$dbeta) >= 0.05),
       n_sig_db010 = sum(sig & abs(df$dbeta) >= 0.10),
       lambda_gc = r$lambda_gc, top = df$cpg[order(df[[fdr_col]], df$p_raw)][1])
}

RES <- list(seeds = list())
methyl_results <- shiny::reactiveValues()
shiny::testServer(mod_methyl_dmp_server, args = list(id = "dmp", methyl_dataset = methyl_dataset, methyl_results = methyl_results), {
  ## ---- 2a. Plain "DMP" tab, defaults ----
  session$setInputs(live_sex = "__all__", live_group_col = group_col, live_ref = lv[1], live_comp = lv[2],
                    live_fdr = 0.05, live_dbeta = 0, live_direction = "any",
                    live_min_valid_pct = 80, live_min_variance = 0, live_snp_filter = FALSE,
                    live_covariates = character(0))
  t1 <- Sys.time()
  session$setInputs(live_run_btn = 1)
  rp <- live_result()
  cat(sprintf("\n[plain DMP tab] %.0f s\n  model: %s (limma moderated t, eBayes); %s; ref %s n=%d, comp %s n=%d\n",
              as.numeric(difftime(Sys.time(), t1, units = "secs")), rp$design_formula, rp$sex_label, rp$ref, rp$n_ref, rp$comp, rp$n_comp))
  cat("  filters: ", paste(c(rp$missing_note, rp$variance_note, rp$snp_note), collapse = " "), "\n", sep = "")
  cat("  normalisation status message: ", rp$norm_status$message, "\n", sep = "")
  sp <- summarise_run(rp)
  cat(sprintf("  probes tested: %d of %d; lambda_GC = %.4f\n  BH FDR <= 0.05: %d (hyper %d / hypo %d); min FDR = %.4g; n raw p < 0.05 = %d\n",
              sp$n_tested, sp$n_before, sp$lambda_gc, sp$n_sig, sp$n_hyper, sp$n_hypo, min(rp$df$fdr, na.rm = TRUE), sum(rp$df$p_raw < 0.05)))
  RES$plain <<- list(df = rp$df, summary = sp, design = rp$design_formula)

  ## ---- 2b. "SVA" tab, defaults ----
  session$setInputs(svalive_sex = "__all__", svalive_group_col = group_col, svalive_ref = lv[1], svalive_comp = lv[2],
                    svalive_fdr = 0.05, svalive_dbeta = 0, svalive_direction = "any",
                    svalive_min_valid_pct = 80, svalive_min_variance = 0, svalive_snp_filter = FALSE,
                    svalive_covariates = character(0))
  click <- 0L
  run_sva <- function(seed) {
    set.seed(seed)
    click <<- click + 1L
    t1 <- Sys.time()
    session$setInputs(svalive_run_btn = click)
    r <- svalive_result()
    s <- summarise_run(r)
    cat(sprintf("  [SVA tab, seed %d] %.0f s | n_sv = %d | lambda before bacon = %.4f | bacon inflation = %.4f, bias = %.4f | FDR<=0.05: %d (hyper %d / hypo %d) | top: %s\n",
                seed, as.numeric(difftime(Sys.time(), t1, units = "secs")), r$n_sv, r$lambda_gc, r$lambda_bacon, r$bias_bacon,
                s$n_sig, s$n_hyper, s$n_hypo, s$top))
    list(r = r, s = s)
  }
  cat("\n[SVA tab] seed sensitivity (the app itself sets no seed on this path):\n")
  for (sd in EXTRA_SEEDS) {
    x <- run_sva(sd)
    RES$seeds[[as.character(sd)]] <<- data.frame(
      seed = sd, n_sv = x$r$n_sv, lambda_gc = x$r$lambda_gc, bacon_inflation = x$r$lambda_bacon, bacon_bias = x$r$bias_bacon,
      n_sig = x$s$n_sig, n_hyper = x$s$n_hyper, n_hypo = x$s$n_hypo, top_cpg = x$s$top, stringsAsFactors = FALSE)
    RES$seed_sig[[as.character(sd)]] <<- x$r$df$cpg[!is.na(x$r$df$fdr) & x$r$df$fdr <= 0.05]
  }
  cat("\n[SVA tab] PRIMARY run:\n")
  x <- run_sva(PRIMARY_SEED)
  r <- x$r; s <- x$s
  RES$seeds[[as.character(PRIMARY_SEED)]] <<- data.frame(
    seed = PRIMARY_SEED, n_sv = r$n_sv, lambda_gc = r$lambda_gc, bacon_inflation = r$lambda_bacon, bacon_bias = r$bias_bacon,
    n_sig = s$n_sig, n_hyper = s$n_hyper, n_hypo = s$n_hypo, top_cpg = s$top, stringsAsFactors = FALSE)
  RES$seed_sig[[as.character(PRIMARY_SEED)]] <<- r$df$cpg[!is.na(r$df$fdr) & r$df$fdr <= 0.05]
  cat(sprintf("  model: %s (limma moderated t, eBayes; bacon-corrected; BH)\n  %s; ref %s n=%d, comp %s n=%d; covariates: %s\n",
              r$design_formula, r$sex_label, r$ref, r$n_ref, r$comp, r$n_comp,
              if (length(r$covariates)) paste(r$covariates, collapse = ", ") else "(none)"))
  cat("  filters: ", paste(c(r$missing_note, r$variance_note, r$snp_note), collapse = " "), "\n", sep = "")
  cat(sprintf("  probes tested: %d of %d\n", r$n_probes_tested, r$n_probes_before_filter))
  RES$sva <<- list(df = r$df, summary = s, n_sv = r$n_sv, lambda_gc = r$lambda_gc, lambda_bacon = r$lambda_bacon,
                    bias_bacon = r$bias_bacon, design = r$design_formula, anno_ok = r$anno_ok)
  ## the app's own volcano for this tab (y axis = -log10 of bacon FDR)
  p_app <- mod_methyl_dmp_volcano(r$df, "dbeta", "fdr", "Δβ", input$svalive_fdr, input$svalive_dbeta)
  ggplot2::ggsave(cs_out("cs2_volcano_app_helper_fdr_axis.png"), plot = p_app, width = 7, height = 6, dpi = 300, bg = "white")
  ## what the app publishes for Cross-Omics (latest DMP run this session = this SVA run)
  RES$published <<- list(dmp = methyl_results$dmp, dmp_table = methyl_results$dmp_table)
})

## ---- Tables ----
sva <- RES$sva$df; plain <- RES$plain$df
stopifnot(identical(RES$published$dmp_table, sva))
saveRDS(RES$published, cs_out("cs2_methyl_results_published.rds"))            # input to CS3 (live-session path)
data.table::fwrite(sva, cs_out("cs2_dmp_sva_bacon_all_probes.csv.gz"))
data.table::fwrite(plain, cs_out("cs2_dmp_plain_all_probes.csv.gz"))
sig <- sva[!is.na(sva$fdr) & sva$fdr <= 0.05, ]
sig <- sig[order(sig$fdr, sig$p_bacon), ]
write.csv(sig, cs_out("cs2_dmp_sva_bacon_fdr05.csv"), row.names = FALSE)
seeds_df <- do.call(rbind, RES$seeds); rownames(seeds_df) <- NULL
prim <- RES$seed_sig[[as.character(PRIMARY_SEED)]]
seeds_df$n_shared_with_primary <- vapply(as.character(seeds_df$seed), function(k) length(intersect(RES$seed_sig[[k]], prim)), integer(1))
write.csv(seeds_df, cs_out("cs2_sva_seed_sensitivity.csv"), row.names = FALSE)

cs_header("CS2 summary (SVA tab, primary seed)")
s <- RES$sva$summary
cat(sprintf("n samples analysed: %d (%s %d / %s %d)\n", s$n_ref + s$n_comp, lv[1], s$n_ref, lv[2], s$n_comp))
cat(sprintf("Probes in upload: %d ; tested after the engine's filters: %d\n", nrow(ds$beta), s$n_tested))
cat(sprintf("Surrogate variables: %d\n", RES$sva$n_sv))
cat(sprintf("Genomic inflation lambda before bacon (from limma p): %.4f\n", RES$sva$lambda_gc))
cat(sprintf("bacon inflation: %.4f ; bacon bias: %.4f\n", RES$sva$lambda_bacon, RES$sva$bias_bacon))
cat(sprintf("lambda recomputed on bacon p-values (app's mod_methyl_lambda_gc): %.4f\n", mod_methyl_lambda_gc(sva$p_bacon)))
cat(sprintf("DMPs at bacon BH FDR <= 0.05 (tab rule, |dbeta| >= 0): %d (hyper %d / hypo %d); strict '< 0.05': %d\n",
            s$n_sig, s$n_hyper, s$n_hypo, s$n_sig_strict))
cat(sprintf("  of these with |dbeta| >= 0.02 (Cross-Omics default): %d ; >= 0.05: %d ; >= 0.10: %d\n", s$n_sig_db002, s$n_sig_db005, s$n_sig_db010))
cat(sprintf("  min bacon FDR = %.4g ; n with gene annotation among significant: %d\n", min(sva$fdr, na.rm = TRUE), sum(!is.na(sig$gene))))
cat(sprintf("Gene annotation available (450K manifest): %s ; CpGs with a gene: %d of %d\n", RES$sva$anno_ok, sum(!is.na(sva$gene)), nrow(sva)))
sp <- RES$plain$summary
cat(sprintf("\nPlain DMP tab for comparison: tested %d ; lambda_GC %.4f ; BH FDR <= 0.05: %d (hyper %d / hypo %d)\n",
            sp$n_tested, sp$lambda_gc, sp$n_sig, sp$n_hyper, sp$n_hypo))
cat(sprintf("Overlap plain-FDR05 vs SVA-bacon-FDR05: %d\n",
            length(intersect(plain$cpg[!is.na(plain$fdr) & plain$fdr <= 0.05], sig$cpg))))

cat("\nSeed sensitivity of the SVA tab (app sets no seed):\n"); print(seeds_df, row.names = FALSE, digits = 5)

top10 <- head(sva[order(sva$fdr, sva$p_bacon), c("cpg", "gene", "chr", "pos", "dbeta", "ref_mean_beta", "comp_mean_beta", "t", "p_raw", "p_bacon", "fdr", "direction")], 10)
cat("\nTop 10 CpGs (SVA tab, by bacon FDR then bacon p):\n"); print(top10, row.names = FALSE, digits = 4)
write.csv(top10, cs_out("cs2_top10_sva_bacon.csv"), row.names = FALSE)
top10p <- head(plain[order(plain$fdr, plain$p_raw), c("cpg", "gene", "dbeta", "p_raw", "fdr")], 10)
cat("\nTop 10 CpGs (plain DMP tab):\n"); print(top10p, row.names = FALSE, digits = 4)

summary_df <- data.frame(
  metric = c("n_samples", "n_ref_HC", "n_comp_RA", "probes_uploaded", "probes_tested", "n_surrogate_variables",
             "lambda_gc_before_bacon", "bacon_inflation", "bacon_bias", "dmp_fdr05", "dmp_fdr05_hyper", "dmp_fdr05_hypo",
             "dmp_fdr05_absdbeta_ge_0.02", "dmp_fdr05_absdbeta_ge_0.05", "dmp_fdr05_absdbeta_ge_0.10", "top_cpg",
             "plain_tab_lambda_gc", "plain_tab_dmp_fdr05", "primary_seed"),
  value = c(s$n_ref + s$n_comp, s$n_ref, s$n_comp, nrow(ds$beta), s$n_tested, RES$sva$n_sv,
            signif(RES$sva$lambda_gc, 6), signif(RES$sva$lambda_bacon, 6), signif(RES$sva$bias_bacon, 6), s$n_sig, s$n_hyper, s$n_hypo,
            s$n_sig_db002, s$n_sig_db005, s$n_sig_db010, s$top, signif(sp$lambda_gc, 6), sp$n_sig, PRIMARY_SEED),
  stringsAsFactors = FALSE)
write.csv(summary_df, cs_out("cs2_summary.csv"), row.names = FALSE)

## ---- Figure: volcano, delta-beta vs -log10(bacon p) ----
pd <- sva
pd$status <- ifelse(!is.na(pd$fdr) & pd$fdr <= 0.05, ifelse(pd$dbeta > 0, "Hypermethylated in RA (FDR < 0.05)", "Hypomethylated in RA (FDR < 0.05)"), "Not significant")
pd$status <- factor(pd$status, levels = c("Hypermethylated in RA (FDR < 0.05)", "Hypomethylated in RA (FDR < 0.05)", "Not significant"))
pd$y <- -log10(pmax(pd$p_bacon, .Machine$double.xmin))
pd <- pd[order(pd$status == "Not significant", decreasing = TRUE), ]
lab <- head(sig, 10); lab$y <- -log10(pmax(lab$p_bacon, .Machine$double.xmin))
lab$label <- ifelse(!is.na(lab$gene) & nzchar(lab$gene), sprintf("%s (%s)", lab$cpg, lab$gene), lab$cpg)
p_cut <- if (nrow(sig)) max(sig$p_bacon) else NA_real_
vol <- ggplot(pd, aes(x = dbeta, y = y, color = status)) +
  geom_point(aes(size = status), alpha = 0.6) +
  scale_color_manual(values = c("Hypermethylated in RA (FDR < 0.05)" = ARTHOMIX_COLORS$red,
                                "Hypomethylated in RA (FDR < 0.05)" = ARTHOMIX_COLORS$blue, "Not significant" = "#B8BEC8"),
                     name = NULL, drop = FALSE) +
  scale_size_manual(values = c(1.3, 1.3, 0.4), guide = "none", drop = FALSE) +
  { if (is.finite(p_cut)) geom_hline(yintercept = -log10(p_cut), linetype = "dashed", linewidth = 0.4, color = "#8A929C") } +
  ggrepel::geom_text_repel(data = lab, aes(x = dbeta, y = y, label = label), inherit.aes = FALSE, size = 2.9,
                           color = "#1A1A1A", segment.size = 0.3, max.overlaps = 30, min.segment.length = 0) +
  labs(x = expression(Delta * beta ~ "(RA - HC)"), y = expression(-log[10] ~ "(bacon-corrected " * italic(P) * ")"),
       subtitle = sprintf("GSE71841, %s CpGs, %d surrogate variable(s); %s CpGs at bacon FDR < 0.05 (%d hyper / %d hypo)",
                          format(nrow(pd), big.mark = ","), RES$sva$n_sv, format(s$n_sig, big.mark = ","), s$n_hyper, s$n_hypo)) +
  theme_classic(base_size = 13) +
  theme(legend.position = "top", legend.text = element_text(size = 9.5), plot.subtitle = element_text(size = 9.5),
        axis.title = element_text(face = "bold"), plot.margin = ggplot2::margin(12, 16, 10, 10)) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
ggsave(cs_out("cs2_volcano_dbeta_vs_bacon_p.png"), plot = vol, width = 7.5, height = 6, dpi = 300, bg = "white")
cat("\nFigures written.\n")

cs_header("Session")
cs_versions(c("limma", "sva", "bacon", "matrixStats", "IlluminaHumanMethylation450kanno.ilmn12.hg19", "shiny", "data.table", "ggplot2"))
cat(sprintf("Seeds: primary %d; extra %s (set by this script; the app sets none on the SVA/bacon path)\n",
            PRIMARY_SEED, paste(EXTRA_SEEDS, collapse = ", ")))
cat("Finished: ", format(Sys.time()), "\n", sep = "")
