## R/crossomics/functions/integration/crossomics_integration_helpers.R
## Data-processing logic for "Expression and Methylation": column auto-detection, gene-level joins.

CX_FIELD_PATTERNS <- list(
  gene = c("^gene[_ .]?symbol$", "^hgnc[_ .]?symbol$", "^symbol$", "^gene[_ .]?name$",
           "^gene$", "^genes$", "^gene[_ .]?id$", "^geneid$",
           "^ucsc[_ .]?refgene[_ .]?name$", "^overlapping[_ .]?genes?$"),
  cpg = c("^cpg[_ .]?id$", "^cpg$", "^probe[_ .]?id$", "^probeid$", "^probe$", "^illumina[_ .]?id$"),
  log2fc = c("^log2[_ .]?fc$", "^log2fc$", "^logfc$", "^log[_ .]?fold[_ .]?change$",
             "^fold[_ .]?change$", "^log2[_ .]?fold[_ .]?change$", "^lfc$"),
  dbeta = c("^delta[_ .]?beta$", "^dbeta$", "^d[_ .]?beta$", "^meandiff$", "^mean[_ .]?diff$",
            "^beta[_ .]?diff(erence)?$", "^methylation[_ .]?change$", "^methylation[_ .]?difference$"),
  beta = c("^beta$", "^beta[_ .]?value$", "^methylation[_ .]?beta$", "^avg[_ .]?beta$"),
  pvalue = c("^p[_ .]?value$", "^pval$", "^p[_ .]?val$", "^pvalue$", "^p\\.value$",
             "^stouffer$", "^p[_ .]?bacon$"),
  fdr = c("^fdr$", "^adj\\.?p\\.?val$", "^adjusted[_ .]?p[_ .]?value$", "^padj$",
          "^q[_ .]?value$", "^qval$", "^significance$", "^fdr[_ .]?bacon$",
          "^dmr[_ .]?fdr$", "^min[_ .]?smoothed[_ .]?fdr$"),
  chr = c("^chr(omosome)?$", "^seqnames$"),
  pos = c("^pos(ition)?$", "^start$", "^bp$", "^coordinate$"),
  end = c("^end$"),
  n_cpgs = c("^no\\.?cpgs?$", "^n[_ .]?cpgs?$", "^num[_ .]?cpgs?$", "^ncpg$"),
  region_id = c("^dmr[_ .]?id$", "^region[_ .]?id$"),
  region = c("^region$", "^feature$", "^genomic[_ .]?region$",
             "^ucsc[_ .]?refgene[_ .]?group$", "^annotation$"),
  island = c("^cpg[_ .]?island$", "^island$", "^relation[_ .]?to[_ .]?island$",
             "^relation[_ .]?to[_ .]?ucsc[_ .]?cpg[_ .]?island$", "^island[_ .]?context$",
             "^ucsc[_ .]?cpg[_ .]?island$"),
  sample_id = c("^sample[_ .]?id$", "^sample$", "^sample[_ .]?name$", "^id$")
)

CX_EXPRESSION_FIELDS <- c("gene", "log2fc", "pvalue", "fdr", "sample_id")
CX_METHYLATION_FIELDS <- c("cpg", "gene", "dbeta", "beta", "pvalue", "fdr", "chr", "pos",
                            "end", "n_cpgs", "region_id", "region", "island", "sample_id")

cx_match_column <- function(cols, patterns, exclude = character(0)) {
  cols_lower <- tolower(trimws(cols))
  candidates <- setdiff(cols, exclude)
  candidates_lower <- tolower(trimws(candidates))
  for (p in patterns) {
    hit <- grep(p, candidates_lower, perl = TRUE)
    if (length(hit) >= 1) return(candidates[hit[1]])
  }
  NA_character_
}

cx_detect_columns <- function(df, kind = c("expression", "methylation")) {
  kind <- match.arg(kind)
  fields <- if (kind == "expression") CX_EXPRESSION_FIELDS else CX_METHYLATION_FIELDS
  cols <- colnames(df)
  detected <- character(0)
  claimed <- character(0)
  for (f in fields) {
    hit <- cx_match_column(cols, CX_FIELD_PATTERNS[[f]], exclude = claimed)
    detected[f] <- hit
    if (!is.na(hit)) claimed <- c(claimed, hit)
  }
  detected
}

CX_NON_SAMPLE_NUMERIC_NAMES <- c("aveexpr", "avgexpr", "t", "b", "z", "score", "statistic",
                                  "n", "n_probes", "nprobe", "logfc_m", "meandiff")

cx_detect_sample_columns <- function(df, mapping) {
  claimed <- unname(mapping[!is.na(mapping)])
  candidates <- setdiff(colnames(df), claimed)
  candidates <- candidates[!tolower(trimws(candidates)) %in% CX_NON_SAMPLE_NUMERIC_NAMES]
  is_num <- vapply(df[candidates], function(x) is.numeric(x) || (is.character(x) && suppressWarnings(!any(is.na(as.numeric(x[!is.na(x) & nzchar(x)]))))), logical(1))
  candidates[is_num]
}

cx_as_numeric_safe <- function(x) suppressWarnings(as.numeric(x))

cx_bind_extra_columns <- function(out, df, mapping) {
  claimed <- unname(mapping[!is.na(mapping)])
  leftover <- setdiff(colnames(df), c(claimed, colnames(out)))
  if (length(leftover) == 0) return(out)
  cbind(out, df[, leftover, drop = FALSE])
}

cx_standardize_expression <- function(df, mapping) {
  if (is.na(mapping["gene"])) return(list(ok = FALSE, error = "No Gene ID/Symbol column selected."))
  if (is.na(mapping["log2fc"])) return(list(ok = FALSE, error = "No log2FC/Fold Change column selected."))
  out <- data.frame(
    gene = repair_excel_date_gene_symbols(trimws(as.character(df[[mapping["gene"]]])))$ids,
    log2fc = cx_as_numeric_safe(df[[mapping["log2fc"]]]),
    pvalue = if (!is.na(mapping["pvalue"])) cx_as_numeric_safe(df[[mapping["pvalue"]]]) else NA_real_,
    fdr = if (!is.na(mapping["fdr"])) cx_as_numeric_safe(df[[mapping["fdr"]]]) else NA_real_,
    stringsAsFactors = FALSE
  )
  out <- cx_bind_extra_columns(out, df, mapping)
  out <- out[nzchar(out$gene) & !is.na(out$gene), , drop = FALSE]
  if (nrow(out) == 0) return(list(ok = FALSE, error = "No valid gene rows after standardization."))
  out <- cx_dedup_by_gene(out)
  list(ok = TRUE, df = out)
}

cx_dedup_by_gene <- function(df) {
  if (!any(duplicated(df$gene))) return(df)
  rows <- lapply(split(seq_len(nrow(df)), df$gene), function(idx) {
    sub <- df[idx, , drop = FALSE]
    pick <- if (!all(is.na(sub$fdr))) which.min(sub$fdr) else if (!all(is.na(sub$pvalue))) which.min(sub$pvalue) else 1L
    sub[pick, , drop = FALSE]
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

cx_region_bucket <- function(region_raw) {
  r <- tolower(trimws(as.character(region_raw)))
  dplyr::case_when(
    is.na(r) | !nzchar(r) ~ NA_character_,
    grepl("tss|promoter|5'utr|5utr|1stexon|upstream", r) ~ "Promoter",
    grepl("body|exon|intron|3'utr|3utr|exonbnd|gene[_ ]?body", r) ~ "Gene body",
    TRUE ~ "Other"
  )
}

CX_REGION_FINE_VOCAB <- c("TSS200", "TSS1500", "5'UTR", "1stExon", "Body", "3'UTR", "ExonBnd")

cx_region_fine <- function(region_raw) {
  r <- as.character(region_raw)
  first <- vapply(strsplit(r, "[;,]"), function(x) if (length(x) == 0) NA_character_ else x[1], character(1))
  first <- trimws(first)
  ifelse(is.na(first) | !nzchar(first), NA_character_, first)
}

CX_ISLAND_VOCAB <- c("Island", "N_Shore", "S_Shore", "N_Shelf", "S_Shelf", "OpenSea")

cx_standardize_methylation <- function(df, mapping) {
  has_cpg <- !is.na(mapping["cpg"])
  has_gene <- !is.na(mapping["gene"])
  if (!has_gene) return(list(ok = FALSE, error = "No Gene Symbol column selected (required to join with expression)."))
  dbeta_col <- mapping["dbeta"]
  beta_col <- mapping["beta"]
  if (is.na(dbeta_col)) {
    ## Beta-only files are refused outright rather than accepted with an all-NA Δβ.
    return(list(ok = FALSE, error = if (is.na(beta_col))
      "No Δβ (methylation change) column selected."
    else
      "Only a beta-value column was found. A Δβ (methylation change, e.g. delta_beta / meandiff) column is required - beta values alone aren't enough."))
  }
  out <- data.frame(
    cpg = if (has_cpg) as.character(df[[mapping["cpg"]]]) else paste0("row", seq_len(nrow(df))),
    gene = trimws(as.character(df[[mapping["gene"]]])),
    dbeta = if (!is.na(dbeta_col)) cx_as_numeric_safe(df[[dbeta_col]]) else NA_real_,
    pvalue = if (!is.na(mapping["pvalue"])) cx_as_numeric_safe(df[[mapping["pvalue"]]]) else NA_real_,
    fdr = if (!is.na(mapping["fdr"])) cx_as_numeric_safe(df[[mapping["fdr"]]]) else NA_real_,
    chr = if (!is.na(mapping["chr"])) as.character(df[[mapping["chr"]]]) else NA_character_,
    pos = if (!is.na(mapping["pos"])) cx_as_numeric_safe(df[[mapping["pos"]]]) else NA_real_,
    end = if (!is.na(mapping["end"])) cx_as_numeric_safe(df[[mapping["end"]]]) else NA_real_,
    n_cpgs = if (!is.na(mapping["n_cpgs"])) cx_as_numeric_safe(df[[mapping["n_cpgs"]]]) else NA_real_,
    region_id = if (!is.na(mapping["region_id"])) as.character(df[[mapping["region_id"]]]) else NA_character_,
    region_raw = if (!is.na(mapping["region"])) as.character(df[[mapping["region"]]]) else NA_character_,
    island_context = if (!is.na(mapping["island"])) as.character(df[[mapping["island"]]]) else NA_character_,
    stringsAsFactors = FALSE
  )
  out$region <- cx_region_bucket(out$region_raw)
  out$region_fine <- cx_region_fine(out$region_raw)
  out <- cx_bind_extra_columns(out, df, mapping)
  out <- out[nzchar(out$gene) & !is.na(out$gene), , drop = FALSE]
  if (nrow(out) == 0) return(list(ok = FALSE, error = "No valid gene rows after standardization."))
  list(ok = TRUE, df = out)
}

CX_AGGREGATION_METHODS <- c(
  "mean" = "Mean Δβ across CpGs; gene p-value: Simes",
  "median" = "Median Δβ across CpGs; gene p-value: Simes",
  "min_fdr" = "CpG with the smallest FDR",
  "max_abs_dbeta" = "CpG with the largest |Δβ|",
  "promoter_only" = "Promoter CpGs only (mean Δβ; gene p-value: Simes)",
  "gene_body_only" = "Gene-body CpGs only (mean Δβ; gene p-value: Simes)",
  "promoter_and_body" = "Promoter + gene-body CpGs (mean Δβ; gene p-value: Simes)"
)

CX_SIMES_NOTE <- "Gene-level p-value: Simes combination of the gene's CpG p-values (valid under positive dependence between CpGs), then BH across genes. A gene is called significantly methylated only if at least one of its CpGs has its own FDR below the methylation FDR threshold."

## Simes combined p-value: min over ranks of p_(i) * n / i. Valid for positively dependent tests
## (CpGs of one gene are correlated, so Stouffer/Fisher, which assume independence, are anti-conservative).
cx_simes_p <- function(p) {
  p <- p[!is.na(p)]
  if (length(p) == 0) return(NA_real_)
  p_sorted <- sort(p)
  min(1, min(p_sorted * length(p_sorted) / seq_along(p_sorted)))
}

## TRUE when a DMP/DEG p-value column looks pre-filtered (no p-value at or above 0.5): BH over such a table is not valid.
cx_pvalues_look_prefiltered <- function(p, cutoff = 0.5) {
  p <- suppressWarnings(as.numeric(p)); p <- p[!is.na(p)]
  length(p) > 0 && max(p) < cutoff
}
CX_PREFILTERED_WARNING <- "The methylation (DMP) table looks pre-filtered: its largest p-value is below 0.5. FDR (Benjamini-Hochberg) computed over a filtered table is not valid and gene-level methylation significance will be over-stated. Supply the full, unfiltered DMP table."

cx_cpg_level_table <- function(meth_std, meth_thresh, meth_fdr_thresh) {
  df <- meth_std
  df$methylation_direction <- ifelse(is.na(df$dbeta), NA_character_, ifelse(df$dbeta > 0, "Hyper", "Hypo"))
  df$sig_cpg <- !is.na(df$dbeta) & !is.na(df$fdr) & df$fdr < meth_fdr_thresh & abs(df$dbeta) >= meth_thresh
  keep_cols <- c("gene", "cpg", "region_raw", "region", "region_fine", "island_context",
                 "dbeta", "pvalue", "fdr", "methylation_direction", "sig_cpg", "chr", "pos")
  df[, intersect(keep_cols, colnames(df)), drop = FALSE]
}

cx_cpg_counts_per_gene <- function(cpg_level_df) {
  d <- cpg_level_df
  genes <- unique(d$gene)
  gene_f <- factor(d$gene, levels = genes)
  sig <- d$sig_cpg %in% TRUE
  hyper <- !is.na(d$dbeta) & d$dbeta > 0
  hypo <- !is.na(d$dbeta) & d$dbeta < 0

  region_tab <- table(gene_f, factor(d$region_fine, levels = CX_REGION_FINE_VOCAB))
  island_tab <- table(gene_f, factor(d$island_context, levels = CX_ISLAND_VOCAB))
  primary_idx <- max.col(region_tab, ties.method = "first")
  primary_region <- ifelse(rowSums(region_tab) == 0, NA_character_, colnames(region_tab)[primary_idx])

  data.frame(
    gene = genes,
    n_cpg_total = as.integer(table(gene_f)[genes]),
    n_cpg_unique = as.integer(tapply(d$cpg, gene_f, function(x) length(unique(x)))[genes]),
    n_cpg_significant = as.integer(tapply(sig, gene_f, sum)[genes]),
    n_cpg_hyper_sig = as.integer(tapply(sig & hyper, gene_f, sum)[genes]),
    n_cpg_hypo_sig = as.integer(tapply(sig & hypo, gene_f, sum)[genes]),
    n_cpg_hyper_all = as.integer(tapply(hyper, gene_f, sum)[genes]),
    n_cpg_hypo_all = as.integer(tapply(hypo, gene_f, sum)[genes]),
    n_tss200 = as.integer(region_tab[genes, "TSS200"]), n_tss1500 = as.integer(region_tab[genes, "TSS1500"]),
    n_5utr = as.integer(region_tab[genes, "5'UTR"]), n_1stexon = as.integer(region_tab[genes, "1stExon"]),
    n_body = as.integer(region_tab[genes, "Body"]), n_3utr = as.integer(region_tab[genes, "3'UTR"]),
    n_promoter_region = as.integer(tapply(d$region %in% "Promoter", gene_f, sum)[genes]),
    n_gene_body_region = as.integer(tapply(d$region %in% "Gene body", gene_f, sum)[genes]),
    n_island = as.integer(island_tab[genes, "Island"]),
    n_shore = as.integer(island_tab[genes, "N_Shore"]) + as.integer(island_tab[genes, "S_Shore"]),
    n_shelf = as.integer(island_tab[genes, "N_Shelf"]) + as.integer(island_tab[genes, "S_Shelf"]),
    n_open_sea = as.integer(island_tab[genes, "OpenSea"]),
    primary_region = primary_region,
    stringsAsFactors = FALSE, row.names = NULL
  )
}

cx_aggregate_methylation <- function(meth_std, method = "mean", meth_thresh = 0.10, meth_fdr_thresh = 0.05) {
  cpg_level <- cx_cpg_level_table(meth_std, meth_thresh, meth_fdr_thresh)
  df <- meth_std
  if (method %in% c("promoter_only", "gene_body_only", "promoter_and_body")) {
    keep <- switch(method,
      promoter_only = df$region == "Promoter",
      gene_body_only = df$region == "Gene body",
      promoter_and_body = df$region %in% c("Promoter", "Gene body")
    )
    keep[is.na(keep)] <- FALSE
    df <- df[keep, , drop = FALSE]
    if (nrow(df) == 0) {
      return(list(ok = FALSE, error = "No CpGs remain after filtering to the selected methylation region - check that your Region column/mapping is populated."))
    }
  }
  agg_fun <- switch(method,
    mean = , promoter_only = , gene_body_only = , promoter_and_body = "mean",
    median = "median",
    min_fdr = "min_fdr",
    max_abs_dbeta = "max_abs_dbeta"
  )
  ## per-CpG FDR available in the input? (n_cpg_sig is NA, and not enforced, when it is not)
  has_cpg_fdr <- "fdr" %in% colnames(df) && any(!is.na(df$fdr))
  by_gene <- split(seq_len(nrow(df)), df$gene)
  rows <- lapply(names(by_gene), function(g) {
    idx <- by_gene[[g]]
    sub <- df[idx, , drop = FALSE]
    pick <- switch(agg_fun,
      mean = ,
      median = NULL,
      min_fdr = which.min(ifelse(is.na(sub$fdr), Inf, sub$fdr)),
      max_abs_dbeta = which.max(ifelse(is.na(sub$dbeta), -Inf, abs(sub$dbeta)))
    )
    if (is.null(pick)) {
      f <- if (agg_fun == "mean") mean else stats::median
      dbeta_v <- f(sub$dbeta, na.rm = TRUE)
      ## B-018: Simes, not Stouffer - CpGs of one gene are correlated. Direction = sign of the aggregated dbeta.
      pvalue_v <- cx_simes_p(sub$pvalue)
      fdr_v <- NA_real_
      cpg_v <- paste(sub$cpg, collapse = ";")
      chr_v <- sub$chr[1]; pos_v <- sub$pos[1]; region_v <- sub$region[1]
    } else {
      dbeta_v <- sub$dbeta[pick]; fdr_v <- sub$fdr[pick]; pvalue_v <- sub$pvalue[pick]
      cpg_v <- sub$cpg[pick]; chr_v <- sub$chr[pick]; pos_v <- sub$pos[pick]; region_v <- sub$region[pick]
    }
    data.frame(gene = g, dbeta = dbeta_v, pvalue = pvalue_v, fdr = fdr_v,
               chr = chr_v, pos = pos_v, region = region_v %||% NA_character_,
               n_probes = length(idx), cpg = cpg_v,
               n_cpg_sig = if (has_cpg_fdr) sum(!is.na(sub$fdr) & sub$fdr < meth_fdr_thresh) else NA_integer_,
               dbeta_mean = mean(sub$dbeta, na.rm = TRUE), dbeta_median = stats::median(sub$dbeta, na.rm = TRUE),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (agg_fun %in% c("mean", "median")) {
    out$fdr <- stats::p.adjust(out$pvalue, method = "BH")
  }
  out$dbeta[is.infinite(out$dbeta)] <- NA_real_
  out$fdr[is.infinite(out$fdr)] <- NA_real_
  out$pvalue[is.infinite(out$pvalue)] <- NA_real_
  out$dbeta_mean[is.nan(out$dbeta_mean) | is.infinite(out$dbeta_mean)] <- NA_real_
  out$dbeta_median[is.nan(out$dbeta_median) | is.infinite(out$dbeta_median)] <- NA_real_

  counts <- cx_cpg_counts_per_gene(cpg_level)
  out <- merge(out, counts, by = "gene", all.x = TRUE)

  note <- sprintf(
    "%s (%s CpGs across %s genes; %s gene(s) had more than one CpG mapped).",
    CX_AGGREGATION_METHODS[[method]] %||% method,
    format(nrow(df), big.mark = ","), format(nrow(out), big.mark = ","),
    format(sum(out$n_probes > 1), big.mark = ",")
  )
  if (agg_fun %in% c("mean", "median")) note <- paste(note, CX_SIMES_NOTE)
  prefiltered <- cx_pvalues_look_prefiltered(meth_std$pvalue)
  list(ok = TRUE, df = out, note = note, cpg_level = cpg_level,
       prefiltered = prefiltered, warning = if (prefiltered) CX_PREFILTERED_WARNING else NULL)
}

CX_CATEGORY_LABELS <- c(
  "Hyper + Down" = "Potential methylation-associated repression",
  "Hypo + Up" = "Potential methylation-associated activation",
  "Hyper + Up" = "Concordant-direction / potentially noncanonical association",
  "Hypo + Down" = "Concordant-direction / potentially noncanonical association",
  "Not significant" = "No integrated signal at the current thresholds"
)

CX_CATEGORY_ORDER <- c("Hyper + Down", "Hypo + Up", "Hyper + Up", "Hypo + Down", "Not significant")

CX_CATEGORY_COLORS <- c(
  "Hyper + Down" = ARTHOMIX_COLORS$red,
  "Hypo + Up" = ARTHOMIX_COLORS$blue,
  "Hyper + Up" = ARTHOMIX_COLORS$orange,
  "Hypo + Down" = ARTHOMIX_COLORS$violet,
  "Not significant" = ARTHOMIX_COLORS$ink_muted
)

CX_FILTER_CHOICES <- c(
  "All genes" = "All",
  "Hyper + Down" = "Hyper + Down", "Hypo + Up" = "Hypo + Up",
  "Hyper + Up" = "Hyper + Up", "Hypo + Down" = "Hypo + Down",
  "Not significant" = "Not significant",
  "Significant in both" = "sig_both",
  "Significant expression only" = "sig_expr_only",
  "Significant methylation only" = "sig_meth_only",
  "Significant correlation only" = "sig_cor_only"
)

## `meth_effect_col`: the column holding the methylation effect that `meth_thresh` applies to and that sets
## the Hyper/Hypo direction. Cross-Omics tables carry a real delta-beta in `dbeta` (the default); the
## Multi-Omics Gene-CpG mapping passes "delta_M" (M-value difference) instead of mislabelling it as dbeta.
## When the joined table has `n_cpg_sig` (from cx_aggregate_methylation(); CpGs with their own FDR below the
## threshold), a gene is significantly methylated only if n_cpg_sig >= 1 (not enforced where it is NA).
cx_classify <- function(joined, expr_thresh, expr_fdr_thresh, meth_thresh, meth_fdr_thresh, meth_effect_col = "dbeta") {
  df <- joined
  eff <- df[[meth_effect_col]]
  if (is.null(eff)) stop(sprintf("cx_classify: methylation effect column '%s' not found.", meth_effect_col))
  df$sig_expression <- !is.na(df$log2fc) & !is.na(df$expr_fdr) &
    df$expr_fdr < expr_fdr_thresh & abs(df$log2fc) >= expr_thresh
  df$sig_methylation <- !is.na(eff) & !is.na(df$meth_fdr) &
    df$meth_fdr < meth_fdr_thresh & abs(eff) >= meth_thresh
  if ("n_cpg_sig" %in% colnames(df)) {
    df$sig_methylation <- df$sig_methylation & (is.na(df$n_cpg_sig) | df$n_cpg_sig >= 1)
  }
  df$expression_direction <- ifelse(is.na(df$log2fc), NA_character_, ifelse(df$log2fc > 0, "Upregulated", "Downregulated"))
  df$methylation_direction <- ifelse(is.na(eff), NA_character_, ifelse(eff > 0, "Hyper", "Hypo"))
  both <- df$sig_expression & df$sig_methylation
  df$category <- "Not significant"
  df$category[both & eff > 0 & df$log2fc < 0] <- "Hyper + Down"
  df$category[both & eff < 0 & df$log2fc > 0] <- "Hypo + Up"
  df$category[both & eff > 0 & df$log2fc > 0] <- "Hyper + Up"
  df$category[both & eff < 0 & df$log2fc < 0] <- "Hypo + Down"
  df$category <- factor(df$category, levels = CX_CATEGORY_ORDER)
  df$category_label <- CX_CATEGORY_LABELS[as.character(df$category)]
  df
}

CX_EVIDENCE_LEVELS <- c("Strong candidate", "Moderate candidate", "Expression-only",
                        "Methylation-only", "Discordant", "Insufficient evidence")

CX_EVIDENCE_DESCRIPTIONS <- c(
  "Strong candidate" = "Significant in both layers, inverse direction, and a significant negative sample-level methylation-expression correlation.",
  "Moderate candidate" = "Significant in both layers with an inverse direction, but sample-level correlation is unavailable or not significant.",
  "Expression-only" = "Significant in expression only - no significant methylation evidence at the current thresholds.",
  "Methylation-only" = "Significant in methylation only - no significant expression evidence at the current thresholds.",
  "Discordant" = "Significant in both layers, but the direction does not fit the simple inverse (methylation-expression) model.",
  "Insufficient evidence" = "Not significant in either layer at the current thresholds, or a required value is missing."
)

cx_classify_evidence <- function(classified_df, has_correlation = FALSE, meth_effect_col = "dbeta") {
  df <- classified_df
  eff <- df[[meth_effect_col]]
  if (is.null(eff)) stop(sprintf("cx_classify_evidence: methylation effect column '%s' not found.", meth_effect_col))
  both_sig <- df$sig_expression & df$sig_methylation
  inverse_dir <- (!is.na(eff) & !is.na(df$log2fc)) & ((eff > 0 & df$log2fc < 0) | (eff < 0 & df$log2fc > 0))
  neg_cor_sig <- if (isTRUE(has_correlation) && "correlation_r" %in% colnames(df)) {
    !is.na(df$correlation_r) & df$correlation_r < 0 & !is.na(df$correlation_fdr) & df$correlation_fdr < 0.05
  } else {
    rep(FALSE, nrow(df))
  }
  ev <- rep("Insufficient evidence", nrow(df))
  ev[df$sig_expression %in% TRUE & !(df$sig_methylation %in% TRUE)] <- "Expression-only"
  ev[!(df$sig_expression %in% TRUE) & df$sig_methylation %in% TRUE] <- "Methylation-only"
  ev[both_sig %in% TRUE & inverse_dir %in% TRUE] <- "Moderate candidate"
  ev[both_sig %in% TRUE & !(inverse_dir %in% TRUE)] <- "Discordant"
  ev[both_sig %in% TRUE & inverse_dir %in% TRUE & neg_cor_sig] <- "Strong candidate"
  factor(ev, levels = CX_EVIDENCE_LEVELS)
}

cx_filter_by_category <- function(df, filter_key, min_abs_r = 0.3, max_cor_fdr = 0.05) {
  switch(filter_key,
    "All" = df,
    "sig_both" = df[df$sig_expression & df$sig_methylation, , drop = FALSE],
    "sig_expr_only" = df[df$sig_expression & !df$sig_methylation, , drop = FALSE],
    "sig_meth_only" = df[!df$sig_expression & df$sig_methylation, , drop = FALSE],
    "sig_cor_only" = if ("correlation_r" %in% colnames(df)) {
      df[!is.na(df$correlation_fdr) & df$correlation_fdr < max_cor_fdr & abs(df$correlation_r) >= min_abs_r, , drop = FALSE]
    } else df[0, , drop = FALSE],
    df[as.character(df$category) == filter_key, , drop = FALSE]
  )
}

cx_num0 <- function(x) ifelse(is.na(x), 0, x)

cx_filter_by_region <- function(df, regions) {
  if (is.null(regions) || length(regions) == 0 || !"primary_region" %in% colnames(df)) return(df)
  df[df$primary_region %in% regions, , drop = FALSE]
}

cx_filter_by_island <- function(df, islands) {
  if (is.null(islands) || length(islands) == 0 || !"n_island" %in% colnames(df)) return(df)
  keep <- rep(FALSE, nrow(df))
  if ("Island" %in% islands) keep <- keep | cx_num0(df$n_island) > 0
  if (any(c("N_Shore", "S_Shore") %in% islands)) keep <- keep | cx_num0(df$n_shore) > 0
  if (any(c("N_Shelf", "S_Shelf") %in% islands)) keep <- keep | cx_num0(df$n_shelf) > 0
  if ("OpenSea" %in% islands) keep <- keep | cx_num0(df$n_open_sea) > 0
  df[keep, , drop = FALSE]
}

cx_filter_by_evidence <- function(df, levels_selected) {
  if (is.null(levels_selected) || length(levels_selected) == 0 || !"evidence_level" %in% colnames(df)) return(df)
  df[as.character(df$evidence_level) %in% levels_selected, , drop = FALSE]
}

cx_filter_by_min_cpg <- function(df, min_cpg) {
  if (is.null(min_cpg) || min_cpg <= 0 || !"n_cpg_total" %in% colnames(df)) return(df)
  df[!is.na(df$n_cpg_total) & df$n_cpg_total >= min_cpg, , drop = FALSE]
}

cx_filter_by_correlation_direction <- function(df, direction) {
  if (is.null(direction) || identical(direction, "any") || !"correlation_r" %in% colnames(df)) return(df)
  if (identical(direction, "pos")) return(df[!is.na(df$correlation_r) & df$correlation_r > 0, , drop = FALSE])
  if (identical(direction, "neg")) return(df[!is.na(df$correlation_r) & df$correlation_r < 0, , drop = FALSE])
  df
}

cx_build_gene_sample_matrix <- function(df, id_col, sample_cols) {
  ids <- repair_excel_date_gene_symbols(df[[id_col]])$ids
  mat <- as.matrix(df[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- ids
  if (!any(duplicated(ids))) return(mat)
  out <- rowsum(mat, group = ids, na.rm = TRUE)
  counts <- as.vector(table(ids)[rownames(out)])
  out / counts
}

cx_detect_sample_pairing <- function(expr_samples, meth_samples, min_overlap = 3L) {
  common <- intersect(expr_samples, meth_samples)
  list(
    paired = length(expr_samples) > 0 && length(meth_samples) > 0 && length(common) >= min_overlap,
    common_samples = common,
    n_expr = length(expr_samples), n_meth = length(meth_samples), n_common = length(common)
  )
}

cx_gene_correlation <- function(expr_mat, meth_mat, common_samples, method = c("pearson", "spearman"), min_n = 3L) {
  method <- match.arg(method)
  genes <- intersect(rownames(expr_mat), rownames(meth_mat))
  if (length(genes) == 0 || length(common_samples) < min_n) {
    return(list(ok = FALSE, error = "Not enough matched genes/samples to compute correlation."))
  }
  em <- expr_mat[genes, common_samples, drop = FALSE]
  mm <- meth_mat[genes, common_samples, drop = FALSE]
  rows <- lapply(genes, function(g) {
    x <- as.numeric(em[g, ]); y <- as.numeric(mm[g, ])
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < min_n) return(data.frame(gene = g, r = NA_real_, p = NA_real_, n = sum(ok)))
    ct <- tryCatch(stats::cor.test(x[ok], y[ok], method = method), error = function(e) NULL)
    if (is.null(ct)) return(data.frame(gene = g, r = NA_real_, p = NA_real_, n = sum(ok)))
    data.frame(gene = g, r = unname(ct$estimate), p = ct$p.value, n = sum(ok))
  })
  list(ok = TRUE, df = do.call(rbind, rows))
}

cx_adjust_p <- function(p, method = c("BH", "bonferroni")) {
  method <- match.arg(method)
  stats::p.adjust(p, method = if (method == "BH") "BH" else "bonferroni")
}

CX_METH_ANNOTATION_PACKAGES <- list("450K" = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
                                     "EPIC" = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19")

.cx_anno_cache <- new.env(parent = emptyenv())

cx_get_region_annotation <- function(array_type = "450K") {
  pkg <- CX_METH_ANNOTATION_PACKAGES[[array_type]]
  if (is.null(pkg)) return(list(ok = FALSE, anno = NULL, reason = sprintf("No annotation package configured for %s.", array_type)))
  cached <- .cx_anno_cache[[pkg]]
  if (!is.null(cached)) return(list(ok = TRUE, anno = cached, reason = NULL))
  if (!requireNamespace(pkg, quietly = TRUE)) {
    return(list(ok = FALSE, anno = NULL, reason = sprintf("The %s annotation package is not installed in this deployment.", pkg)))
  }
  anno <- tryCatch({
    e <- new.env(parent = emptyenv())
    utils::data(list = c("Locations", "Other", "Islands.UCSC"), package = pkg, envir = e)
    loc <- as.data.frame(e$Locations)
    oth <- as.data.frame(e$Other)
    isl <- as.data.frame(e$`Islands.UCSC`)
    ids <- rownames(loc)
    gene <- vapply(strsplit(oth[ids, "UCSC_RefGene_Name"], ";"), function(g) if (length(g) == 0 || !nzchar(g[1])) NA_character_ else g[1], character(1))
    group <- vapply(strsplit(oth[ids, "UCSC_RefGene_Group"], ";"), function(g) if (length(g) == 0 || !nzchar(g[1])) NA_character_ else g[1], character(1))
    island_ctx <- as.character(isl[ids, "Relation_to_Island"])
    data.frame(chr = loc[ids, "chr"], pos = loc[ids, "pos"], gene = gene, region_raw = group,
               island_context = island_ctx, row.names = ids, stringsAsFactors = FALSE)
  }, error = function(e) e)
  if (inherits(anno, "error")) return(list(ok = FALSE, anno = NULL, reason = sprintf("Could not extract annotation from %s: %s", pkg, conditionMessage(anno))))
  .cx_anno_cache[[pkg]] <- anno
  list(ok = TRUE, anno = anno, reason = NULL)
}

## Methylation-platform label for provenance, from the declared array type.
cx_platform_label <- function(array_type) {
  if (is.null(array_type) || !nzchar(array_type %||% "")) return(NULL)
  pkg <- CX_METH_ANNOTATION_PACKAGES[[array_type]]
  if (is.null(pkg)) return(sprintf("%s (no manifest annotation available)", array_type))
  sprintf("Illumina %s (%s)", array_type, pkg)
}

CX_MODULE_VERSION <- "ArthOMix Cross-Omics Expression and Methylation v1.1"

cx_build_provenance <- function(params) {
  c(
    sprintf("Sex stratum: %s", params$sex_stratum %||% "(not set)"),
    sprintf("Input mode: %s", params$input_mode %||% "(not set)"),
    sprintf("Transcriptomics source: %s", params$expr_source %||% "(not set)"),
    sprintf("Methylomics source: %s", params$meth_source %||% "(not set)"),
    sprintf("Expression threshold: |log2FC| ≥ %s, FDR < %s", params$expr_thresh, params$expr_fdr_thresh),
    sprintf("Methylation threshold: |Δβ| ≥ %s, FDR < %s", params$meth_thresh, params$meth_fdr_thresh),
    sprintf("Methylation region: %s", params$meth_region %||% "All"),
    sprintf("Aggregation method: %s", CX_AGGREGATION_METHODS[[params$agg_method]] %||% params$agg_method %||% "(not set)"),
    if (!is.null(params$agg_method) && params$agg_method %in% c("mean", "median", "promoter_only", "gene_body_only", "promoter_and_body")) CX_SIMES_NOTE,
    if (isTRUE(params$meth_prefiltered)) paste("WARNING:", CX_PREFILTERED_WARNING),
    sprintf("Correlation method: %s", params$cor_method %||% "(not computed - unpaired data)"),
    sprintf("Multiple-testing adjustment: %s", params$padj_method %||% "(not set)"),
    sprintf("Sample matching: %s", params$sample_matching %||% "Not available"),
    sprintf("Gene annotation source: %s", params$gene_annotation_source %||% "org.Hs.eg.db (Bioconductor) - exact ID/alias lookup only, no fuzzy matching"),
    sprintf("Methylation platform annotation: %s", params$methylation_platform %||% "Not available"),
    if (!is.null(params$methylation_platform) && grepl("Illumina", params$methylation_platform))
      "Note: multi-gene CpG probes (Illumina UCSC_RefGene_Name) are assigned to their first-listed gene only; other co-annotated genes aren't shown here.",
    sprintf("Module version: %s", CX_MODULE_VERSION),
    sprintf("Run at: %s", params$run_at %||% "(not run yet)")
  )
}

.cx_hgnc_cache <- new.env(parent = emptyenv())

cx_build_id_lookup <- function() {
  cached <- .cx_hgnc_cache[["lookup"]]
  if (!is.null(cached)) return(cached)
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    return(NULL)
  }
  db <- org.Hs.eg.db::org.Hs.eg.db
  main <- tryCatch({
    syms <- AnnotationDbi::keys(db, keytype = "SYMBOL")
    m <- AnnotationDbi::select(db, keys = syms, keytype = "SYMBOL", columns = c("ENTREZID", "ENSEMBL"))
    m[!duplicated(m$SYMBOL), , drop = FALSE]
  }, error = function(e) NULL)
  aliases <- tryCatch({
    al_keys <- AnnotationDbi::keys(db, keytype = "ALIAS")
    AnnotationDbi::select(db, keys = al_keys, keytype = "ALIAS", columns = "SYMBOL")
  }, error = function(e) NULL)
  if (is.null(main)) return(NULL)
  out <- list(main = main, aliases = aliases)
  .cx_hgnc_cache[["lookup"]] <- out
  out
}

cx_harmonize_gene_ids <- function(genes) {
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & nzchar(trimws(genes))]
  if (length(genes) == 0) return(list(ok = FALSE, error = "No gene identifiers to harmonize.", df = NULL, summary = NULL))
  lut <- cx_build_id_lookup()
  if (is.null(lut)) {
    return(list(ok = FALSE, error = "Gene identifier annotation (org.Hs.eg.db) is not available - harmonization skipped. Matching falls back to exact text on the Gene column.", df = NULL, summary = NULL))
  }
  main <- lut$main
  clean_id <- sub("\\.[0-9]+$", "", trimws(genes))

  out <- data.frame(input_id = genes, clean_id = clean_id, canonical_symbol = NA_character_,
                     entrez_id = NA_character_, ensembl_id = NA_character_, match_type = "unmatched",
                     stringsAsFactors = FALSE)

  .assign_hits <- function(out, idx, hit_row, match_type) {
    out$canonical_symbol[idx] <- main$SYMBOL[hit_row]
    out$entrez_id[idx] <- main$ENTREZID[hit_row]
    out$ensembl_id[idx] <- main$ENSEMBL[hit_row]
    out$match_type[idx] <- match_type
    out
  }

  hit <- match(toupper(out$clean_id), toupper(main$SYMBOL))
  idx <- which(!is.na(hit))
  if (length(idx) > 0) out <- .assign_hits(out, idx, hit[idx], "exact_symbol")

  rem <- which(out$match_type == "unmatched")
  hit <- match(out$clean_id[rem], main$ENTREZID)
  ok <- !is.na(hit)
  if (any(ok)) out <- .assign_hits(out, rem[ok], hit[ok], "exact_entrez")

  rem <- which(out$match_type == "unmatched")
  hit <- match(out$clean_id[rem], main$ENSEMBL)
  ok <- !is.na(hit)
  if (any(ok)) out <- .assign_hits(out, rem[ok], hit[ok], "exact_ensembl")

  rem <- which(out$match_type == "unmatched")
  if (!is.null(lut$aliases) && length(rem) > 0) {
    al <- lut$aliases[!is.na(lut$aliases$SYMBOL), , drop = FALSE]
    grp <- split(al$SYMBOL, toupper(al$ALIAS))
    rem_key <- toupper(out$clean_id[rem])
    for (k in seq_along(rem)) {
      cand <- unique(grp[[rem_key[k]]])
      if (is.null(cand)) next
      i <- rem[k]
      if (length(cand) == 1) {
        m <- match(cand, main$SYMBOL)
        out$canonical_symbol[i] <- cand
        out$entrez_id[i] <- if (!is.na(m)) main$ENTREZID[m] else NA_character_
        out$ensembl_id[i] <- if (!is.na(m)) main$ENSEMBL[m] else NA_character_
        out$match_type[i] <- "alias_resolved"
      } else {
        out$canonical_symbol[i] <- paste(sort(cand), collapse = ";")
        out$match_type[i] <- "ambiguous"
      }
    }
  }

  summary <- list(
    exact = sum(out$match_type %in% c("exact_symbol", "exact_entrez", "exact_ensembl")),
    alias_resolved = sum(out$match_type == "alias_resolved"),
    unmatched = sum(out$match_type == "unmatched"),
    ambiguous = sum(out$match_type == "ambiguous")
  )
  list(ok = TRUE, df = out[, c("input_id", "canonical_symbol", "entrez_id", "ensembl_id", "match_type")],
       summary = summary, error = NULL)
}

cx_apply_harmonization <- function(genes, harm_df) {
  if (is.null(harm_df)) return(genes)
  usable <- harm_df$match_type %in% c("exact_symbol", "exact_entrez", "exact_ensembl", "alias_resolved")
  lut <- stats::setNames(harm_df$canonical_symbol[usable], harm_df$input_id[usable])
  ifelse(genes %in% names(lut), unname(lut[genes]), genes)
}

cx_validate_dataset <- function(expr_df, meth_df, id_harmonization = NULL) {
  tx_ok <- !is.null(expr_df) && nrow(expr_df) > 0
  mx_ok <- !is.null(meth_df) && nrow(meth_df) > 0
  tx_checks <- list(
    list(ok = tx_ok, label = if (tx_ok) sprintf("Gene identifier detected (%s genes)", format(nrow(expr_df), big.mark = ",")) else "Gene identifier not detected"),
    list(ok = tx_ok && any(!is.na(expr_df$log2fc)), label = if (tx_ok && any(!is.na(expr_df$log2fc))) "log2 Fold Change detected" else "log2 Fold Change not detected"),
    list(ok = tx_ok && any(!is.na(expr_df$fdr)), label = if (tx_ok && any(!is.na(expr_df$fdr))) "Adjusted P value (FDR) detected" else "Adjusted P value not detected (raw P value only, or missing)")
  )
  mx_checks <- list(
    list(ok = mx_ok, label = if (mx_ok) sprintf("CpG ID detected (%s CpG records)", format(nrow(meth_df), big.mark = ",")) else "CpG ID not detected"),
    list(ok = mx_ok && any(!is.na(meth_df$dbeta)), label = if (mx_ok && any(!is.na(meth_df$dbeta))) "Methylation measurement (Δβ) detected" else "Methylation measurement not available"),
    list(ok = mx_ok && any(!is.na(meth_df$gene)), label = if (mx_ok && any(!is.na(meth_df$gene))) "Gene annotation detected" else "Gene annotation not available")
  )
  if (mx_ok && cx_pvalues_look_prefiltered(meth_df$pvalue)) {
    mx_checks <- c(mx_checks, list(list(ok = FALSE, label = CX_PREFILTERED_WARNING)))
  }
  n_overlap <- if (tx_ok && mx_ok) length(intersect(expr_df$gene, unique(meth_df$gene))) else NA_integer_
  compat <- list(
    list(ok = tx_ok && mx_ok, label = if (tx_ok && mx_ok) "Gene identifiers can be matched" else "Cannot perform gene-level methylation integration - both a Transcriptomics and a Methylomics dataset are required"),
    list(ok = !is.na(n_overlap) && n_overlap > 0, label = if (!is.na(n_overlap)) sprintf("%s transcriptomic genes have methylation annotation", format(n_overlap, big.mark = ",")) else "Overlap not yet calculable")
  )
  if (!is.null(id_harmonization) && isTRUE(id_harmonization$ok)) {
    s <- id_harmonization$summary
    compat <- c(compat, list(list(ok = TRUE, label = sprintf(
      "Gene ID harmonization: %s exact, %s alias-resolved, %s unmatched, %s ambiguous",
      s$exact, s$alias_resolved, s$unmatched, s$ambiguous))))
  }
  list(transcriptomics = tx_checks, methylomics = mx_checks, compatibility = compat, ready = tx_ok && mx_ok)
}

## ---- Live-session adapters: bridge live results into the standardize_*() contract ----

CX_LIVE_EMPTY_EXPR_DF <- data.frame(
  gene = character(0), log2fc = numeric(0), pvalue = numeric(0), fdr = numeric(0),
  stringsAsFactors = FALSE
)

CX_LIVE_EMPTY_METH_DF <- data.frame(
  cpg = character(0), gene = character(0), dbeta = numeric(0), pvalue = numeric(0), fdr = numeric(0),
  chr = character(0), pos = numeric(0), end = numeric(0), n_cpgs = numeric(0),
  region_id = character(0), region_raw = character(0), island_context = character(0),
  region = character(0), region_fine = character(0), stringsAsFactors = FALSE
)

#' Build a cx_standardize_expression()-shaped expr_df from a live Transcriptomics
#' DGE run.
#'
#' @param dge_run One element of `results$dge_runs` (as saved by
#'   `save_dge_result()` in mod_dge.R): a list with `$contrast` and a `$table`
#'   data.frame of columns `gene`, `logFC`, `adj.P.Val`, `direction`.
#' @return `list(ok, df, error)` - `df` has exactly the `gene`/`log2fc`/`pvalue`/`fdr`
#'   columns cx_standardize_expression() produces (plus any extras it binds).
#'   `pvalue` is NA (the saved DGE run keeps only the adjusted p-value); `fdr`
#'   is the DGE run's own `adj.P.Val`, so downstream thresholding uses the
#'   exact FDR limma already computed - it is not recomputed here.
cx_build_live_expr_df <- function(dge_run) {
  if (is.null(dge_run) || is.null(dge_run$table) || !is.data.frame(dge_run$table)) {
    return(list(ok = FALSE, error = "No live Differential Expression run selected/available - run Differential Expression in Transcriptomics first.", df = NULL))
  }
  tbl <- dge_run$table
  required <- c("gene", "logFC", "adj.P.Val")
  missing_cols <- setdiff(required, colnames(tbl))
  if (length(missing_cols) > 0) {
    return(list(ok = FALSE, error = sprintf(
      "The live Differential Expression run is missing expected column(s): %s.",
      paste(missing_cols, collapse = ", ")), df = NULL))
  }
  if (nrow(tbl) == 0) {
    return(list(ok = TRUE, df = CX_LIVE_EMPTY_EXPR_DF, error = NULL))
  }
  mapping <- c(gene = "gene", log2fc = "logFC", pvalue = NA_character_, fdr = "adj.P.Val")
  std <- cx_standardize_expression(tbl, mapping)
  if (!std$ok) return(list(ok = FALSE, error = std$error, df = NULL))
  list(ok = TRUE, df = std$df, error = NULL)
}

#' Build a cx_standardize_methylation()-shaped meth_df from a live Methylomics
#' DMP run.
#'
#' @param dmp_run A list with a `$table` data.frame - the per-CpG live DMP
#'   result as exposed on `methyl_results$dmp_table` by mod_methyl_dmp.R:
#'   columns `cpg`, `gene`, `dbeta`, `p_raw`, `fdr`, `chr`, `pos`, `direction`, plus
#'   `p_bacon` when the run came off the SVA tab (gene/chr/pos from the array
#'   manifest annotation attached during the run).
#' @param array_type The Methylomics dataset's declared array type; "450K" and "EPIC"
#'   get feature/island annotation from the manifest, anything else is left blank.
#' @return `list(ok, df, error)` - `df` has exactly the columns
#'   cx_standardize_methylation() produces (cpg, gene, dbeta, pvalue, fdr,
#'   chr, pos, end, n_cpgs, region_id, region_raw, island_context, region,
#'   region_fine). Rows with no gene annotation are dropped.
cx_build_live_meth_df <- function(dmp_run, array_type = NULL) {
  if (is.null(dmp_run) || is.null(dmp_run$table) || !is.data.frame(dmp_run$table)) {
    return(list(ok = FALSE, error = "No live Methylomics DMP run available - run DMP Analysis in Methylomics first.", df = NULL))
  }
  tbl <- dmp_run$table
  required <- c("cpg", "gene", "dbeta")
  missing_cols <- setdiff(required, colnames(tbl))
  if (length(missing_cols) > 0) {
    return(list(ok = FALSE, error = sprintf(
      "The live Methylomics DMP run is missing expected column(s): %s.",
      paste(missing_cols, collapse = ", ")), df = NULL))
  }
  if (nrow(tbl) == 0) {
    return(list(ok = TRUE, df = CX_LIVE_EMPTY_METH_DF, error = NULL))
  }
  ## SVA-tab runs use the bacon-corrected p; the plain DMP tab has only p_raw.
  p_col <- if ("p_bacon" %in% colnames(tbl) && any(!is.na(tbl$p_bacon))) "p_bacon"
           else if ("p_raw" %in% colnames(tbl)) "p_raw" else NA_character_
  ## Fill gene-feature/island context from the Illumina manifest when available.
  region_col <- NA_character_; island_col <- NA_character_
  if (!is.null(array_type) && !is.null(CX_METH_ANNOTATION_PACKAGES[[array_type]])) {
    ar <- cx_get_region_annotation(array_type)
    if (isTRUE(ar$ok)) {
      idx <- match(tbl$cpg, rownames(ar$anno))
      tbl$.cx_region_raw <- ar$anno$region_raw[idx]
      tbl$.cx_island_context <- ar$anno$island_context[idx]
      region_col <- ".cx_region_raw"; island_col <- ".cx_island_context"
    }
  }
  mapping <- c(
    cpg = "cpg", gene = "gene", dbeta = "dbeta", beta = NA_character_,
    pvalue = p_col,
    fdr = if ("fdr" %in% colnames(tbl)) "fdr" else NA_character_,
    chr = if ("chr" %in% colnames(tbl)) "chr" else NA_character_,
    pos = if ("pos" %in% colnames(tbl)) "pos" else NA_character_,
    end = NA_character_, n_cpgs = NA_character_, region_id = NA_character_,
    region = region_col, island = island_col, sample_id = NA_character_
  )
  std <- cx_standardize_methylation(tbl, mapping)
  if (!std$ok) return(list(ok = FALSE, error = std$error, df = NULL))
  list(ok = TRUE, df = std$df, error = NULL)
}
