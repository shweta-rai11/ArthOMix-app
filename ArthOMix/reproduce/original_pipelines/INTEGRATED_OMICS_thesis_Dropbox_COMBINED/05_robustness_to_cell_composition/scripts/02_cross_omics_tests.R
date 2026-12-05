#!/usr/bin/env Rscript
# 02_cross_omics_tests.R -- formal tests for the cross-omics claims, run on the outputs of
# 01_build_cross_omics_master.R. Every test is per sex; the universe is always the genes
# measured on BOTH platforms, so neither assay's coverage can drive a result.
#   A  DEG x DMR overlap                 (Fisher, both-measured genes)
#   B  eQTL-MR genes enriched for DMR     (Fisher, eQTL-MR-tested genes)
#   C  methylation-expression direction  (Fisher hyper/hypo x up/down, DEG n DMR genes; promoter vs body)
#   D  eQTL-MR vs mQTL-MR sign agreement (binomial, genes causal in both layers)
#   E  robustness of the 39 genes to cell-composition adjustment
#   F  sex interaction for the 39 genes  (expression and CpG level)
suppressMessages(library(data.table))
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)   # Dropbox-safe read
TH  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters"
Q4  <- file.path(TH, "Research_Q4_cross_Omics_sexstratified_COPY")
B   <- file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE")
TR  <- file.path(TH, "Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY")
ME  <- file.path(TH, "Research_Q3_METHYLOMICS_sexstratified_COPY")
SEX <- c("female", "male")

m   <- fread(file.path(B, "MASTER_cross_omics_gene_by_sex.csv"))
cpg <- fread(file.path(B, "CROSS_OMICS_CpG_level_evidence.csv"))
b39 <- fread(file.path(Q4, "CROSS_OMICS_39_BIOMARKERS_by_sex.csv"))
res <- list()
add <- function(test, sex, n, a, b, c, d, est, lo, hi, p, note)
  res[[length(res) + 1]] <<- data.table(test, sex, n, a, b, c, d, estimate = est, ci_lo = lo, ci_hi = hi, p = p, note)
fis <- function(x, y) { t <- table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE))); list(t = t, f = fisher.test(t)) }

for (sx in SEX) {
  d <- m[sex == sx & X_both_measured == TRUE]
  ## A: are DEGs more likely than non-DEGs to carry a significant DMR?
  r <- fis(d$E_DEG, d$M_DMR)
  add("A DEG x DMR overlap", sx, nrow(d), r$t[1, 1], r$t[1, 2], r$t[2, 1], r$t[2, 2], r$f$estimate, r$f$conf.int[1], r$f$conf.int[2], r$f$p.value,
      "a=DEG&DMR b=DEG only c=DMR only d=neither; OR>1 = overlap beyond chance")
  ## G: network convergence (DEG n WGCNA vs DMR n WGCNA), universe = genes on BOTH networks' inputs
  n <- d[!is.na(E_module) & M_n_network_cpgs > 0]
  r <- fis(n$E_NET, n$M_NET)
  add("G DEGnWGCNA x DMRnWGCNA overlap", sx, nrow(n), r$t[1, 1], r$t[1, 2], r$t[2, 1], r$t[2, 2], r$f$estimate, r$f$conf.int[1], r$f$conf.int[2], r$f$p.value,
      sprintf("a=both b=expression only c=methylation only d=neither; expected a=%.1f", sum(n$E_NET) * sum(n$M_NET) / nrow(n)))
  ## B: among genes tested by eQTL-MR, are the causal ones more likely to carry a DMR?
  e <- d[E_MR_tested == TRUE]
  r <- fis(e$E_MR, e$M_DMR)
  add("B eQTL-MR genes enriched for DMR", sx, nrow(e), r$t[1, 1], r$t[1, 2], r$t[2, 1], r$t[2, 2], r$f$estimate, r$f$conf.int[1], r$f$conf.int[2], r$f$p.value,
      "a=MR-causal&DMR b=MR-causal no DMR c=not causal&DMR d=neither")
  ## C: direction coupling among DEG n DMR genes with a single-direction DMR
  x <- d[E_DEG & M_DMR & M_DMR_dir %in% c("hyper", "hypo")]
  r <- fis(x$M_DMR_dir == "hyper", x$E_logFC < 0)
  add("C direction: hyper x down (all)", sx, nrow(x), r$t[1, 1], r$t[1, 2], r$t[2, 1], r$t[2, 2], r$f$estimate, r$f$conf.int[1], r$f$conf.int[2], r$f$p.value,
      "a=hyper&down b=hyper&up c=hypo&down d=hypo&up; OR>1 = inverse coupling beyond the marginal hyper/down excess")
  ## C by location: promoter DMR (any DMR CpG in TSS1500/TSS200/5'UTR/1stExon of the gene) vs body-only
  loc <- cpg[sex == sx & !is.na(dmr_id), .(prom = any(promoter)), by = gene]
  x <- merge(x, loc, by = "gene", all.x = TRUE)
  for (pr in c(TRUE, FALSE)) {
    y <- x[prom %in% pr]; r <- fis(y$M_DMR_dir == "hyper", y$E_logFC < 0)
    add(sprintf("C direction: hyper x down (%s DMR)", if (pr) "promoter" else "gene-body only"), sx, nrow(y), r$t[1, 1], r$t[1, 2], r$t[2, 1], r$t[2, 2],
        r$f$estimate, r$f$conf.int[1], r$f$conf.int[2], r$f$p.value, "as above, restricted by DMR location")
  }
  ## D: sign agreement of the two MR arms (expected OPPOSITE if methylation represses a risk-relevant transcript)
  z <- d[E_MR == TRUE & (M_MR | M_MRext_credible)]
  z[, m_or := fifelse(M_MRext_credible == TRUE, M_MRext_OR, M_MR_OR)]
  opp <- sum(sign(log(z$E_MR_OR)) != sign(log(z$m_or))); bt <- binom.test(opp, nrow(z), 0.5)
  add("D eQTL-MR vs mQTL-MR opposite sign", sx, nrow(z), opp, nrow(z) - opp, NA, NA, bt$estimate, bt$conf.int[1], bt$conf.int[2], bt$p.value,
      "a=opposite sign b=same sign; >0.5 = consistent with repressive methylation")
  zn <- z[MHC == FALSE | is.na(MHC)]
  if (nrow(zn)) { opp <- sum(sign(log(zn$E_MR_OR)) != sign(log(zn$m_or))); bt <- binom.test(opp, nrow(zn), 0.5)
    add("D eQTL-MR vs mQTL-MR opposite sign (non-MHC)", sx, nrow(zn), opp, nrow(zn) - opp, NA, NA, bt$estimate, bt$conf.int[1], bt$conf.int[2], bt$p.value, "non-MHC genes only") }
}
tests <- rbindlist(res); tests[, p_BH := p.adjust(p, "BH")]
fwrite(tests, file.path(B, "CROSS_OMICS_formal_tests.csv"))
print(tests[, .(test, sex, n, a, b, c, d, estimate = signif(estimate, 3), ci = sprintf("%.2f-%.2f", ci_lo, ci_hi), p = signif(p, 3), p_BH = signif(p_BH, 3))])

## ---- E, F: per-gene robustness of the 39 ----------------------------------------------------
rob <- rbindlist(lapply(SEX, function(sx) {
  g <- b39[sex == sx]
  ca <- tryCatch(fread(file.path(TR, "02_DIFFERENTIAL_GENE_EXPRESSION", "TABLE", sprintf("DEG_celladjusted_%s.csv", sx))), error = function(e) NULL)
  if (!is.null(ca)) g <- merge(g, ca[, .(gene, logFC_celladj = logFC_adj, FDR_celladj = FDR_adj, celladj_status = status)], by = "gene", all.x = TRUE)
  mm <- m[sex == sx, .(gene, sexint_FDR, sexint_pattern)]
  g <- merge(g, mm, by = "gene", all.x = TRUE); g
}), fill = TRUE)
mi <- fread(file.path(ME, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "dmp_interaction_sva_full.csv"), select = c("cpg", "fdr_bacon", "gene"))
c2g <- readRDS(file.path(B, "cpg_gene_map.rds"))
mi <- merge(mi[, .(cpg, fdr_bacon)], c2g[gene %in% b39$gene, .(cpg, gene)], by = "cpg")[, .(meth_sexint_minFDR = min(fdr_bacon)), by = gene]
rob <- merge(rob, mi, by = "gene", all.x = TRUE)
rob[, `:=`(celladj_robust = FDR_celladj < 0.05 & sign(logFC_celladj) == sign(E_logFC),
           sex_specific_expr = sexint_FDR < 0.05, sex_specific_meth = meth_sexint_minFDR < 0.05)]
fwrite(rob[, .(gene, sex, tier_short, MHC, E_logFC, E_DEG_FDR, logFC_celladj, FDR_celladj, celladj_status, celladj_robust,
               sexint_FDR, sexint_pattern, sex_specific_expr, meth_sexint_minFDR, sex_specific_meth)],
       file.path(B, "CROSS_OMICS_39_robustness.csv"))
cat("\nE cell-adjustment (DEG still FDR<0.05, same sign):\n"); print(rob[, .(n = .N, robust = sum(celladj_robust, na.rm = TRUE), missing = sum(is.na(FDR_celladj))), by = sex])
cat("   not robust:", paste(rob[celladj_robust %in% FALSE, paste0(gene, "(", sex, ")")], collapse = ", "), "\n")
cat("\nF sex interaction:\n"); print(rob[, .(expr_sexint = sum(sex_specific_expr, na.rm = TRUE), meth_sexint = sum(sex_specific_meth, na.rm = TRUE)), by = sex])
cat("   expr:", paste(unique(rob[sex_specific_expr %in% TRUE, gene]), collapse = ", "), "| meth:", paste(unique(rob[sex_specific_meth %in% TRUE, gene]), collapse = ", "), "\n")
