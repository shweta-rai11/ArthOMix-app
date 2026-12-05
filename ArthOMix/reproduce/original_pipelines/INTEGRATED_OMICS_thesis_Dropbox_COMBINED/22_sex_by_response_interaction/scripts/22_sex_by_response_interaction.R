#!/usr/bin/env Rscript
# Script 22: formal sex x response interaction, genome-wide, both omics.
#
# Every earlier script fits women and men as SEPARATE cohorts, so "sex-
# specific" was only ever inferred by comparing two separate analyses.
# The statistically correct test of "is the response effect different in
# women and men" is a single pooled model with an interaction term:
#
#     feature ~ drug + sex * response        (all matched patients, n=79)
#
# The sex:response coefficient is the between-sex difference in the
# response effect. This replaces script 19's E7 approximation (per-sex SEs
# back-derived from p-values), and adds the methylation counterpart that
# script 19 could not compute. Outputs, per omic: interaction logFC/p/FDR
# plus the implied per-sex response effects (female = response coef;
# male = response + interaction), from the same model.
#
# Additional angles:
#   - calibration: interaction p-value histograms (flat = no signal)
#   - agreement of script 19's approximate E7 with this formal test
#   - gene-level methylation sex-specificity (Bonferroni-adjusted min-p
#     over each gene's CpGs), and whether expression-sex-differential genes
#     are enriched for methylation-sex-differential genes (Fisher test) --
#     a cross-omic sex-specificity test
#   - lookup of every script-19 candidate (Table47b) in both interaction tests
#
# chrX/chrY CpGs are excluded from the methylation interaction test: X-
# inactivation and Y-absence make their M-value distributions differ by sex
# by construction, which breaks the shared-variance assumption of a pooled
# model. Methylation NAs are mean-imputed per probe across the pooled
# cohort (descriptive full-data model, no train/test split -- same
# rationale as script 05). Descriptive, hypothesis-generating: no CV
# performance is claimed.

suppressMessages({
  library(edgeR)
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(1)
out_tab <- "analyses/11_sex_by_response_interaction/results/tables"
out_fig <- "analyses/11_sex_by_response_interaction/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 22: formal sex x response interaction (expression + methylation) =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")

cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample), patient_id %in% colnames(rna_pbmc$logcpm))
stopifnot(all(cohort$response %in% c("good", "moderate", "no")))
ids <- cohort$patient_id
sex <- factor(ifelse(cohort$sex == "f", "female", "male"), levels = c("female", "male"))
responder <- factor(ifelse(cohort$response == "no", "non", "resp"), levels = c("non", "resp"))
drug <- factor(cohort$treatment)
design <- model.matrix(~ drug + sex * responder)
int_coef <- "sexmale:responderresp"
stopifnot(int_coef %in% colnames(design))
cat(sprintf("[cohort] n=%d (female %d, male %d; responder %d, non %d)\n", length(ids), sum(sex == "female"), sum(sex == "male"),
            sum(responder == "resp"), sum(responder == "non")))

## Contrasts for the per-sex response effects implied by the same model.
colnames(design) <- make.names(colnames(design))
cm <- makeContrasts(female_response = responderresp, male_response = responderresp + sexmale.responderresp,
                    interaction = sexmale.responderresp, levels = design)

fit_interaction <- function(Y) {
  fit <- eBayes(contrasts.fit(lmFit(Y, design), cm))
  pick <- function(k) topTable(fit, coef = k, number = Inf, sort.by = "none")
  f <- pick("female_response"); m <- pick("male_response"); i <- pick("interaction")
  tibble(feature = rownames(Y),
         interaction_logFC = i$logFC, interaction_p = i$P.Value, interaction_fdr = i$adj.P.Val,
         female_response_logFC = f$logFC, female_response_p = f$P.Value,
         male_response_logFC = m$logFC, male_response_p = m$P.Value)
}

## ---------------------------------------------------------------------
## 1. Expression
## ---------------------------------------------------------------------
sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(rna_pbmc$logcpm), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE)
expr_int <- fit_interaction(rna_pbmc$logcpm[, ids]) %>% rename(ensembl_id = feature) %>%
  left_join(sym_map, by = c("ensembl_id" = "ENSEMBL")) %>% arrange(interaction_p)
write_csv(expr_int, file.path(out_tab, "Table50_expression_sex_by_response_interaction.csv"))
cat(sprintf("[1/5] Expression: %d genes; interaction p<0.05 = %d (%.1f%%); FDR<0.1 = %d\n", nrow(expr_int),
            sum(expr_int$interaction_p < 0.05), 100 * mean(expr_int$interaction_p < 0.05), sum(expr_int$interaction_fdr < 0.1)))

## Agreement with script 19's approximate E7 (normal approximation on per-sex fits).
approx <- read_csv("analyses/08_sex_specific_triangulation/results/tables/Table47c_genomewide_sex_heterogeneity_expression.csv", show_col_types = FALSE)
agree <- inner_join(expr_int %>% select(ensembl_id, interaction_p, interaction_logFC), approx %>% select(ensembl_id, p_sex_diff, z_sex_diff), by = "ensembl_id")
agree_stats <- tibble(n_genes = nrow(agree),
                      spearman_logp = cor(-log10(agree$interaction_p), -log10(agree$p_sex_diff), method = "spearman", use = "complete.obs"),
                      sign_agreement = mean(sign(agree$interaction_logFC) == -sign(agree$z_sex_diff), na.rm = TRUE),
                      jaccard_p05 = sum(agree$interaction_p < 0.05 & agree$p_sex_diff < 0.05, na.rm = TRUE) /
                        sum(agree$interaction_p < 0.05 | agree$p_sex_diff < 0.05, na.rm = TRUE))
write_csv(agree_stats, file.path(out_tab, "Table50d_agreement_with_script19_approximation.csv"))
cat(sprintf("      vs script 19 approximation: Spearman(-log10 p) = %.3f, direction agreement = %.3f, Jaccard(p<0.05) = %.3f\n",
            agree_stats$spearman_logp, agree_stats$sign_agreement, agree_stats$jaccard_p05))

## ---------------------------------------------------------------------
## 2. Methylation (autosomal CpGs only)
## ---------------------------------------------------------------------
meth_qc <- readRDS("data/processed/methylation_qc.rds")
mval <- meth_qc$mvalue[, ids]
rm(meth_qc); invisible(gc())
cpg_chr <- cpg_anno %>% distinct(CpG, .keep_all = TRUE) %>% select(CpG, Chromosome)
sex_chr <- cpg_chr$CpG[cpg_chr$Chromosome %in% c("chrX", "chrY")]
mval <- mval[!rownames(mval) %in% sex_chr, ]
na_idx <- which(is.na(mval), arr.ind = TRUE)
if (nrow(na_idx) > 0) mval[na_idx] <- rowMeans(mval, na.rm = TRUE)[na_idx[, 1]]
mval <- mval[rowSums(is.na(mval)) == 0, ]
cat(sprintf("[2/5] Methylation: %d autosomal CpGs (%d chrX/chrY excluded; %d NA cells mean-imputed)\n",
            nrow(mval), length(sex_chr), nrow(na_idx)))

meth_int <- fit_interaction(mval) %>% rename(CpG = feature)
cat(sprintf("      interaction p<0.05 = %d (%.1f%%); FDR<0.1 = %d\n",
            sum(meth_int$interaction_p < 0.05), 100 * mean(meth_int$interaction_p < 0.05), sum(meth_int$interaction_fdr < 0.1)))

## ---------------------------------------------------------------------
## 2b. Calibration. A first run showed 18% of CpGs at interaction p<0.05
## (5% expected) yet 0 at FDR<0.1 -- i.e. the parametric p-values are
## miscalibrated for this pooled model (unequal variance between the
## sexes and/or patient-level structure aligned with sex x response).
## Remedy: label-permutation null of the SAME interaction test
## (response shuffled within sex x drug, so sex, drug and their counts are
## preserved). Each CpG's observed p is converted to an empirical p
## against the pooled null p-values of all CpGs across permutations;
## gene-level methylation calls below use these calibrated p-values.
## Expression is calibrated the same way (cheap, more permutations).
## ---------------------------------------------------------------------
N_PERM_CAL_METH <- as.integer(Sys.getenv("N_PERM_CAL_METH", "20"))
N_PERM_CAL_EXPR <- as.integer(Sys.getenv("N_PERM_CAL_EXPR", "100"))
perm_responder <- function(seed) {
  set.seed(seed); r <- as.character(responder)
  for (g in split(seq_along(r), interaction(sex, drug, drop = TRUE))) r[g] <- sample(r[g])
  factor(r, levels = c("non", "resp"))
}
interaction_p_only <- function(Y, resp) {
  responder <- resp
  d <- model.matrix(~ drug + sex * responder); colnames(d) <- make.names(colnames(d))
  eBayes(lmFit(Y, d))$p.value[, "sexmale.responderresp"]
}
genomic_lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
empirical_p <- function(obs_p, null_p) { s <- sort(null_p); (findInterval(obs_p, s) + 1) / (length(s) + 1) }

cat(sprintf("[2b] Calibration: %d methylation / %d expression label permutations (within sex x drug)...\n", N_PERM_CAL_METH, N_PERM_CAL_EXPR))
null_meth <- sapply(seq_len(N_PERM_CAL_METH), function(b) interaction_p_only(mval, perm_responder(22000 + b)))
null_expr <- sapply(seq_len(N_PERM_CAL_EXPR), function(b) interaction_p_only(rna_pbmc$logcpm[, ids], perm_responder(22500 + b)))
calib <- bind_rows(
  tibble(omic = "expression", n_features = nrow(expr_int), obs_frac_p05 = mean(expr_int$interaction_p < 0.05), obs_lambda = genomic_lambda(expr_int$interaction_p),
         null_mean_frac_p05 = mean(colMeans(null_expr < 0.05)), null_q95_frac_p05 = unname(quantile(colMeans(null_expr < 0.05), 0.95)),
         null_mean_lambda = mean(apply(null_expr, 2, genomic_lambda)),
         p_perm_frac = (1 + sum(colMeans(null_expr < 0.05) >= mean(expr_int$interaction_p < 0.05))) / (1 + N_PERM_CAL_EXPR), n_perm = N_PERM_CAL_EXPR),
  tibble(omic = "methylation", n_features = nrow(meth_int), obs_frac_p05 = mean(meth_int$interaction_p < 0.05), obs_lambda = genomic_lambda(meth_int$interaction_p),
         null_mean_frac_p05 = mean(colMeans(null_meth < 0.05)), null_q95_frac_p05 = unname(quantile(colMeans(null_meth < 0.05), 0.95)),
         null_mean_lambda = mean(apply(null_meth, 2, genomic_lambda)),
         p_perm_frac = (1 + sum(colMeans(null_meth < 0.05) >= mean(meth_int$interaction_p < 0.05))) / (1 + N_PERM_CAL_METH), n_perm = N_PERM_CAL_METH)
)
write_csv(calib, file.path(out_tab, "Table50g_interaction_calibration_permutation.csv"))
print(calib %>% mutate(across(where(is.double), ~ round(.x, 4))) %>% as.data.frame())

meth_int$interaction_p_empirical <- empirical_p(meth_int$interaction_p, as.vector(null_meth))
meth_int$interaction_fdr_empirical <- p.adjust(meth_int$interaction_p_empirical, "BH")
expr_int$interaction_p_empirical <- empirical_p(expr_int$interaction_p, as.vector(null_expr))
expr_int$interaction_fdr_empirical <- p.adjust(expr_int$interaction_p_empirical, "BH")
write_csv(expr_int, file.path(out_tab, "Table50_expression_sex_by_response_interaction.csv"))
cat(sprintf("      calibrated: expression empirical p<0.05 = %d (%.1f%%), FDR<0.1 = %d; methylation empirical p<0.05 = %d (%.1f%%), FDR<0.1 = %d\n",
            sum(expr_int$interaction_p_empirical < 0.05), 100 * mean(expr_int$interaction_p_empirical < 0.05), sum(expr_int$interaction_fdr_empirical < 0.1),
            sum(meth_int$interaction_p_empirical < 0.05), 100 * mean(meth_int$interaction_p_empirical < 0.05), sum(meth_int$interaction_fdr_empirical < 0.1)))
rm(mval, null_meth); invisible(gc())

first_gene <- cpg_anno %>% distinct(CpG, .keep_all = TRUE) %>% select(CpG, Gene, Region, Island, Chromosome)
meth_int <- meth_int %>% left_join(first_gene, by = "CpG") %>% arrange(interaction_p)
write_csv(meth_int %>% slice_head(n = 10000), file.path(out_tab, "Table50b_methylation_sex_by_response_interaction_top10000.csv"))
saveRDS(meth_int, "analyses/11_sex_by_response_interaction/results/methylation_sex_by_response_interaction_full.rds")

## ---------------------------------------------------------------------
## 3. Gene-level methylation sex-specificity + cross-omic enrichment
## ---------------------------------------------------------------------
## Every gene a CpG is annotated to (not just the first), Bonferroni-
## adjusted minimum interaction p across that gene's CpGs. meth_gene_p
## uses the permutation-CALIBRATED CpG p-values (2b); the parametric
## version is kept as meth_gene_p_parametric for transparency only.
gene_meth <- cpg_anno %>% filter(!is.na(Gene)) %>% distinct(CpG, Gene) %>%
  inner_join(meth_int %>% select(CpG, interaction_p, interaction_p_empirical, interaction_logFC), by = "CpG") %>%
  group_by(Gene) %>%
  summarise(n_cpg = n(), best_cpg = CpG[which.min(interaction_p)], best_cpg_interaction_logFC = interaction_logFC[which.min(interaction_p)],
            meth_gene_p = min(1, min(interaction_p_empirical) * n()),
            meth_gene_p_parametric = min(1, min(interaction_p) * n()), .groups = "drop")

gene_level <- expr_int %>% filter(!is.na(SYMBOL)) %>% distinct(SYMBOL, .keep_all = TRUE) %>%
  select(gene = SYMBOL, ensembl_id, expr_interaction_logFC = interaction_logFC, expr_interaction_p = interaction_p,
         female_response_logFC, female_response_p, male_response_logFC, male_response_p) %>%
  inner_join(gene_meth %>% rename(gene = Gene), by = "gene") %>%
  mutate(expr_sexdiff = expr_interaction_p < 0.05, meth_sexdiff = meth_gene_p < 0.05,
         multiomic_sexdiff = expr_sexdiff & meth_sexdiff) %>%
  arrange(desc(multiomic_sexdiff), expr_interaction_p)
write_csv(gene_level, file.path(out_tab, "Table50e_gene_level_multiomic_sex_by_response.csv"))

ft <- fisher.test(table(expr = gene_level$expr_sexdiff, meth = gene_level$meth_sexdiff))
enrich <- tibble(n_genes_both_omics = nrow(gene_level), n_expr_sexdiff = sum(gene_level$expr_sexdiff),
                 n_meth_sexdiff = sum(gene_level$meth_sexdiff), n_both = sum(gene_level$multiomic_sexdiff),
                 expected_both = sum(gene_level$expr_sexdiff) * sum(gene_level$meth_sexdiff) / nrow(gene_level),
                 odds_ratio = unname(ft$estimate), fisher_p = ft$p.value)
write_csv(enrich, file.path(out_tab, "Table50f_crossomic_sexdiff_enrichment.csv"))
cat(sprintf("[3/5] Gene-level: %d genes in both omics; expression sex-diff %d, methylation sex-diff %d, both %d (expected %.1f), OR=%.2f, Fisher p=%.3g\n",
            enrich$n_genes_both_omics, enrich$n_expr_sexdiff, enrich$n_meth_sexdiff, enrich$n_both, enrich$expected_both, enrich$odds_ratio, enrich$fisher_p))

## ---------------------------------------------------------------------
## 4. Script-19 candidates in the formal interaction tests
## ---------------------------------------------------------------------
cands <- read_csv("analyses/08_sex_specific_triangulation/results/tables/Table47b_sex_specific_candidate_shortlist.csv", show_col_types = FALSE) %>%
  select(sex, gene, tier, n_families, n_angles, angles)
cand_tab <- cands %>%
  left_join(expr_int %>% filter(!is.na(SYMBOL)) %>% distinct(SYMBOL, .keep_all = TRUE) %>%
              select(gene = SYMBOL, expr_interaction_logFC = interaction_logFC, expr_interaction_p = interaction_p,
                     female_response_logFC, female_response_p, male_response_logFC, male_response_p), by = "gene") %>%
  left_join(gene_meth %>% rename(gene = Gene), by = "gene") %>%
  mutate(formal_call = case_when(
    expr_interaction_p < 0.05 & meth_gene_p < 0.05 ~ "sex-differential in expression AND methylation",
    expr_interaction_p < 0.05 ~ "sex-differential in expression",
    meth_gene_p < 0.05 ~ "sex-differential in methylation",
    TRUE ~ "not sex-differential in formal test")) %>%
  arrange(sex, desc(n_families), desc(n_angles))
write_csv(cand_tab, file.path(out_tab, "Table50c_candidates_formal_interaction.csv"))
cat("[4/5] Script-19 candidates (>=2 angles) under the formal interaction test:\n")
print(cand_tab %>% count(sex, formal_call) %>% as.data.frame())
cat("      Cross-family candidates (top 12 per sex):\n")
print(cand_tab %>% filter(n_families >= 2) %>% group_by(sex) %>% slice_head(n = 12) %>% ungroup() %>%
        select(sex, gene, n_families, expr_interaction_p, meth_gene_p, formal_call) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame())

## ===========================================================================
## 5. Figure 15: interaction p-value calibration (expression, methylation) +
##    formal vs approximate E7. Frontiers in Immunology grayscale spec.
## ===========================================================================
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
save_frontiers_fig <- function(plot, path, height_cm, width_cm = FIG_WIDTH_CM) {
  ggsave(path, plot, width = width_cm, height = height_cm, units = "cm", dpi = FIG_DPI, bg = "white")
}
theme_frontiers <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8.5),
        axis.title = element_text(color = "black", face = "bold"),
        strip.background = element_rect(fill = "grey85", color = "black"),
        strip.text = element_text(color = "black", face = "bold", size = 9),
        legend.position = "bottom", legend.text = element_text(size = 8.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))

hist_df <- bind_rows(tibble(omic = "Expression (genes)", p = expr_int$interaction_p),
                     tibble(omic = "Methylation (autosomal CpGs)", p = meth_int$interaction_p))
exp_line <- hist_df %>% count(omic) %>% mutate(expected = n / 40)
p15a <- ggplot(hist_df, aes(p)) +
  geom_histogram(breaks = seq(0, 1, length.out = 41), fill = "grey75", color = "grey35", linewidth = 0.2) +
  geom_hline(data = exp_line, aes(yintercept = expected), linetype = "dashed") +
  facet_wrap(~ omic, scales = "free_y") +
  labs(x = "Sex x response interaction p-value", y = "Features") +
  theme_frontiers
save_frontiers_fig(p15a, file.path(out_fig, "Figure15_sex_by_response_interaction_pvalue_calibration.jpg"), height_cm = 9)

p15b <- ggplot(agree, aes(-log10(p_sex_diff), -log10(interaction_p))) +
  geom_point(shape = 16, size = 0.5, alpha = 0.3) +
  geom_abline(linetype = "dashed", color = "grey40") +
  labs(x = "-log10 p, script 19 approximation (E7)", y = "-log10 p, formal interaction model") +
  theme_frontiers
save_frontiers_fig(p15b, file.path(out_fig, "Figure15b_formal_vs_approximate_sex_heterogeneity.jpg"), height_cm = 10, width_cm = 10)

cat(sprintf("\nOutputs: %s/Table50{,b,c,d,e,f}_*.csv, %s/Figure15{,b}_*.jpg\n", out_tab, out_fig))
cat("=== Script 22 (sex x response interaction) complete ===\n")
