#!/usr/bin/env Rscript
# Script 24: do the 39 cross-omics RA-susceptibility genes predict TNFi
# response, and differently in women and men?
#
# The 39 genes (CROSS_OMICS_39_BIOMARKERS.csv) were discovered in SEPARATE,
# UNPAIRED RA-vs-control cohorts (transcriptomic DEGs, methylation DMRs,
# eQTL/mQTL MR + coloc). Nothing in that file is about drug response. This
# script tests them in the Tao et al. 2021 response cohort (GSE138746 RNA-seq
# + GSE138653 EPIC, same 79 patients, PBMC, pre-treatment, EULAR response at
# 6 months), which is the first place expression and methylation of these
# genes can be measured in the same people.
#
#   0. Cell composition: EpiDISH RPC with the 12-cell-type EPIC reference
#      (cent12CT.m; Luo & Teschendorff 2023), collapsed to 6 lineages and
#      summarised by label-blind PCA (2 PCs used as covariates -- n=23 men
#      cannot carry 5 lineage covariates).
#   1. Per-gene response tests, per sex:
#        feature ~ drug + age + cellPC1 + cellPC2 + responder
#      and the formal pooled sex x response interaction (n=79):
#        feature ~ drug + age + cellPC1 + cellPC2 + sex * responder
#      Expression: limma on logCPM, moderated with the genome-wide prior
#      (all 18k genes), then the 39 extracted; BH within the 39.
#      Methylation: limma on M-values of every linked CpG and on a gene-level
#      score (mean M of the gene's "core" CpGs), prior from a 100k random
#      autosomal CpG background.
#   2. Set-level tests of the 39 as a pre-specified set (limma):
#        roast  -- self-contained rotation test (Wu et al. 2010), Mixed and
#                  directional with weights = RA direction (Up = responders
#                  more RA-like, Down = responders less RA-like)
#        camera -- competitive, inter-gene-correlation adjusted
#                  (Wu & Smyth 2012), vs all other genes
#      plus an a-priori RA-risk score per patient (mean z-score x RA sign;
#      no weights fitted on this cohort, so no CV is needed) with AUROC.
#   3. Label-permutation null (response shuffled within drug inside each
#      sex): number of the 39 genes at nominal p<0.05, and the RA-risk score
#      test. N_PERM env var (default 1000).
#   4. Matched expression-methylation coupling (cis-eQTM, as HELIX / FHS):
#      partial Spearman of expression vs each linked CpG and vs the gene
#      score, after regressing out sex, drug, age, response and cell PCs.
#      Compared against 2000 random expressed genes' promoter coupling, and
#      between sexes (Fisher z).
#   5. MHC sensitivity: every set-level test repeated for the 19 non-MHC and
#      20 MHC genes (the discovery coloc marks all MHC genes "unreliable").
#   6. Sensitivities: no cell adjustment; responder = good only vs no
#      (moderate dropped).
#
# Responder coding follows the rest of this project: good + moderate vs no.
# CpG coordinates (annotation and discovery DMRs) are hg19.
# Descriptive and hypothesis-driven: the gene set is fixed in advance from
# external cohorts, so no feature selection happens on this cohort.

suppressMessages({
  library(limma)
  library(EpiDISH)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(pROC)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(24)
base_dir <- "analyses/13_cross_omics_39_response"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
N_PERM <- as.integer(Sys.getenv("N_PERM", "1000"))
N_ROT <- as.integer(Sys.getenv("N_ROT", "9999"))

cat("\n===== Script 24: 39 cross-omics RA genes vs TNFi response (expression + methylation) =====\n")

## ---------------------------------------------------------------------
## Inputs
## ---------------------------------------------------------------------
g39 <- read_csv("CROSS_OMICS_39_BIOMARKERS.csv", show_col_types = FALSE) %>%
  mutate(MHC = as.logical(toupper(as.character(MHC))))
stopifnot(nrow(g39) == 39, !anyNA(g39$MHC))

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")

cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample), patient_id %in% colnames(rna_pbmc$logcpm))
stopifnot(all(cohort$response %in% c("good", "moderate", "no")), !anyNA(cohort$age))
ids <- cohort$patient_id
meta <- tibble(patient_id = ids,
               sex = factor(ifelse(cohort$sex == "f", "female", "male"), levels = c("female", "male")),
               responder = factor(ifelse(cohort$response == "no", "non", "resp"), levels = c("non", "resp")),
               response3 = cohort$response,
               drug = factor(cohort$treatment),
               age = cohort$age)
cat(sprintf("[cohort] n=%d (female %d, male %d; responder %d, non %d)\n", nrow(meta), sum(meta$sex == "female"),
            sum(meta$sex == "male"), sum(meta$responder == "resp"), sum(meta$responder == "non")))

meth_qc <- readRDS("data/processed/methylation_qc.rds")
stopifnot(all(ids %in% colnames(meth_qc$beta)))
beta <- meth_qc$beta[, ids]
mval_all <- meth_qc$mvalue[, ids]
rm(meth_qc); invisible(gc())

## ---------------------------------------------------------------------
## 0. Cell composition (EpiDISH RPC, cent12CT.m)
## ---------------------------------------------------------------------
data(cent12CT.m, package = "EpiDISH")
ref_cpg <- intersect(rownames(cent12CT.m), rownames(beta))
beta_ref <- beta[ref_cpg, ]
na_idx <- which(is.na(beta_ref), arr.ind = TRUE)
if (nrow(na_idx) > 0) beta_ref[na_idx] <- rowMeans(beta_ref, na.rm = TRUE)[na_idx[, 1]]
cf12 <- epidish(beta.m = beta_ref, ref.m = cent12CT.m[ref_cpg, ], method = "RPC")$estF
rm(beta_ref); invisible(gc())
lineage <- tibble(patient_id = rownames(cf12),
                  CD4T = cf12[, "CD4Tnv"] + cf12[, "CD4Tmem"] + cf12[, "Treg"],
                  CD8T = cf12[, "CD8Tnv"] + cf12[, "CD8Tmem"],
                  B = cf12[, "Bnv"] + cf12[, "Bmem"],
                  NK = cf12[, "NK"], Mono = cf12[, "Mono"],
                  Gran = cf12[, "Neu"] + cf12[, "Eos"] + cf12[, "Baso"])
cell_pca <- prcomp(as.matrix(lineage[, -1]), center = TRUE, scale. = TRUE)
cell_var <- summary(cell_pca)$importance["Proportion of Variance", 1:2]
meta <- meta %>% left_join(lineage, by = "patient_id") %>%
  mutate(cellPC1 = cell_pca$x[match(patient_id, lineage$patient_id), 1],
         cellPC2 = cell_pca$x[match(patient_id, lineage$patient_id), 2])
stopifnot(identical(meta$patient_id, ids))
cat(sprintf("[0] EpiDISH: %d/%d reference CpGs present; cell PC1+PC2 explain %.0f%% of lineage variance\n",
            length(ref_cpg), nrow(cent12CT.m), 100 * sum(cell_var)))

## Does composition itself differ by response, within sex?
cell_long <- meta %>% select(patient_id, sex, responder, drug, CD4T:Gran) %>%
  pivot_longer(CD4T:Gran, names_to = "lineage", values_to = "fraction")
cell_assoc <- cell_long %>% group_by(sex, lineage) %>%
  summarise(mean_resp = mean(fraction[responder == "resp"]), mean_non = mean(fraction[responder == "non"]),
            wilcox_p = wilcox.test(fraction[responder == "resp"], fraction[responder == "non"], exact = FALSE)$p.value,
            .groups = "drop") %>%
  group_by(sex) %>% mutate(wilcox_fdr = p.adjust(wilcox_p, "BH")) %>% ungroup()
write_csv(bind_cols(tibble(patient_id = rownames(cf12)), as_tibble(cf12)), file.path(out_tab, "Table51a_epidish_cent12CT_fractions.csv"))
write_csv(cell_assoc, file.path(out_tab, "Table51b_cell_lineage_vs_response_by_sex.csv"))
cat("    lineage vs response (Wilcoxon, per sex):\n")
print(cell_assoc %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Feature mapping: genes -> Ensembl rows; genes -> linked CpGs
## ---------------------------------------------------------------------
sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(rna_pbmc$logcpm), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  filter(!is.na(SYMBOL)) %>% distinct(ENSEMBL, .keep_all = TRUE)
expr_map <- sym_map %>% filter(SYMBOL %in% g39$gene) %>% distinct(SYMBOL, .keep_all = TRUE)
missing_expr <- setdiff(g39$gene, expr_map$SYMBOL)
if (length(missing_expr) > 0) {
  alias <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = missing_expr, keytype = "ALIAS", columns = "ENSEMBL")) %>%
    filter(ENSEMBL %in% rownames(rna_pbmc$logcpm)) %>% distinct(ALIAS, .keep_all = TRUE) %>% transmute(ENSEMBL, SYMBOL = ALIAS)
  expr_map <- bind_rows(expr_map, alias)
}
cat(sprintf("[map] expression: %d/39 genes pass the PBMC expression filter; absent: %s\n", nrow(expr_map),
            paste(setdiff(g39$gene, expr_map$SYMBOL), collapse = ", ")))

anno_u <- cpg_anno %>% filter(CpG %in% rownames(mval_all))
autosomal <- anno_u %>% distinct(CpG, Chromosome) %>% filter(!Chromosome %in% c("chrX", "chrY")) %>% pull(CpG)
promoter_regions <- c("TSS1500", "TSS200", "5'UTR", "1stExon")
parse_region <- function(s) {
  if (is.na(s) || s == "") return(NULL)
  m <- regmatches(s, regexec("^(chr[0-9XY]+):([0-9]+)-([0-9]+)$", s))[[1]]
  list(chr = m[2], start = as.integer(m[3]), end = as.integer(m[4]))
}
cpgs_in_region <- function(r) {
  if (is.null(r)) return(character(0))
  anno_u %>% filter(Chromosome == r$chr, Position >= r$start, Position <= r$end) %>% distinct(CpG) %>% pull(CpG)
}
links <- bind_rows(lapply(seq_len(nrow(g39)), function(i) {
  g <- g39[i, ]
  prom <- anno_u %>% filter(Gene == g$gene, Region %in% promoter_regions) %>% distinct(CpG) %>% pull(CpG)
  dmr_f <- cpgs_in_region(parse_region(g$DMR_F)); dmr_m <- cpgs_in_region(parse_region(g$DMR_M))
  mr <- if (!is.na(g$mQTL_MR_cpg) && g$mQTL_MR_cpg %in% rownames(mval_all)) g$mQTL_MR_cpg else character(0)
  bind_rows(tibble(gene = g$gene, CpG = mr, link = rep("MR_cpg", length(mr))),
            tibble(gene = g$gene, CpG = dmr_f, link = rep("DMR_female", length(dmr_f))),
            tibble(gene = g$gene, CpG = dmr_m, link = rep("DMR_male", length(dmr_m))),
            tibble(gene = g$gene, CpG = prom, link = rep("promoter", length(prom))))
})) %>% filter(CpG %in% autosomal)
## Core CpGs define the gene-level methylation score: discovery DMR CpGs where
## a DMR exists (the region actually implicated), else promoter CpGs, else
## the MR CpG.
core <- links %>% group_by(gene) %>%
  summarise(core_cpgs = list(if (any(grepl("^DMR", link))) unique(CpG[grepl("^DMR", link)])
                             else if (any(link == "promoter")) unique(CpG[link == "promoter"])
                             else unique(CpG[link == "MR_cpg"])),
            core_source = if (any(grepl("^DMR", link))) "DMR" else if (any(link == "promoter")) "promoter" else "MR_cpg",
            .groups = "drop")
link_summary <- links %>% group_by(gene) %>%
  summarise(n_linked_cpg = n_distinct(CpG), n_promoter = sum(link == "promoter"), n_dmr_cpg = n_distinct(CpG[grepl("^DMR", link)]),
            mr_cpg_on_array = any(link == "MR_cpg"), .groups = "drop") %>%
  left_join(core %>% mutate(n_core = lengths(core_cpgs)) %>% select(gene, core_source, n_core), by = "gene")
link_summary <- g39 %>% select(gene) %>% left_join(link_summary, by = "gene")
## Probe masking (Zhou, Laird & Shen 2017, NAR 45:e22; EPIC mask from
## github.com/zhou-lab/InfiniumAnnotationV1). Masking is per probe ID, so
## the hg38 file applies to this hg19-annotated data. Probes absent from the
## file carry no mask. The QC (script 03) did not remove SNP/cross-reactive
## probes, which matters most in the polymorphic MHC region.
zhou_mask <- read_tsv("data/raw/probe_masks/EPIC.hg38.mask.tsv.gz", show_col_types = FALSE) %>%
  transmute(CpG = Probe_ID, zhou_M_general = as.logical(M_general), zhou_mask = maskUniq)
links <- links %>% left_join(zhou_mask, by = "CpG") %>% mutate(zhou_M_general = coalesce(zhou_M_general, FALSE))
masked_cpgs <- unique(links$CpG[links$zhou_M_general])
cat(sprintf("[mask] %d/%d linked CpGs are on the Zhou M_general mask\n", length(masked_cpgs), n_distinct(links$CpG)))
write_csv(links, file.path(out_tab, "Table51c_linked_cpgs_per_gene.csv"))
write_csv(link_summary, file.path(out_tab, "Table51d_linked_cpg_summary.csv"))
cat(sprintf("[map] methylation: %d linked autosomal CpGs over %d/39 genes (core source: %s)\n",
            n_distinct(links$CpG), n_distinct(links$gene), paste(names(table(core$core_source)), table(core$core_source), sep = "=", collapse = ", ")))

## Mean-impute NAs per probe (as scripts 05/22) on the working CpG subset.
impute_rows <- function(M) {
  na <- which(is.na(M), arr.ind = TRUE)
  if (nrow(na) > 0) M[na] <- rowMeans(M, na.rm = TRUE)[na[, 1]]
  M[rowSums(is.na(M)) == 0, , drop = FALSE]
}
set_cpgs <- unique(links$CpG)
bg_cpgs <- sample(setdiff(autosomal, set_cpgs), min(100000, length(setdiff(autosomal, set_cpgs))))
mval <- impute_rows(mval_all[c(set_cpgs, bg_cpgs), ])

## Gene-level scores: the 39 (core CpGs) + promoter score for every gene
## (background for camera and for the eQTM benchmark).
gene_score <- function(cpgs) { cpgs <- intersect(cpgs, rownames(mval)); if (length(cpgs) == 0) return(rep(NA_real_, ncol(mval))); colMeans(mval[cpgs, , drop = FALSE]) }
score39 <- t(sapply(setNames(core$core_cpgs, core$gene), gene_score))
prom_all <- anno_u %>% filter(Region %in% promoter_regions, CpG %in% autosomal, !is.na(Gene)) %>% distinct(CpG, Gene)
prom_M <- impute_rows(mval_all[intersect(unique(prom_all$CpG), rownames(mval_all)), ])
prom_all <- prom_all %>% filter(CpG %in% rownames(prom_M))
prom_score <- rowsum(prom_M[prom_all$CpG, ], prom_all$Gene)
prom_score <- prom_score / as.vector(table(prom_all$Gene)[rownames(prom_score)])
prom_score <- prom_score[, ids]
rm(prom_M, mval_all); invisible(gc())
## For the 39, replace the promoter score with the core score in the
## gene-score matrix used for camera (core == promoter for most genes).
gscore <- prom_score
gscore[intersect(rownames(score39), rownames(gscore)), ] <- score39[intersect(rownames(score39), rownames(gscore)), ]
extra <- setdiff(rownames(score39), rownames(gscore))
if (length(extra) > 0) gscore <- rbind(gscore, score39[extra, , drop = FALSE])
gscore <- gscore[rowSums(is.na(gscore)) == 0, ]
cat(sprintf("[map] gene-level methylation scores: %d genes (39-set present: %d)\n", nrow(gscore), sum(g39$gene %in% rownames(gscore))))

## RA direction per sex (from discovery): expression sign of RA logFC; a sex
## without its own DEG call borrows the other sex's sign. Methylation
## direction: discovery DMR mean difference, else the expected inverse of
## the expression direction.
ra_dir <- g39 %>% transmute(gene, MHC,
                            expr_F = sign(coalesce(logFC_F, logFC_M)), expr_M = sign(coalesce(logFC_M, logFC_F)),
                            meth_F = coalesce(sign(DMR_meandiff_F), sign(DMR_meandiff_M), -sign(coalesce(logFC_F, logFC_M))),
                            meth_M = coalesce(sign(DMR_meandiff_M), sign(DMR_meandiff_F), -sign(coalesce(logFC_M, logFC_F))))

## ---------------------------------------------------------------------
## 1. Per-gene response tests
## ---------------------------------------------------------------------
Yexpr <- rna_pbmc$logcpm[, ids]
covars_cell <- "drug + age + cellPC1 + cellPC2"
covars_nocell <- "drug + age"

per_sex_fit <- function(Y, sx, covars, resp_levels = NULL) {
  keep <- meta$sex == sx
  d <- meta[keep, ]
  if (!is.null(resp_levels)) { keep2 <- d$response3 %in% resp_levels; d <- d[keep2, ]; keep[keep] <- keep2 }
  X <- model.matrix(as.formula(paste("~", covars, "+ responder")), data = d)
  fit <- eBayes(lmFit(Y[, keep, drop = FALSE], X))
  tt <- topTable(fit, coef = "responderresp", number = Inf, sort.by = "none", confint = TRUE)
  tibble(feature = rownames(Y), logFC = tt$logFC, CI.L = tt$CI.L, CI.R = tt$CI.R, t = tt$t, p = tt$P.Value, n = nrow(d))
}
interaction_fit <- function(Y, covars) {
  X <- model.matrix(as.formula(paste("~", covars, "+ sex * responder")), data = meta)
  colnames(X) <- make.names(colnames(X))
  cm <- makeContrasts(female = responderresp, male = responderresp + sexmale.responderresp, interaction = sexmale.responderresp, levels = X)
  fit <- eBayes(contrasts.fit(lmFit(Y, X), cm))
  tt <- topTable(fit, coef = "interaction", number = Inf, sort.by = "none", confint = TRUE)
  tibble(feature = rownames(Y), interaction_logFC = tt$logFC, interaction_CI.L = tt$CI.L, interaction_CI.R = tt$CI.R, interaction_p = tt$P.Value)
}
run_gene_tests <- function(Y, feats, covars, resp_levels = NULL) {
  f <- per_sex_fit(Y, "female", covars, resp_levels) %>% filter(feature %in% feats)
  m <- per_sex_fit(Y, "male", covars, resp_levels) %>% filter(feature %in% feats)
  i <- if (is.null(resp_levels)) interaction_fit(Y, covars) %>% filter(feature %in% feats) else NULL
  out <- f %>% rename_with(~ paste0("female_", .x), -feature) %>%
    left_join(m %>% rename_with(~ paste0("male_", .x), -feature), by = "feature") %>%
    mutate(female_fdr39 = p.adjust(female_p, "BH"), male_fdr39 = p.adjust(male_p, "BH"))
  if (!is.null(i)) out <- out %>% left_join(i, by = "feature") %>% mutate(interaction_fdr39 = p.adjust(interaction_p, "BH"))
  out
}

## 1a. Expression (genome-wide prior, 39 extracted)
expr_res <- run_gene_tests(Yexpr, expr_map$ENSEMBL, covars_cell) %>%
  left_join(expr_map, by = c("feature" = "ENSEMBL")) %>% rename(gene = SYMBOL, ensembl_id = feature) %>%
  left_join(ra_dir, by = "gene") %>%
  mutate(female_opposes_RA = sign(female_logFC) == -expr_F, male_opposes_RA = sign(male_logFC) == -expr_M) %>%
  relocate(gene, ensembl_id, MHC)
write_csv(expr_res, file.path(out_tab, "Table52a_expression_response_39genes.csv"))

## 1b. Methylation: gene-level core score (background = promoter scores of all genes)
meth_gene_res <- run_gene_tests(gscore, intersect(g39$gene, rownames(gscore)), covars_cell) %>%
  rename(gene = feature) %>% left_join(ra_dir, by = "gene") %>% left_join(core %>% select(gene, core_source), by = "gene") %>%
  mutate(female_opposes_RA = sign(female_logFC) == -meth_F, male_opposes_RA = sign(male_logFC) == -meth_M) %>% relocate(gene, MHC, core_source)
write_csv(meth_gene_res, file.path(out_tab, "Table52b_methylation_gene_score_response_39genes.csv"))

## 1c. Methylation: every linked CpG (prior from 100k random autosomal CpGs); BH over all linked CpGs
meth_cpg_res <- run_gene_tests(mval, intersect(set_cpgs, rownames(mval)), covars_cell) %>% rename(CpG = feature) %>%
  mutate(female_fdr_linked = p.adjust(female_p, "BH"), male_fdr_linked = p.adjust(male_p, "BH"), interaction_fdr_linked = p.adjust(interaction_p, "BH")) %>%
  select(-female_fdr39, -male_fdr39, -interaction_fdr39) %>%
  left_join(links %>% group_by(CpG) %>% summarise(genes = paste(unique(gene), collapse = ";"), links = paste(unique(link), collapse = ";"),
                                                  zhou_M_general = any(zhou_M_general), .groups = "drop"), by = "CpG") %>%
  relocate(CpG, genes, links) %>% arrange(pmin(female_p, male_p))
write_csv(meth_cpg_res, file.path(out_tab, "Table52c_methylation_linked_cpg_response.csv"))

hit_summary <- function(df, label) tibble(
  analysis = label, n_features = nrow(df),
  female_p05 = sum(df$female_p < 0.05), female_fdr10 = sum(df$female_fdr39 < 0.1, na.rm = TRUE),
  male_p05 = sum(df$male_p < 0.05), male_fdr10 = sum(df$male_fdr39 < 0.1, na.rm = TRUE),
  interaction_p05 = if ("interaction_p" %in% names(df)) sum(df$interaction_p < 0.05) else NA_integer_,
  interaction_fdr10 = if ("interaction_fdr39" %in% names(df)) sum(df$interaction_fdr39 < 0.1, na.rm = TRUE) else NA_integer_,
  expected_p05 = 0.05 * nrow(df))
cat("[1] Per-gene response tests (cell-adjusted):\n")
print(bind_rows(hit_summary(expr_res, "expression"), hit_summary(meth_gene_res, "methylation gene score")) %>% as.data.frame(), row.names = FALSE)
cat(sprintf("    linked CpGs: %d; female p<0.05 = %d, male p<0.05 = %d, interaction p<0.05 = %d; any FDR<0.1 (over linked CpGs) = %d\n",
            nrow(meth_cpg_res), sum(meth_cpg_res$female_p < 0.05), sum(meth_cpg_res$male_p < 0.05), sum(meth_cpg_res$interaction_p < 0.05),
            sum(pmin(meth_cpg_res$female_fdr_linked, meth_cpg_res$male_fdr_linked, meth_cpg_res$interaction_fdr_linked) < 0.1)))

## ---------------------------------------------------------------------
## 2. Set-level tests (roast self-contained, camera competitive), + MHC split
## ---------------------------------------------------------------------
sets <- list(all39 = g39$gene, nonMHC19 = g39$gene[!g39$MHC], MHC20 = g39$gene[g39$MHC])
set_tests <- function(Y, feat_gene, sx, covars, weights_col, omic, resp_levels = NULL) {
  keep <- meta$sex == sx
  d <- meta[keep, ]
  if (!is.null(resp_levels)) { keep2 <- d$response3 %in% resp_levels; d <- d[keep2, ]; keep[keep] <- keep2 }
  X <- model.matrix(as.formula(paste("~", covars, "+ responder")), data = d)
  Ys <- Y[, keep, drop = FALSE]
  bind_rows(lapply(names(sets), function(s) {
    idx <- which(feat_gene %in% sets[[s]])
    w <- ra_dir[[weights_col]][match(feat_gene[idx], ra_dir$gene)]
    set.seed(2400)
    r_mixed <- roast(Ys, index = idx, design = X, contrast = "responderresp", nrot = N_ROT)
    set.seed(2401)
    r_dir <- roast(Ys, index = idx, design = X, contrast = "responderresp", gene.weights = w, nrot = N_ROT)
    cam <- camera(Ys, index = idx, design = X, contrast = "responderresp")
    cam_est <- camera(Ys, index = idx, design = X, contrast = "responderresp", inter.gene.cor = NA)
    tibble(omic = omic, sex = sx, set = s, n_genes = length(idx), n = nrow(d),
           roast_mixed_p = r_mixed$p.value["Mixed", "P.Value"],
           roast_resp_more_RA_like_p = r_dir$p.value["Up", "P.Value"],
           roast_resp_less_RA_like_p = r_dir$p.value["Down", "P.Value"],
           camera_direction = cam$Direction, camera_p = cam$PValue,
           camera_estcor_direction = cam_est$Direction, camera_estcor_p = cam_est$PValue)
  }))
}
expr_gene_vec <- sym_map$SYMBOL[match(rownames(Yexpr), sym_map$ENSEMBL)]
expr_gene_vec[rownames(Yexpr) %in% expr_map$ENSEMBL] <- expr_map$SYMBOL[match(rownames(Yexpr)[rownames(Yexpr) %in% expr_map$ENSEMBL], expr_map$ENSEMBL)]
expr_gene_vec[is.na(expr_gene_vec)] <- ""
set_res <- bind_rows(
  set_tests(Yexpr, expr_gene_vec, "female", covars_cell, "expr_F", "expression"),
  set_tests(Yexpr, expr_gene_vec, "male", covars_cell, "expr_M", "expression"),
  set_tests(gscore, rownames(gscore), "female", covars_cell, "meth_F", "methylation"),
  set_tests(gscore, rownames(gscore), "male", covars_cell, "meth_M", "methylation"))
write_csv(set_res, file.path(out_tab, "Table53_set_level_roast_camera.csv"))
cat("[2] Set-level tests (cell-adjusted; roast nrot=", N_ROT, "):\n", sep = "")
print(set_res %>% select(omic, sex, set, n_genes, roast_mixed_p, roast_resp_less_RA_like_p, roast_resp_more_RA_like_p, camera_direction, camera_p) %>%
        mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)

## A-priori RA-risk score per patient (no weights learned from this cohort).
ra_score <- function(Y, feat_gene, genes, dir_col) {
  idx <- match(genes, feat_gene); ok <- !is.na(idx)
  Z <- t(scale(t(Y[idx[ok], , drop = FALSE])))
  colMeans(Z * ra_dir[[dir_col]][match(genes[ok], ra_dir$gene)])
}
score_df <- bind_rows(lapply(c("female", "male"), function(sx) {
  keep <- meta$sex == sx
  bind_rows(lapply(names(sets), function(s) {
    bind_rows(
      tibble(omic = "expression", set = s, patient_id = ids[keep],
             score = ra_score(Yexpr[, keep], expr_gene_vec, sets[[s]], if (sx == "female") "expr_F" else "expr_M")),
      tibble(omic = "methylation", set = s, patient_id = ids[keep],
             score = ra_score(gscore[, keep], rownames(gscore), sets[[s]], if (sx == "female") "meth_F" else "meth_M")))
  }))
})) %>% left_join(meta, by = "patient_id")
score_test <- function(df, covars) {
  fit <- lm(as.formula(paste("score ~", covars, "+ responder")), data = df)
  co <- summary(fit)$coefficients["responderresp", ]
  roc_obj <- suppressMessages(roc(df$responder, df$score, levels = c("non", "resp"), direction = ">", quiet = TRUE))
  ci_auc <- as.numeric(ci.auc(roc_obj, method = "delong"))
  tibble(n = nrow(df), resp_minus_non = unname(co["Estimate"]), p = unname(co["Pr(>|t|)"]),
         AUROC_lower_score_resp = ci_auc[2], AUROC_CI_L = ci_auc[1], AUROC_CI_R = ci_auc[3])
}
score_res <- score_df %>% group_by(omic, set, sex) %>% group_modify(~ score_test(.x, covars_cell)) %>% ungroup()

## ---------------------------------------------------------------------
## 3. Label-permutation null. Response is shuffled within sex x drug
## (preserves sex, drug and their responder counts), then EVERY test is
## refitted on the same permuted labels: per-sex response and pooled
## interaction for the 39 expression genes and 39 methylation gene scores,
## and the RA-risk scores. Outputs:
##   - count of the 39 at nominal p<0.05 vs its null (set-level evidence)
##   - per-gene permutation p (calibrates the parametric p; analysis 11
##     showed parametric methylation p-values are inflated in this cohort)
##   - Westfall-Young single-step minP FWER across the 39 per test
## The moderation prior uses the set + 3000 random background features.
## ---------------------------------------------------------------------
perm_all <- function(seed) {
  set.seed(seed); r <- as.character(meta$responder)
  for (g in split(seq_len(nrow(meta)), interaction(meta$sex, meta$drug, drop = TRUE))) r[g] <- sample(r[g])
  factor(r, levels = c("non", "resp"))
}
pvals_3 <- function(Y, feats, resp) {
  d <- meta; d$responder <- resp
  one_sex <- function(sx) {
    keep <- d$sex == sx
    X <- model.matrix(as.formula(paste("~", covars_cell, "+ responder")), data = d[keep, ])
    eBayes(lmFit(Y[, keep], X))$p.value[feats, "responderresp"]
  }
  X <- model.matrix(as.formula(paste("~", covars_cell, "+ sex * responder")), data = d)
  list(female = one_sex("female"), male = one_sex("male"),
       interaction = eBayes(lmFit(Y, X))$p.value[feats, "sexmale:responderresp"])
}
score_diff <- function(resp) {
  sd <- score_df %>% filter(set == "all39") %>% mutate(responder = resp[match(patient_id, ids)])
  sd %>% group_by(omic, sex) %>%
    summarise(stat = abs(coef(lm(as.formula(paste("score ~", covars_cell, "+ responder")), data = pick(everything())))["responderresp"]), .groups = "drop") %>%
    mutate(key = paste(omic, sex, sep = "_")) %>% { setNames(.$stat, .$key) }
}
feat_expr <- expr_map$ENSEMBL
feat_meth <- intersect(g39$gene, rownames(gscore))
perm_expr_Y <- Yexpr[unique(c(feat_expr, sample(setdiff(rownames(Yexpr), feat_expr), 3000))), ]
perm_meth_Y <- gscore[unique(c(feat_meth, sample(setdiff(rownames(gscore), feat_meth), 3000))), ]
obs_e <- pvals_3(perm_expr_Y, feat_expr, meta$responder)
obs_m <- pvals_3(perm_meth_Y, feat_meth, meta$responder)
obs_score <- score_diff(meta$responder)
cat(sprintf("[3] Permutation null: %d label permutations (within sex x drug)...\n", N_PERM))
null_list <- lapply(seq_len(N_PERM), function(b) {
  resp <- perm_all(240000 + b)
  list(e = pvals_3(perm_expr_Y, feat_expr, resp), m = pvals_3(perm_meth_Y, feat_meth, resp), s = score_diff(resp))
})
perm_summary <- function(obs, which_omic, feats, labels) {
  bind_rows(lapply(c("female", "male", "interaction"), function(tst) {
    nullP <- sapply(null_list, function(z) z[[which_omic]][[tst]])            # feats x N_PERM
    o <- obs[[tst]]
    tibble(feature = feats, gene = labels, test = tst, p_parametric = unname(o),
           p_perm = (1 + rowSums(nullP <= o)) / (1 + N_PERM),
           p_fwer_minP = vapply(o, function(x) (1 + sum(apply(nullP, 2, min) <= x)) / (1 + N_PERM), numeric(1)))
  }))
}
perm_gene <- bind_rows(
  perm_summary(obs_e, "e", feat_expr, expr_map$SYMBOL[match(feat_expr, expr_map$ENSEMBL)]) %>% mutate(omic = "expression"),
  perm_summary(obs_m, "m", feat_meth, feat_meth) %>% mutate(omic = "methylation")) %>% relocate(omic)
write_csv(perm_gene, file.path(out_tab, "Table54b_permutation_per_gene_minP.csv"))
count_row <- function(obs, which_omic, tst, omic) {
  nulln <- sapply(null_list, function(z) sum(z[[which_omic]][[tst]] < 0.05))
  tibble(omic = omic, test = tst, n_features = length(obs[[tst]]), obs_hits_p05 = sum(obs[[tst]] < 0.05),
         null_mean_hits = mean(nulln), null_q95_hits = unname(quantile(nulln, 0.95)),
         perm_p = (1 + sum(nulln >= sum(obs[[tst]] < 0.05))) / (1 + N_PERM), n_perm = N_PERM)
}
perm_res <- bind_rows(lapply(c("female", "male", "interaction"), function(tst)
  bind_rows(count_row(obs_e, "e", tst, "expression"), count_row(obs_m, "m", tst, "methylation"))))
write_csv(perm_res, file.path(out_tab, "Table54_permutation_null_39genes.csv"))
null_score <- do.call(rbind, lapply(null_list, `[[`, "s"))
score_perm <- tibble(key = names(obs_score), obs = obs_score) %>%
  mutate(perm_p_all39 = vapply(key, function(k) (1 + sum(null_score[, k] >= obs_score[k])) / (1 + N_PERM), numeric(1))) %>%
  mutate(omic = sub("_.*$", "", key), sex = sub("^.*_", "", key), set = "all39") %>% select(-obs, -key)
score_res <- score_res %>% left_join(score_perm, by = c("omic", "sex", "set"))
write_csv(score_res, file.path(out_tab, "Table53b_RA_risk_score_vs_response.csv"))
print(perm_res %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)
cat("    genes with permutation minP FWER < 0.1:\n")
print(perm_gene %>% filter(p_fwer_minP < 0.1) %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)
cat("    RA-risk score (responder - non; AUROC = lower score predicts response):\n")
print(score_res %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## 4. Matched expression-methylation coupling (cis-eQTM)
## ---------------------------------------------------------------------
resid_on <- function(Y, keep, covars) {
  X <- model.matrix(as.formula(paste("~", covars)), data = meta[keep, ])
  t(lm.fit(X, t(Y[, keep, drop = FALSE]))$residuals)
}
eqtm_strata <- list(pooled = list(keep = rep(TRUE, nrow(meta)), covars = paste("sex + responder +", covars_cell)),
                    female = list(keep = meta$sex == "female", covars = paste("responder +", covars_cell)),
                    male = list(keep = meta$sex == "male", covars = paste("responder +", covars_cell)))
pairs39 <- bind_rows(
  links %>% filter(gene %in% expr_map$SYMBOL, CpG %in% rownames(mval)) %>% group_by(gene, CpG) %>%
    summarise(link = paste(unique(link), collapse = ";"), .groups = "drop") %>% mutate(meth_feature = CpG),
  tibble(gene = intersect(expr_map$SYMBOL, rownames(gscore)), CpG = NA_character_, link = "gene_score") %>% mutate(meth_feature = paste0("score:", gene)))
eqtm <- bind_rows(lapply(names(eqtm_strata), function(st) {
  s <- eqtm_strata[[st]]
  Rexpr <- resid_on(Yexpr[expr_map$ENSEMBL, , drop = FALSE], s$keep, s$covars); rownames(Rexpr) <- expr_map$SYMBOL
  Rcpg <- resid_on(mval[intersect(pairs39$CpG, rownames(mval)), , drop = FALSE], s$keep, s$covars)
  Rscore <- resid_on(gscore[intersect(expr_map$SYMBOL, rownames(gscore)), , drop = FALSE], s$keep, s$covars)
  bind_rows(lapply(seq_len(nrow(pairs39)), function(k) {
    pr <- pairs39[k, ]
    m <- if (pr$link == "gene_score") Rscore[pr$gene, ] else Rcpg[pr$CpG, ]
    ct <- suppressWarnings(cor.test(Rexpr[pr$gene, ], m, method = "spearman", exact = FALSE))
    tibble(stratum = st, gene = pr$gene, CpG = pr$CpG, link = pr$link, n = sum(s$keep), rho = unname(ct$estimate), p = ct$p.value)
  }))
})) %>% group_by(stratum) %>% mutate(fdr = p.adjust(p, "BH")) %>% ungroup()

## Sex difference in coupling (Fisher z on Spearman; variance 1.06/(n-3), Fieller et al. 1957)
eqtm_sex <- eqtm %>% filter(stratum != "pooled") %>% select(stratum, gene, CpG, link, n, rho) %>%
  pivot_wider(names_from = stratum, values_from = c(n, rho)) %>%
  mutate(z = (atanh(rho_female) - atanh(rho_male)) / sqrt(1.06 / (n_female - 3) + 1.06 / (n_male - 3)),
         sexdiff_p = 2 * pnorm(-abs(z))) %>% mutate(sexdiff_fdr = p.adjust(sexdiff_p, "BH"))
eqtm_out <- eqtm %>% pivot_wider(id_cols = c(gene, CpG, link), names_from = stratum, values_from = c(rho, p, fdr)) %>%
  left_join(eqtm_sex %>% select(gene, CpG, link, sexdiff_p, sexdiff_fdr), by = c("gene", "CpG", "link")) %>%
  left_join(g39 %>% select(gene, MHC, meth_vs_expr_F, meth_vs_expr_M), by = "gene") %>% arrange(p_pooled)
write_csv(eqtm_out, file.path(out_tab, "Table55a_eQTM_matched_coupling_39genes.csv"))

## Benchmark: gene-score coupling of the 39 vs 2000 random expressed genes' promoter score (pooled)
bg_genes <- setdiff(intersect(sym_map$SYMBOL, rownames(gscore)), g39$gene)
set.seed(2455)
bg_genes <- sample(bg_genes, min(2000, length(bg_genes)))
bg_ens <- sym_map$ENSEMBL[match(bg_genes, sym_map$SYMBOL)]
s <- eqtm_strata$pooled
Rbg_e <- resid_on(Yexpr[bg_ens, , drop = FALSE], s$keep, s$covars)
Rbg_m <- resid_on(gscore[bg_genes, , drop = FALSE], s$keep, s$covars)
bg_rho <- vapply(seq_along(bg_genes), function(k) cor(Rbg_e[k, ], Rbg_m[k, ], method = "spearman"), numeric(1))
set_rho <- eqtm %>% filter(stratum == "pooled", link == "gene_score")
eqtm_bench <- tibble(set = c("all39", "nonMHC19", "MHC20")) %>% rowwise() %>%
  mutate(n_genes = sum(set_rho$gene %in% sets[[set]]),
         median_rho_set = median(set_rho$rho[set_rho$gene %in% sets[[set]]]),
         frac_negative_set = mean(set_rho$rho[set_rho$gene %in% sets[[set]]] < 0),
         frac_fdr10_set = mean(set_rho$fdr[set_rho$gene %in% sets[[set]]] < 0.1),
         median_rho_background = median(bg_rho), frac_negative_background = mean(bg_rho < 0),
         wilcox_p_vs_background = wilcox.test(set_rho$rho[set_rho$gene %in% sets[[set]]], bg_rho, exact = FALSE)$p.value,
         wilcox_p_absrho_vs_background = wilcox.test(abs(set_rho$rho[set_rho$gene %in% sets[[set]]]), abs(bg_rho), exact = FALSE)$p.value) %>%
  ungroup() %>% mutate(n_background = length(bg_rho))
write_csv(eqtm_bench, file.path(out_tab, "Table55b_eQTM_39genes_vs_random_background.csv"))
cat("[4] Matched eQTM coupling (pooled, gene score):\n")
print(set_rho %>% select(gene, rho, p, fdr) %>% arrange(rho) %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)
print(eqtm_bench %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame(), row.names = FALSE)
cat(sprintf("    sex-differential coupling: %d pairs at p<0.05 of %d; FDR<0.1 = %d\n",
            sum(eqtm_sex$sexdiff_p < 0.05, na.rm = TRUE), nrow(eqtm_sex), sum(eqtm_sex$sexdiff_fdr < 0.1, na.rm = TRUE)))

## ---------------------------------------------------------------------
## 5-6. Sensitivities: no cell adjustment; good vs no (moderate dropped)
## ---------------------------------------------------------------------
sens <- bind_rows(
  hit_summary(run_gene_tests(Yexpr, expr_map$ENSEMBL, covars_nocell), "expression | no cell adjustment"),
  hit_summary(run_gene_tests(gscore, intersect(g39$gene, rownames(gscore)), covars_nocell), "methylation score | no cell adjustment"),
  hit_summary(run_gene_tests(Yexpr, expr_map$ENSEMBL, covars_cell, resp_levels = c("good", "no")), "expression | good vs no"),
  hit_summary(run_gene_tests(gscore, intersect(g39$gene, rownames(gscore)), covars_cell, resp_levels = c("good", "no")), "methylation score | good vs no"))
sens_sets <- bind_rows(
  set_tests(Yexpr, expr_gene_vec, "female", covars_nocell, "expr_F", "expression") %>% mutate(sensitivity = "no cell adjustment"),
  set_tests(Yexpr, expr_gene_vec, "male", covars_nocell, "expr_M", "expression") %>% mutate(sensitivity = "no cell adjustment"),
  set_tests(gscore, rownames(gscore), "female", covars_nocell, "meth_F", "methylation") %>% mutate(sensitivity = "no cell adjustment"),
  set_tests(gscore, rownames(gscore), "male", covars_nocell, "meth_M", "methylation") %>% mutate(sensitivity = "no cell adjustment"),
  set_tests(Yexpr, expr_gene_vec, "female", covars_cell, "expr_F", "expression", c("good", "no")) %>% mutate(sensitivity = "good vs no"),
  set_tests(Yexpr, expr_gene_vec, "male", covars_cell, "expr_M", "expression", c("good", "no")) %>% mutate(sensitivity = "good vs no"),
  set_tests(gscore, rownames(gscore), "female", covars_cell, "meth_F", "methylation", c("good", "no")) %>% mutate(sensitivity = "good vs no"),
  set_tests(gscore, rownames(gscore), "male", covars_cell, "meth_M", "methylation", c("good", "no")) %>% mutate(sensitivity = "good vs no"))
## Masked-probe sensitivity: rebuild the 39 core scores without Zhou M_general probes.
gscore_unmasked <- gscore
for (g in core$gene) {
  cp <- setdiff(intersect(core$core_cpgs[[which(core$gene == g)]], rownames(mval)), masked_cpgs)
  if (g %in% rownames(gscore_unmasked)) gscore_unmasked[g, ] <- if (length(cp) > 0) colMeans(mval[cp, , drop = FALSE]) else NA
}
gscore_unmasked <- gscore_unmasked[rowSums(is.na(gscore_unmasked)) == 0, ]
meth_unmasked_res <- run_gene_tests(gscore_unmasked, intersect(g39$gene, rownames(gscore_unmasked)), covars_cell) %>% rename(gene = feature)
write_csv(meth_unmasked_res, file.path(out_tab, "Table56c_methylation_gene_score_zhou_masked_probes_removed.csv"))
sens <- bind_rows(sens, hit_summary(meth_unmasked_res, "methylation score | Zhou-masked probes removed"))
write_csv(bind_rows(hit_summary(expr_res, "expression | primary"), hit_summary(meth_gene_res, "methylation score | primary"), sens),
          file.path(out_tab, "Table56a_sensitivity_gene_hits.csv"))
write_csv(sens_sets, file.path(out_tab, "Table56b_sensitivity_set_tests.csv"))
cat("[5-6] Sensitivity (per-gene hit counts):\n")
print(sens %>% as.data.frame(), row.names = FALSE)
cat("      set tests, min roast/camera p in any sensitivity row:",
    signif(min(c(sens_sets$roast_mixed_p, sens_sets$roast_resp_less_RA_like_p, sens_sets$roast_resp_more_RA_like_p, sens_sets$camera_p)), 3), "\n")

## ---------------------------------------------------------------------
## Figures (Frontiers in Immunology grayscale spec, as script 22)
## ---------------------------------------------------------------------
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

forest_df <- function(df, omic) {
  bind_rows(df %>% transmute(gene, MHC, sex = "Female", logFC = female_logFC, lo = female_CI.L, hi = female_CI.R, p = female_p),
            df %>% transmute(gene, MHC, sex = "Male", logFC = male_logFC, lo = male_CI.L, hi = male_CI.R, p = male_p)) %>%
    mutate(omic = omic)
}
fd <- bind_rows(forest_df(expr_res, "Expression (logCPM)"), forest_df(meth_gene_res, "Methylation (M-value score)"))
gene_order <- expr_res %>% arrange(MHC, female_logFC) %>% pull(gene)
fd <- fd %>% mutate(gene = factor(gene, levels = unique(c(gene_order, setdiff(g39$gene, gene_order)))),
                    region = ifelse(MHC, "MHC", "non-MHC"), nominal = ifelse(p < 0.05, "p < 0.05", "n.s."))
p16a <- ggplot(fd, aes(logFC, gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", color = "grey45", linewidth = 0.35) +
  geom_point(aes(shape = nominal, fill = region), size = 1.8) +
  scale_shape_manual(values = c("n.s." = 21, "p < 0.05" = 23), name = NULL) +
  scale_fill_manual(values = c("MHC" = "grey25", "non-MHC" = "white"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  facet_grid(~ omic + sex, scales = "free_x") +
  labs(x = "Responder vs non-responder (95% CI), adjusted for drug, age, cell PCs", y = NULL) +
  theme_frontiers + theme(axis.text.y = element_text(size = 6.5), strip.text = element_text(size = 7))
save_frontiers_fig(p16a, file.path(out_fig, "Figure16a_forest_39genes_response_by_sex.jpg"), height_cm = 16)

p16b <- ggplot(score_df %>% filter(set == "all39") %>% mutate(omic = recode(omic, expression = "Expression RA-risk score", methylation = "Methylation RA-risk score"),
                                                            sex = recode(sex, female = "Female", male = "Male")),
               aes(responder, score)) +
  geom_boxplot(outlier.shape = NA, fill = "grey85", width = 0.55) +
  geom_jitter(width = 0.12, height = 0, shape = 16, size = 1, alpha = 0.7) +
  facet_grid(omic ~ sex, scales = "free_y") +
  scale_x_discrete(labels = c(non = "Non-responder", resp = "Responder")) +
  labs(x = NULL, y = "Mean z-score x RA direction (higher = more RA-like)") + theme_frontiers
save_frontiers_fig(p16b, file.path(out_fig, "Figure16b_RA_risk_score_by_sex_response.jpg"), height_cm = 12, width_cm = 12)

p16c <- ggplot() +
  geom_histogram(data = tibble(rho = bg_rho), aes(rho, after_stat(density)), bins = 40, fill = "grey80", color = "grey50", linewidth = 0.2) +
  geom_rug(data = set_rho %>% left_join(g39 %>% select(gene, MHC), by = "gene") %>% mutate(region = ifelse(MHC, "MHC", "non-MHC")),
           aes(rho, linetype = region), linewidth = 0.6, length = unit(0.08, "npc")) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  labs(x = "Partial Spearman rho, expression vs promoter/DMR methylation (pooled, n=79)", y = "Density (2000 random genes)", linetype = "39-gene set") +
  theme_frontiers
save_frontiers_fig(p16c, file.path(out_fig, "Figure16c_eQTM_39genes_vs_background.jpg"), height_cm = 9, width_cm = 14)

p16d <- ggplot(cell_long %>% mutate(sex = recode(sex, female = "Female", male = "Male")), aes(lineage, fraction, fill = responder)) +
  geom_boxplot(outlier.size = 0.4, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = c(non = "white", resp = "grey55"), labels = c(non = "Non-responder", resp = "Responder"), name = NULL) +
  facet_wrap(~ sex) + labs(x = NULL, y = "EpiDISH fraction (cent12CT, collapsed)") + theme_frontiers
save_frontiers_fig(p16d, file.path(out_fig, "Figure16d_cell_composition_by_sex_response.jpg"), height_cm = 9)

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/24_sessionInfo.txt"))
cat(sprintf("\nOutputs: %s/Table51-56*.csv, %s/Figure16{a,b,c,d}_*.jpg\n", out_tab, out_fig))
cat("=== Script 24 (39 cross-omics genes vs response) complete ===\n")
