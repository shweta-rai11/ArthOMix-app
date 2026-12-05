#!/usr/bin/env Rscript
# 04_holdout_validation_biomarker_regions.R -- tests the differentially methylated regions of the
# cross-omics biomarker genes in the 30% held-out methylation partition of GSE42861 (146 women, 58 men;
# none used to call the regions). For each region significant at discovery (region-level FDR < 0.05,
# training partition), the mean M-value of its CpGs is modelled in the held-out samples of the same sex:
#   region score ~ group + age + smoking + estimated cell-type fractions
# (the discovery model without surrogate variables, which cannot be estimated out of sample). Cell-type
# fractions are estimated per sample with the same reference as at discovery. Reported per region:
# direction agreement with discovery and a one-sided p-value in the discovery direction.
suppressMessages({library(data.table); library(limma); library(EpiDISH); library(GenomicRanges)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- normalizePath(file.path(here, "..", ".."))
P <- file.path(root, "00_shared_data/methylomics_chapter_3/data/processed")
fread2 <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)
m <- fread2(file.path(root, "03_overlap_network_and_direction_tests/tables/script_output/MASTER_cross_omics_gene_by_sex.csv"))

ph <- as.data.table(readRDS(file.path(P, "gse42861_internal_panel_frozen.rds"))$pheno)
ph <- ph[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
split <- rbind(readRDS(file.path(P, "traintest_split_female.rds")), readRDS(file.path(P, "traintest_split_male.rds")))
ph <- merge(ph, split, by = "gsm"); stopifnot(nrow(ph) == 687)
te <- ph[fold == "test"]
cat("held-out samples:\n"); print(te[, .N, by = .(sex, group)][order(sex, group)])

beta <- readRDS(file.path(P, "beta_raw.rds")); stopifnot(all(te$gsm %in% colnames(beta)))
beta <- beta[, te$gsm]; gc()
data(centDHSbloodDMC.m); common <- intersect(rownames(centDHSbloodDMC.m), rownames(beta))
frac <- epidish(beta.m = beta[common, ], ref.m = centDHSbloodDMC.m[common, ], method = "RPC")$estF
te <- cbind(te, as.data.table(frac))
ct <- colnames(frac); adj_ct <- setdiff(ct, ct[which.max(colMeans(frac))])
pos <- as.data.table(readRDS(file.path(P, "cpg_positions_450k.rds")))[cpg %in% rownames(beta), .(cpg, chr, start = pos, end = pos)]
setkey(pos, chr, start, end)
dmr_all <- readRDS(file.path(P, "dmr_sexstratified.rds"))
SX <- c(female = "F", male = "M"); per_region <- list(); summ <- list()

for (sx in names(SX)) {
  d <- as.data.table(as.data.frame(dmr_all[[sx]])); d[, dmr_fdr := p.adjust(Stouffer, "BH")]
  d[, dmr_id := sprintf("%s:%d-%d", seqnames, start, end)]; d[, chr := as.character(seqnames)]
  dk <- d[, .(chr, start, end, dmr_id)]; setkey(dk, chr, start, end)
  cin <- foverlaps(pos, dk, nomatch = NULL)[, .(cpg, dmr_id)]
  s <- te[sex == SX[sx]]
  B <- beta[cin$cpg, s$gsm]; B <- pmin(pmax(B, 1e-6), 1 - 1e-6); M <- log2(B / (1 - B))
  n_cpg <- as.vector(table(cin$dmr_id)[unique(cin$dmr_id)])
  S <- rowsum(M, cin$dmr_id, reorder = FALSE, na.rm = TRUE) / as.vector(rowsum(1 * !is.na(M), cin$dmr_id, reorder = FALSE))
  s[, group := factor(group, c("Control", "RA"))]; s[, smoking := factor(smoking)]
  use_ct <- adj_ct[sapply(adj_ct, function(v) sd(s[[v]]) > 0)]                 # a fraction estimated as zero in every sample cannot be a covariate
  X <- model.matrix(as.formula(paste("~ group + age + smoking +", paste(use_ct, collapse = " + "))), s)
  fit <- eBayes(lmFit(S, X))
  tt <- as.data.table(topTable(fit, coef = "groupRA", number = Inf, sort.by = "none"), keep.rownames = "dmr_id")
  x <- merge(d[, .(dmr_id, no.cpgs, disc_meandiff = meandiff, disc_fdr = dmr_fdr, genes = overlapping.genes)], tt[, .(dmr_id, hold_M_diff = logFC, hold_t = t, hold_p = P.Value)], by = "dmr_id")
  x[, same_dir := sign(hold_M_diff) == sign(disc_meandiff)]
  x[, p_one_sided := ifelse(same_dir, hold_p / 2, 1 - hold_p / 2)]; x[, replicated := same_dir & p_one_sided < 0.05]
  b <- m[sex == sx & grepl("^T[12] ", tier) & M_DMR == TRUE, .(gene, tier = substr(tier, 1, 2), MHC, dmr_id = M_DMR_best, M_n_sig_DMR)]
  g <- merge(b, x, by = "dmr_id", all.x = TRUE)[order(p_one_sided)]
  per_region[[sx]] <- cbind(sex = sx, n_holdout = nrow(s), n_RA = sum(s$group == "RA"), n_control = sum(s$group == "Control"), g)
  sm <- function(label, dd) data.table(sex = sx, n_holdout = nrow(s), n_RA = sum(s$group == "RA"), n_control = sum(s$group == "Control"), set = label, n_regions = nrow(dd),
    same_direction = sum(dd$same_dir), pct_same_direction = round(100 * mean(dd$same_dir), 1),
    p_direction_binomial = binom.test(sum(dd$same_dir), nrow(dd), 0.5, alternative = "greater")$p.value,
    replicated_p05 = sum(dd$replicated), pct_replicated = round(100 * mean(dd$replicated), 1),
    p_replication_binomial = binom.test(sum(dd$replicated), nrow(dd), 0.05, alternative = "greater")$p.value,
    spearman_effect = round(cor(dd$disc_meandiff, dd$hold_M_diff, method = "spearman"), 3))
  summ[[length(summ) + 1]] <- sm("regions of the biomarker genes (best region per gene, unique regions)", unique(g[!is.na(hold_p)], by = "dmr_id"))
  summ[[length(summ) + 1]] <- sm("all regions significant at discovery (FDR < 0.05)", x[disc_fdr < 0.05])
  summ[[length(summ) + 1]] <- sm("candidate regions not significant at discovery", x[disc_fdr >= 0.05])
}
per_region <- rbindlist(per_region); summ <- rbindlist(summ)
out <- file.path(root, "04_cross_omics_biomarker_genes/tables/script_output")
fwrite(per_region, file.path(out, "CROSS_OMICS_39_holdout_methylation_validation_per_region.csv"))
fwrite(summ, file.path(out, "CROSS_OMICS_39_holdout_methylation_validation_summary.csv"))
options(width = 250); print(summ)
print(per_region[, .(sex, gene, tier, MHC, dmr_id, no.cpgs, disc_meandiff = round(disc_meandiff, 4), disc_fdr = round(disc_fdr, 3), hold_M_diff = round(hold_M_diff, 4), same_dir, p_one_sided = signif(p_one_sided, 2), replicated)], nrows = 100)
