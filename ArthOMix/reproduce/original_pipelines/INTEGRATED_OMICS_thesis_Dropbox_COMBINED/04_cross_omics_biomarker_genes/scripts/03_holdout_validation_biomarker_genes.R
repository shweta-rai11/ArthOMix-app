#!/usr/bin/env Rscript
# 03_holdout_validation_biomarker_genes.R -- tests the differential expression of the 39 cross-omics
# biomarker genes in the 30% held-out expression partition (74 individuals, none in the training partition).
# The batch-corrected held-out matrix was produced with the samples' own disease labels as a covariate, so it
# is not used for the primary test. PRIMARY: held-out data after frozen quantile normalisation only (no label
# enters the processing), limma with array weights, ~ group + study, within each sex. SENSITIVITY: the same
# with the internal batch as covariate, and the batch-corrected matrix with ~ group (the discovery model).
# Reported per gene: direction agreement with discovery and a one-sided p-value in the discovery direction.
suppressMessages({library(limma); library(data.table)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- normalizePath(file.path(here, "..", ".."))
fread2 <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)
m   <- fread2(file.path(root, "03_overlap_network_and_direction_tests/tables/script_output/MASTER_cross_omics_gene_by_sex.csv"))
ho  <- readRDS(file.path(root, "00_shared_data/transcriptomics_chapter_2/data/processed/internal_val_holdout_processed.rds"))
tr  <- readRDS(file.path(root, "00_shared_data/transcriptomics_chapter_2/data/processed/combined_train.rds"))
degdir <- file.path(root, "02_upstream_evidence_layers_chapters_2_and_3/tables/script_output/transcriptomics_chapter_2/02_DIFFERENTIAL_GENE_EXPRESSION/TABLE")
stopifnot(length(intersect(tr$meta$id, ho$meta$id)) == 0)                # no individual in both partitions
robust11 <- list(female = c("PHF19","ZNF785","EIF3B","SH2B1","IKZF3","LPCAT2","LAX1","PUS10","PGAP3","IKZF4"), male = c("PHF19","ZNF785","EIF3B","MED1"))
SX <- c(female = "F", male = "M"); per_gene <- list(); summ <- list(); tt_all <- list()

for (sx in names(SX)) {
  md <- ho$meta[ho$meta$sex == SX[sx], ]; md$group <- factor(md$group, c("HC", "RA"))
  de <- function(E, form) { design <- model.matrix(form, md); aw <- arrayWeights(E[, md$sample], design)
    as.data.table(topTable(eBayes(lmFit(E[, md$sample], design, weights = aw)), coef = "groupRA", number = Inf, sort.by = "none"), keep.rownames = "expr_symbol") }
  tt <- de(ho$expr_qnorm, ~ group + dataset)                                   # primary: label-free processing
  tt_batch  <- de(ho$expr_qnorm, ~ group + batch_full)                         # sensitivity: internal batch as covariate
  tt_combat <- de(ho$expr, ~ group)                                            # sensitivity: batch-corrected matrix (labels used in processing)
  tt_all[[sx]] <- tt
  disc <- fread2(file.path(degdir, sprintf("DEG_%s_full.csv", sx)))        # discovery (training) statistics, expression-array symbols
  x <- merge(disc[, .(expr_symbol = gene, disc_logFC = logFC, disc_FDR = adj.P.Val, disc_sig = sig)],
             tt[, .(expr_symbol, hold_logFC = logFC, hold_t = t, hold_p = P.Value)], by = "expr_symbol")
  x[, same_dir := sign(hold_logFC) == sign(disc_logFC)]
  x[, p_one_sided := ifelse(same_dir, hold_p / 2, 1 - hold_p / 2)]
  x[, replicated := same_dir & p_one_sided < 0.05]
  ## biomarker genes of this sex; harmonised symbols are mapped back to array symbols through the discovery log fold change
  b <- m[sex == sx & grepl("^T[12] ", tier), .(gene, tier = substr(tier, 1, 2), MHC, E_logFC)]
  b[, expr_symbol := sapply(E_logFC, function(v) { k <- which(abs(x$disc_logFC - v) < 1e-9); if (length(k) == 1) x$expr_symbol[k] else NA_character_ })]
  stopifnot(!anyNA(b$expr_symbol))
  g <- copy(merge(b[, .(gene, expr_symbol, tier, MHC)], x, by = "expr_symbol")[order(p_one_sided)])
  for (nm in c("batch", "combat")) { z <- get(paste0("tt_", nm))[match(g$expr_symbol, expr_symbol)]
    set(g, j = paste0("replicated_", nm), value = sign(z$logFC) == sign(g$disc_logFC) & z$P.Value / 2 < 0.05) }
  g[, robust_nonMHC := gene %in% robust11[[sx]]]
  per_gene[[sx]] <- cbind(sex = sx, n_holdout = nrow(md), n_RA = sum(md$group == "RA"), n_HC = sum(md$group == "HC"), g)
  sm <- function(label, d) data.table(sex = sx, n_holdout = nrow(md), n_RA = sum(md$group == "RA"), n_HC = sum(md$group == "HC"), set = label, n_genes = nrow(d),
      same_direction = sum(d$same_dir), pct_same_direction = round(100 * mean(d$same_dir), 1),
      p_direction_binomial = if (nrow(d) <= 5000) binom.test(sum(d$same_dir), nrow(d), 0.5, alternative = "greater")$p.value else NA_real_,
      replicated_p05 = sum(d$replicated), pct_replicated = round(100 * mean(d$replicated), 1),
      p_replication_binomial = binom.test(sum(d$replicated), nrow(d), 0.05, alternative = "greater")$p.value,
      spearman_logFC = round(cor(d$disc_logFC, d$hold_logFC, method = "spearman"), 3))
  cat(sprintf("%s biomarker genes replicated: primary %d, internal-batch covariate %d, batch-corrected matrix %d of %d\n", sx, sum(g$replicated), sum(g$replicated_batch), sum(g$replicated_combat), nrow(g)))
  summ[[length(summ) + 1]] <- sm("biomarker genes", g)
  summ[[length(summ) + 1]] <- sm("robust non-MHC biomarker genes", g[robust_nonMHC == TRUE])
  summ[[length(summ) + 1]] <- sm("all genes differentially expressed at discovery", x[disc_sig == TRUE])
  summ[[length(summ) + 1]] <- sm("all genes not differentially expressed at discovery", x[disc_sig == FALSE])
}
## cross-sex check on the discovery calls: do genes called in one sex keep their direction in the held-out individuals of the other sex?
for (sx in names(SX)) { ot <- setdiff(names(SX), sx)
  disc <- fread2(file.path(degdir, sprintf("DEG_%s_full.csv", sx)))[sig == TRUE]
  y <- merge(disc[, .(expr_symbol = gene, disc_logFC = logFC)], tt_all[[ot]][, .(expr_symbol, hold_logFC = logFC, hold_p = P.Value)], by = "expr_symbol")
  y[, same_dir := sign(hold_logFC) == sign(disc_logFC)]; y[, rep := same_dir & hold_p / 2 < 0.05]
  summ[[length(summ) + 1]] <- data.table(sex = sx, n_holdout = NA, n_RA = NA, n_HC = NA, set = sprintf("discovery DEGs of %s tested in held-out %s", sx, ot), n_genes = nrow(y),
    same_direction = sum(y$same_dir), pct_same_direction = round(100 * mean(y$same_dir), 1), p_direction_binomial = NA_real_, replicated_p05 = sum(y$rep),
    pct_replicated = round(100 * mean(y$rep), 1), p_replication_binomial = binom.test(sum(y$rep), nrow(y), 0.05, alternative = "greater")$p.value,
    spearman_logFC = round(cor(y$disc_logFC, y$hold_logFC, method = "spearman"), 3)) }
per_gene <- rbindlist(per_gene); summ <- rbindlist(summ)
out <- file.path(root, "04_cross_omics_biomarker_genes/tables/script_output")
fwrite(per_gene, file.path(out, "CROSS_OMICS_39_holdout_expression_validation_per_gene.csv"))
fwrite(summ, file.path(out, "CROSS_OMICS_39_holdout_expression_validation_summary.csv"))
options(width = 250); print(summ)
print(per_gene[, .(sex, gene, tier, MHC, robust_nonMHC, disc_logFC = round(disc_logFC, 3), hold_logFC = round(hold_logFC, 3), same_dir, p_one_sided = signif(p_one_sided, 2), replicated)], nrows = 100)
both <- per_gene[, .(n_sex = .N, n_rep = sum(replicated), n_same = sum(same_dir)), by = gene]
cat("genes replicated (one-sided p<0.05) in every sex in which they qualified:", paste(both[n_rep == n_sex, gene], collapse = ", "), "\n")
cat("genes replicated in at least one sex:", nrow(both[n_rep > 0]), "of", nrow(both), "\n")
