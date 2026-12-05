#!/usr/bin/env Rscript
# Script 28: feature (gene) network fusion, all four sex x drug cells --
# extends script 27's validated pilot (female-Adalimumab only) to female and
# male, Adalimumab and Etanercept. Same pipeline, same defaults, run once
# per cell so the four are directly comparable; a cross-cohort summary
# table is written at the end.
#
# As in script 27: nodes = genes, not patients. Two gene-gene relationship
# networks per cell (expression co-variation; gene-level promoter-
# methylation co-variation) are fused with SNFtool, sparsified, and cut into
# Louvain modules; module activity (mean z-scored expression) is then tested
# against responder status by permutation, BH-corrected within each cell.
# Response labels are not used before that last step. See script 27's header
# for the full design rationale (promoter-CpG gene mapping, node-count cap,
# edge sparsification, why plotting uses base igraph and not ggraph).
#
# Read every cell's numbers with the same caution as the patient-level SNF
# work in analyses 01/02/15: male-Adalimumab (n=10) and male-Etanercept are
# far smaller than the female cells, so their gene-gene correlations (and
# therefore their modules and module-response tests) are the noisiest of
# the four -- a difference in module count or association strength between
# male and female cells here may just be a sample-size artefact, not a sex
# difference. Treat this script's per-cell results as hypothesis-generating.

suppressMessages({
  library(SNFtool)
  library(igraph)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(28)
base_dir <- "analyses/16_feature_network_fusion"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

N_GENES <- as.integer(Sys.getenv("N_GENES", "300"))
N_PERM <- as.integer(Sys.getenv("N_PERM", "2000"))
EDGE_KEEP_QUANTILE <- 0.95
MIN_MODULE_SIZE <- 5
SNF_T <- 20; ALPHA <- 0.5
k_rule <- function(n) max(10, round(n / 15))
PROMOTER_REGIONS <- c("TSS1500", "TSS200", "5'UTR", "1stExon")

cat("\n===== Script 28: feature (gene) network fusion, all four sex x drug cells =====\n")
cat(sprintf("[settings] N_GENES=%d; promoter regions=%s; K=max(10,round(n/15)); alpha=%.1f; T=%d; edge keep quantile=%.2f; N_PERM=%d\n",
            N_GENES, paste(PROMOTER_REGIONS, collapse = "/"), ALPHA, SNF_T, EDGE_KEEP_QUANTILE, N_PERM))

matching <- readRDS("data/processed/patient_matching_master.rds")
rna_pbmc <- readRDS("data/processed/rnaseq_qc_PBMC.rds")
meth_qc <- readRDS("data/processed/methylation_qc.rds")
annot <- readRDS("data/processed/methylation_cpg_annotation.rds")
sym <- mapIds(org.Hs.eg.db, keys = rownames(rna_pbmc$logcpm), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
expr_genes <- tibble(ensembl = names(sym), gene = sym) %>% filter(!is.na(gene), !duplicated(gene))

run_cell <- function(sex_code, sex_label, drug) {
  tag <- sprintf("%s_%s", sex_label, tolower(drug))
  cat(sprintf("\n----- Cell: %s, %s -----\n", sex_label, drug))

  ## 1. Cohort (identical construction to script 07 / 07b)
  cohort <- matching %>% filter(sex == sex_code, treatment == drug, !is.na(RNA_sample_PBMC), !is.na(methylation_sample))
  ids <- intersect(cohort$patient_id, colnames(rna_pbmc$logcpm)); ids <- intersect(ids, colnames(meth_qc$mvalue))
  meta <- cohort %>% filter(patient_id %in% ids) %>% arrange(match(patient_id, ids)) %>%
    mutate(responder = factor(ifelse(response == "no", "non", "resp"), levels = c("non", "resp")))
  n_pat <- length(ids)
  cat(sprintf("[data] n=%d (resp=%d, non=%d)\n", n_pat, sum(meta$responder == "resp"), sum(meta$responder == "non")))
  if (n_pat < 8 || min(table(meta$responder)) < 3) {
    cat("[skip] too few patients or too few in one responder group for a stable gene-gene correlation network\n")
    return(NULL)
  }
  logcpm <- rna_pbmc$logcpm[, ids]; mval <- meth_qc$mvalue[, ids]

  ## 2. Gene-level promoter methylation; common gene x patient matrices
  prom_map <- annot %>% filter(Region %in% PROMOTER_REGIONS, CpG %in% rownames(mval), !is.na(Gene)) %>% distinct(CpG, Gene)
  common_genes <- intersect(expr_genes$gene, prom_map$Gene)
  E_full <- logcpm[expr_genes$ensembl[match(common_genes, expr_genes$gene)], , drop = FALSE]; rownames(E_full) <- common_genes

  pm <- prom_map %>% filter(Gene %in% common_genes, CpG %in% rownames(mval))
  sub <- mval[pm$CpG, , drop = FALSE]
  row_mean <- rowMeans(sub, na.rm = TRUE)
  sub <- sub[!is.na(row_mean), , drop = FALSE]; pm <- pm[!is.na(row_mean), ]; row_mean <- row_mean[!is.na(row_mean)]
  na_idx <- which(is.na(sub), arr.ind = TRUE)
  if (nrow(na_idx) > 0) sub[na_idx] <- row_mean[na_idx[, 1]]
  sums <- rowsum(sub, group = pm$Gene)
  n_cpg <- table(pm$Gene)[rownames(sums)]
  M_full <- sums / as.integer(n_cpg); colnames(M_full) <- ids
  common_genes <- rownames(M_full); E_full <- E_full[common_genes, , drop = FALSE]
  cat(sprintf("[data] %d genes with complete expression + gene-level promoter methylation\n", length(common_genes)))

  var_rank <- rank(-apply(E_full, 1, var)) + rank(-apply(M_full, 1, var))
  genes_kept <- names(sort(var_rank))[1:min(N_GENES, length(var_rank))]
  E <- E_full[genes_kept, , drop = FALSE]; M <- M_full[genes_kept, , drop = FALSE]
  cat(sprintf("[data] node set capped at %d genes\n", length(genes_kept)))

  ## 3. Per-layer gene-gene similarity, SNF fusion (no response labels)
  gene_affinity <- function(X, K, alpha) affinityMatrix(1 - cor(t(X), method = "spearman"), K, alpha)
  K <- k_rule(length(genes_kept))
  W_expr <- gene_affinity(E, K, ALPHA); dimnames(W_expr) <- list(genes_kept, genes_kept)
  W_meth <- gene_affinity(M, K, ALPHA); dimnames(W_meth) <- list(genes_kept, genes_kept)
  W_fused <- SNF(list(W_expr, W_meth), K, SNF_T); dimnames(W_fused) <- list(genes_kept, genes_kept)
  cat(sprintf("[fusion] K=%d; fused %d x %d gene-gene network\n", K, length(genes_kept), length(genes_kept)))

  ## 4. Sparsify + Louvain -> multi-omics gene modules
  off_diag <- W_fused[upper.tri(W_fused)]
  thresh <- quantile(off_diag, EDGE_KEEP_QUANTILE)
  W_sparse <- W_fused; W_sparse[W_sparse < thresh] <- 0; diag(W_sparse) <- 0
  g <- graph_from_adjacency_matrix(W_sparse, mode = "undirected", weighted = TRUE, diag = FALSE)
  cl <- cluster_louvain(g, weights = E(g)$weight)
  module <- setNames(as.integer(membership(cl)), genes_kept)
  mod_size <- table(module)
  big_mods <- as.integer(names(mod_size)[mod_size >= MIN_MODULE_SIZE])
  module_relabelled <- setNames(ifelse(module %in% big_mods, paste0("M", match(module, big_mods)), "unassigned"), genes_kept)
  cat(sprintf("[modules] %d modules >= %d genes (of %d Louvain communities); sizes: %s\n",
              length(big_mods), MIN_MODULE_SIZE, length(mod_size),
              paste(sprintf("M%d=%d", seq_along(big_mods), mod_size[as.character(big_mods)]), collapse = ", ")))

  mod_tab <- tibble(sex = sex_label, drug = drug, gene = genes_kept, module = module_relabelled,
                     fused_degree = rowSums(W_sparse > 0)) %>% arrange(module, desc(fused_degree))
  write_csv(mod_tab, file.path(out_tab, sprintf("Table70_gene_module_assignment_%s.csv", tag)))

  if (length(big_mods) == 0) {
    cat("[skip] no module reached the minimum size in this cell\n")
    return(list(summary = tibble(sex = sex_label, drug = drug, n = n_pat, n_genes = length(genes_kept),
                                  n_modules = 0, best_module = NA, best_perm_p = NA, best_fdr = NA)))
  }

  ## 5. Module activity per patient, association with responder (labels enter only here)
  z <- function(X) t(scale(t(X)))
  Ez <- z(E)
  module_score <- function(mod_id) colMeans(Ez[names(module_relabelled)[module_relabelled == mod_id], , drop = FALSE])
  scores <- sapply(paste0("M", seq_along(big_mods)), module_score); rownames(scores) <- ids
  y <- meta$responder[match(rownames(scores), meta$patient_id)]

  perm_p <- function(x, y, n_perm = N_PERM) {
    obs <- suppressWarnings(wilcox.test(x[y == "resp"], x[y == "non"])$statistic)
    null <- replicate(n_perm, {
      yp <- sample(y)
      suppressWarnings(wilcox.test(x[yp == "resp"], x[yp == "non"])$statistic)
    })
    mid <- length(y[y == "resp"]) * length(y[y == "non"]) / 2
    (1 + sum(abs(null - mid) >= abs(obs - mid))) / (1 + n_perm)
  }
  assoc <- tibble(sex = sex_label, drug = drug, module = colnames(scores),
                  n_genes = as.integer(mod_size[as.character(big_mods)]),
                  mean_resp = colMeans(scores[y == "resp", , drop = FALSE]),
                  mean_non = colMeans(scores[y == "non", , drop = FALSE])) %>%
    mutate(diff = mean_resp - mean_non,
           perm_p = sapply(colnames(scores), function(m) perm_p(scores[, m], y)),
           fdr = p.adjust(perm_p, "BH"))
  write_csv(assoc, file.path(out_tab, sprintf("Table70b_module_response_association_%s.csv", tag)))
  cat(sprintf("[5] Module activity vs responder status, %s:\n", tag))
  print(as.data.frame(assoc %>% select(-sex, -drug) %>% mutate(across(where(is.numeric), ~round(., 3)))), row.names = FALSE)

  scores_long <- as_tibble(scores, rownames = "patient_id") %>%
    pivot_longer(-patient_id, names_to = "module", values_to = "score") %>%
    left_join(meta %>% select(patient_id, responder), by = "patient_id") %>%
    mutate(sex = sex_label, drug = drug, .before = 1)
  write_csv(scores_long, file.path(out_tab, sprintf("Table70c_patient_module_scores_%s.csv", tag)))

  ## Figures (base igraph -- see script 27's header on why ggraph is avoided here)
  mod_levels <- sort(unique(module_relabelled))
  pal <- setNames(c(scales::hue_pal()(length(big_mods)), "grey60"),
                   c(paste0("M", seq_along(big_mods)), "unassigned"))[mod_levels]
  set.seed(2028)
  lay <- layout_with_fr(g)
  jpeg(file.path(out_fig, sprintf("Figure20a_fused_gene_network_%s.jpg", tag)), width = 2400, height = 2000, res = 300)
  par(mar = c(1, 1, 3, 8), xpd = TRUE)
  plot(g, layout = lay, vertex.size = 4, vertex.label = NA,
       vertex.color = pal[module_relabelled[V(g)$name]],
       vertex.frame.color = NA, edge.color = adjustcolor("grey70", alpha.f = 0.35),
       edge.width = E(g)$weight / max(E(g)$weight) * 2.5,
       main = sprintf("Fused gene-gene network, %s %s (n=%d)\n%d genes, strongest %.0f%% of edges, Louvain modules (>= %d genes)",
                       sex_label, drug, n_pat, length(genes_kept), 100 * (1 - EDGE_KEEP_QUANTILE), MIN_MODULE_SIZE))
  legend(x = "topright", inset = c(-0.25, 0), legend = names(pal), col = pal, pch = 19, bty = "n", cex = 0.8, title = "module")
  dev.off()

  p_box <- scores_long %>% filter(module %in% assoc$module) %>%
    ggplot(aes(module, score, fill = responder)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, position = position_dodge(0.8)) +
    geom_point(aes(colour = responder), position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 1.5) +
    scale_fill_manual(values = c(non = "#B2182B", resp = "#2166AC")) +
    scale_colour_manual(values = c(non = "#B2182B", resp = "#2166AC")) +
    labs(x = "gene module", y = "mean z-scored expression (module activity)",
         title = sprintf("Module activity by responder status, %s %s (n=%d)", sex_label, drug, n_pat)) +
    theme_minimal(base_size = 12)
  ggsave(file.path(out_fig, sprintf("Figure20b_module_activity_by_response_%s.jpg", tag)), p_box, width = 7.5, height = 5, dpi = 300)

  best <- assoc %>% arrange(perm_p) %>% slice(1)
  list(summary = tibble(sex = sex_label, drug = drug, n = n_pat, n_genes = length(genes_kept),
                         n_modules = length(big_mods), best_module = best$module,
                         best_perm_p = best$perm_p, best_fdr = best$fdr))
}

cells <- list(
  list(sex_code = "f", sex_label = "female", drug = "Adalimumab"),
  list(sex_code = "f", sex_label = "female", drug = "Etanercept"),
  list(sex_code = "m", sex_label = "male",   drug = "Adalimumab"),
  list(sex_code = "m", sex_label = "male",   drug = "Etanercept")
)
results <- lapply(cells, function(c) run_cell(c$sex_code, c$sex_label, c$drug))
summary_df <- bind_rows(lapply(results, `[[`, "summary"))
write_csv(summary_df, file.path(out_tab, "Table71_cross_cohort_summary.csv"))
cat("\n===== Cross-cohort summary (best module per cell, BEFORE any across-cell correction) =====\n")
print(as.data.frame(summary_df %>% mutate(across(where(is.numeric), ~ifelse(is.na(.), NA, round(., 3))))), row.names = FALSE)

## across all four cells' best modules together (16 modules total from script
## 27's female-Adalimumab pilot + this script's other 3 cells would be double
## counting female-Adalimumab; recombine every cell's full per-module p-values
## here instead of just the per-cell best, for one honest global FDR)
all_assoc <- bind_rows(lapply(cells, function(c) {
  f <- file.path(out_tab, sprintf("Table70b_module_response_association_%s_%s.csv", c$sex_label, tolower(c$drug)))
  if (file.exists(f)) read_csv(f, show_col_types = FALSE) else NULL
}))
all_assoc <- all_assoc %>% mutate(fdr_global = p.adjust(perm_p, "BH"))
write_csv(all_assoc, file.path(out_tab, "Table71b_all_modules_global_fdr.csv"))
cat(sprintf("\n[global FDR across all %d modules, all 4 cells] modules surviving FDR<0.05: %d\n",
            nrow(all_assoc), sum(all_assoc$fdr_global < 0.05, na.rm = TRUE)))

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/28_sessionInfo.txt"))
cat("\nOutputs: Table70/70b/70c per cell, Table71 + Table71b cross-cohort, Figure20a/20b per cell\n")
cat("=== Script 28 (feature network fusion, all four cells) complete ===\n")
