#!/usr/bin/env Rscript
# Script 26: unsupervised SNF on the 37 cross-omics genes (expression) and
# their linked CpGs (methylation), run separately in women and men.
#
# Question: without ever showing the method the response labels, do the
# patients split into groups that line up with TNFi response -- in women,
# in men, or both? If they do in women and not in men, that is a third
# method (after the per-gene tests of script 24 and the supervised DIABLO /
# elastic-net models of script 25) pointing the same way, and this one is
# unsupervised.
#
# Features are the same fixed set as script 25 (not selected on this cohort):
#   expression  -- PBMC logCPM of the 37 genes (CROSS_OMICS_39 minus ZBTB9,
#                  H2AC15)
#   methylation -- M-values of every CpG linked to those genes in script 24,
#                  minus Zhou et al. 2017 M_general-masked probes (971 CpGs)
#
# PRIMARY analysis, fixed before looking at any result:
#   - within each sex: methylation NA -> row mean; every feature
#     residualised on drug + age + cellPC1 + cellPC2 (label-blind EpiDISH
#     lineage PCs from script 24); then standardNormalization per feature
#   - SNF (Wang et al. 2014; SNFtool): Euclidean distance per layer,
#     affinityMatrix(K, alpha = 0.5), SNF(K, T = 20), K = max(5, round(n/5))
#     (female n=56 -> K=11; male n=23 -> K=5)
#   - spectral clustering of the fused network into C = 2 clusters
#   - association of cluster with responder (good/moderate vs no):
#     Fisher exact test; permutation p for NMI with response shuffled
#     WITHIN DRUG (10,000x); ARI and response rate per cluster reported
#   - graph-level test that does not depend on the cut: mean fused affinity
#     between patients with the same response minus between patients with
#     different response, permutation p (response shuffled within drug)
# Response labels are used only AFTER the network and clusters are fixed.
#
# SECONDARY / robustness:
#   - C chosen by the data (estimateNumberOfClustersGivenGraph, eigengap)
#   - single-layer networks (expression only, methylation only)
#   - parameter grid K x alpha (C = 2), and no covariate adjustment
#   - cluster stability: 200 subsamples of 80% of patients, re-run SNF +
#     clustering, ARI vs the full-data clusters on the shared patients
#   - sample-size check: women subsampled 1000x to the men's exact
#     drug x response make-up (n = 23), whole pipeline re-run each time.
#     Tells whether "no alignment in men" can be read as a sex difference
#     or is just what n = 23 gives
#   - which features separate the clusters (Wilcoxon, BH within layer)

suppressMessages({
  library(SNFtool)
  library(mclust)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(26)
base_dir <- "analyses/15_snf_37genes_by_sex"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
t13 <- "analyses/13_cross_omics_39_response/results/tables"

N_PERM <- as.integer(Sys.getenv("N_PERM", "10000"))
N_SUB <- as.integer(Sys.getenv("N_SUB", "200"))
N_MATCH <- as.integer(Sys.getenv("N_MATCH", "1000"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
SNF_T <- 20; ALPHA <- 0.5; C_PRIMARY <- 2
k_rule <- function(n) max(5, round(n / 5))

cat("\n===== Script 26: SNF on 37 genes + linked CpGs, women and men separately =====\n")
cat(sprintf("[settings] T=%d alpha=%.1f K=max(5,round(n/5)) C=%d; permutations %d; subsamples %d; size-matched draws %d\n",
            SNF_T, ALPHA, C_PRIMARY, N_PERM, N_SUB, N_MATCH))

## ---------------------------------------------------------------------
## Data (identical construction to script 25)
## ---------------------------------------------------------------------
g39 <- read_csv("CROSS_OMICS_39_BIOMARKERS.csv", show_col_types = FALSE)
genes37 <- setdiff(g39$gene, c("ZBTB9", "H2AC15"))
stopifnot(length(genes37) == 37)
matching <- readRDS("data/processed/patient_matching_master.rds")
logcpm <- readRDS("data/processed/rnaseq_qc_PBMC.rds")$logcpm
cf12 <- read_csv(file.path(t13, "Table51a_epidish_cent12CT_fractions.csv"), show_col_types = FALSE)
links <- read_csv(file.path(t13, "Table51c_linked_cpgs_per_gene.csv"), show_col_types = FALSE)

cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample), patient_id %in% colnames(logcpm))
stopifnot(setequal(cohort$patient_id, cf12$patient_id))
lineage <- cf12 %>% transmute(patient_id, CD4T = CD4Tnv + CD4Tmem + Treg, CD8T = CD8Tnv + CD8Tmem, B = Bnv + Bmem, NK, Mono, Gran = Neu + Eos + Baso)
pcs <- prcomp(as.matrix(lineage[, -1]), center = TRUE, scale. = TRUE)$x
meta <- cohort %>% transmute(patient_id,
                             sex = factor(ifelse(sex == "f", "female", "male"), levels = c("female", "male")),
                             responder = factor(ifelse(response == "no", "non", "resp"), levels = c("non", "resp")),
                             response = factor(response, levels = c("no", "moderate", "good")),
                             drug = factor(treatment, levels = c("Adalimumab", "Etanercept")), age) %>%
  mutate(cellPC1 = pcs[match(patient_id, lineage$patient_id), 1], cellPC2 = pcs[match(patient_id, lineage$patient_id), 2])
ids_all <- meta$patient_id

sym <- mapIds(org.Hs.eg.db, keys = rownames(logcpm), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
ens37 <- sapply(genes37, function(g) names(sym)[which(sym == g)[1]])
stopifnot(!anyNA(ens37))
E <- logcpm[ens37, ids_all]; rownames(E) <- genes37
cpg_set <- links %>% filter(gene %in% genes37, !zhou_M_general) %>% distinct(CpG) %>% pull(CpG)
cpg_label <- links %>% filter(CpG %in% cpg_set) %>% group_by(CpG) %>%
  summarise(genes = paste(unique(gene[gene %in% genes37]), collapse = ";"), link = paste(unique(link), collapse = ";"), .groups = "drop")
M <- readRDS("data/processed/methylation_qc.rds")$mvalue[, ids_all]
M <- M[intersect(cpg_set, rownames(M)), ]
cat(sprintf("[data] n=%d; expression %d genes; methylation %d CpGs\n", length(ids_all), nrow(E), nrow(M)))
print(meta %>% count(sex, drug, responder) %>% pivot_wider(names_from = responder, values_from = n) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Pipeline pieces (no response labels anywhere in here)
## ---------------------------------------------------------------------
## patients x features, NA imputed, optionally residualised on covariates
prep_views <- function(ids, adjust = TRUE) {
  d <- meta[match(ids, meta$patient_id), ]
  C <- if (adjust) model.matrix(~ drug + age + cellPC1 + cellPC2, d) else matrix(1, length(ids), 1)
  one <- function(X) {
    X <- X[, ids, drop = FALSE]
    mu <- rowMeans(X, na.rm = TRUE); X <- X[!is.na(mu), , drop = FALSE]; mu <- mu[!is.na(mu)]
    i <- which(is.na(X), arr.ind = TRUE); if (nrow(i) > 0) X[i] <- mu[i[, 1]]
    R <- t(X) - C %*% qr.coef(qr(C), t(X))
    R <- R[, apply(R, 2, sd) > 1e-8, drop = FALSE]
    standardNormalization(R)
  }
  v <- list(expression = one(E), methylation = one(M))
  lapply(v, function(x) { rownames(x) <- ids; x })
}
affinity <- function(x, K, alpha) affinityMatrix((dist2(x, x))^(1 / 2), K, alpha)
run_snf <- function(views, K, alpha = ALPHA, layers = c("expression", "methylation")) {
  W <- lapply(views[layers], affinity, K = K, alpha = alpha)
  if (length(W) == 1) W[[1]] else SNF(W, K, SNF_T)
}
cluster_W <- function(W, C) spectralClustering(W, C)

## ---------------------------------------------------------------------
## Response association statistics (labels enter only here)
## ---------------------------------------------------------------------
same_minus_diff <- function(W, y) {
  S <- outer(y, y, "=="); off <- upper.tri(W)
  mean(W[off & S]) - mean(W[off & !S])
}
perm_within <- function(y, strata) {
  for (g in split(seq_along(y), strata)) if (length(g) > 1) y[g] <- y[g][sample.int(length(g))]
  y
}
assoc <- function(W, cl, y, drug, n_perm = N_PERM) {
  y <- as.character(y)
  tab <- table(cl, y)
  fis <- if (nrow(tab) > 1) fisher.test(tab, simulate.p.value = nrow(tab) > 2, B = 1e5)$p.value else NA_real_
  nmi_obs <- calNMI(cl, y); gd_obs <- same_minus_diff(W, y)
  null <- replicate(n_perm, { yp <- perm_within(y, drug); c(calNMI(cl, yp), same_minus_diff(W, yp)) })
  rr <- tapply(y == "resp", cl, mean)
  tibble(n_clusters = length(unique(cl)), cluster_sizes = paste(table(cl), collapse = "/"),
         resp_rate_by_cluster = paste(sprintf("%.2f", rr), collapse = "/"),
         resp_rate_spread = max(rr) - min(rr),
         fisher_p = fis, ARI = adjustedRandIndex(cl, y), NMI = nmi_obs,
         NMI_perm_p = (1 + sum(null[1, ] >= nmi_obs)) / (1 + n_perm),
         graph_same_minus_diff = gd_obs,
         graph_z = (gd_obs - mean(null[2, ])) / sd(null[2, ]),
         graph_perm_p = (1 + sum(null[2, ] >= gd_obs)) / (1 + n_perm))
}

## ---------------------------------------------------------------------
## 1. Primary analysis per sex
## ---------------------------------------------------------------------
sexes <- c("female", "male")
prim <- list(); nets <- list(); memb <- list(); ctab <- list()
for (s in sexes) {
  ids <- meta$patient_id[meta$sex == s]; d <- meta[match(ids, meta$patient_id), ]
  K <- k_rule(length(ids))
  V <- prep_views(ids)
  W <- run_snf(V, K); dimnames(W) <- list(ids, ids)
  cl <- cluster_W(W, C_PRIMARY)
  ## make cluster 1 the one with the higher response rate, for readable tables
  if (mean(d$responder[cl == 1] == "resp") < mean(d$responder[cl == 2] == "resp")) cl <- 3L - cl
  set.seed(2601)
  a <- assoc(W, cl, d$responder, d$drug)
  eg <- estimateNumberOfClustersGivenGraph(W, NUMC = 2:5)
  prim[[s]] <- a %>% mutate(sex = s, n = length(ids), n_resp = sum(d$responder == "resp"), K = K, alpha = ALPHA, C = C_PRIMARY,
                            eigengap_best_C = eg[[1]], rotcost_best_C = eg[[3]], .before = 1)
  nets[[s]] <- W
  memb[[s]] <- d %>% mutate(cluster = cl)
  ctab[[s]] <- memb[[s]] %>% count(cluster, drug, response) %>% mutate(sex = s, .before = 1)
  cat(sprintf("\n[1] %s n=%d K=%d | clusters %s | responder rate by cluster %s | Fisher p=%.3g | NMI=%.3f perm p=%.4f | graph z=%.2f perm p=%.4f | eigengap best C=%d\n",
              s, length(ids), K, a$cluster_sizes, a$resp_rate_by_cluster, a$fisher_p, a$NMI, a$NMI_perm_p, a$graph_z, a$graph_perm_p, eg[[1]]))
  print(table(cluster = cl, response = d$responder))
}
prim_df <- bind_rows(prim)
write_csv(prim_df, file.path(out_tab, "Table65_SNF_primary_cluster_response_by_sex.csv"))
write_csv(bind_rows(memb) %>% select(patient_id, sex, drug, response, responder, age, cellPC1, cellPC2, cluster),
          file.path(out_tab, "Table65b_SNF_cluster_membership.csv"))
write_csv(bind_rows(ctab), file.path(out_tab, "Table65c_SNF_cluster_by_drug_response_counts.csv"))

## Do the clusters simply track covariates? (should not after adjustment)
cov_chk <- bind_rows(lapply(sexes, function(s) {
  m <- memb[[s]]
  tibble(sex = s,
         drug_fisher_p = fisher.test(table(m$cluster, m$drug))$p.value,
         age_wilcox_p = wilcox.test(age ~ cluster, m)$p.value,
         cellPC1_wilcox_p = wilcox.test(cellPC1 ~ cluster, m)$p.value,
         cellPC2_wilcox_p = wilcox.test(cellPC2 ~ cluster, m)$p.value,
         response_3level_fisher_p = fisher.test(table(m$cluster, m$response))$p.value)
}))
write_csv(cov_chk, file.path(out_tab, "Table65d_SNF_cluster_vs_covariates.csv"))
cat("\n[1] Cluster vs covariates / 3-level EULAR response:\n"); print(as.data.frame(cov_chk), row.names = FALSE)

## ---------------------------------------------------------------------
## 2. Secondary: data-chosen C, single layers, no adjustment, K x alpha grid
## ---------------------------------------------------------------------
variants <- list()
for (s in sexes) {
  ids <- meta$patient_id[meta$sex == s]; d <- meta[match(ids, meta$patient_id), ]; n <- length(ids)
  V <- prep_views(ids); V0 <- prep_views(ids, adjust = FALSE); K0 <- k_rule(n)
  cfgs <- list(
    list(label = "primary (fused, adjusted, C=2)", V = V, layers = c("expression", "methylation"), K = K0, alpha = ALPHA, C = 2),
    list(label = "fused, adjusted, C=eigengap", V = V, layers = c("expression", "methylation"), K = K0, alpha = ALPHA, C = prim[[s]]$eigengap_best_C),
    list(label = "expression only, C=2", V = V, layers = "expression", K = K0, alpha = ALPHA, C = 2),
    list(label = "methylation only, C=2", V = V, layers = "methylation", K = K0, alpha = ALPHA, C = 2),
    list(label = "fused, unadjusted, C=2", V = V0, layers = c("expression", "methylation"), K = K0, alpha = ALPHA, C = 2))
  for (Kg in c(5, 7, 10, 15)) for (ag in c(0.3, 0.5, 0.8)) if (Kg < n / 2)
    cfgs[[length(cfgs) + 1]] <- list(label = "grid", V = V, layers = c("expression", "methylation"), K = Kg, alpha = ag, C = 2)
  variants[[s]] <- bind_rows(mclapply(seq_along(cfgs), function(i) {
    cf <- cfgs[[i]]; set.seed(26100 + i)
    W <- run_snf(cf$V, cf$K, cf$alpha, cf$layers)
    cl <- cluster_W(W, cf$C)
    assoc(W, cl, d$responder, d$drug) %>% mutate(sex = s, variant = cf$label, K = cf$K, alpha = cf$alpha, C = cf$C, .before = 1)
  }, mc.cores = N_CORES, mc.set.seed = FALSE))
}
var_df <- bind_rows(variants)
write_csv(var_df, file.path(out_tab, "Table66_SNF_sensitivity_variants.csv"))
cat("\n[2] Variants (non-grid):\n")
print(var_df %>% filter(variant != "grid") %>%
        transmute(sex, variant, K, sizes = cluster_sizes, resp_rate = resp_rate_by_cluster, fisher_p = signif(fisher_p, 3),
                  NMI_p = signif(NMI_perm_p, 3), graph_z = round(graph_z, 2), graph_p = signif(graph_perm_p, 3)) %>% as.data.frame(), row.names = FALSE)
grid_sum <- var_df %>% filter(variant == "grid") %>% group_by(sex) %>%
  summarise(n_settings = n(), frac_fisher_p05 = mean(fisher_p < 0.05), frac_graph_p05 = mean(graph_perm_p < 0.05),
            median_fisher_p = median(fisher_p), median_graph_z = median(graph_z), .groups = "drop")
cat("\n[2] K x alpha grid summary (C=2):\n"); print(as.data.frame(grid_sum), row.names = FALSE)

## ---------------------------------------------------------------------
## 3. Cluster stability under subsampling (80% of patients)
## ---------------------------------------------------------------------
stab <- bind_rows(lapply(sexes, function(s) {
  ids <- meta$patient_id[meta$sex == s]; ref <- setNames(memb[[s]]$cluster, ids)
  d <- meta[match(ids, meta$patient_id), ]
  r <- mclapply(seq_len(N_SUB), function(b) {
    set.seed(26200 + b)
    ## stratified by drug x responder so every draw keeps the design
    sub <- unlist(lapply(split(ids, interaction(d$drug, d$responder)), function(g) sample(g, max(1, round(0.8 * length(g))))))
    W <- run_snf(prep_views(sub), k_rule(length(sub)))
    cl <- cluster_W(W, C_PRIMARY)
    c(ARI_vs_full = adjustedRandIndex(cl, ref[sub]))
  }, mc.cores = N_CORES, mc.set.seed = FALSE)
  tibble(sex = s, draw = seq_len(N_SUB), ARI_vs_full = sapply(r, `[`, 1))
}))
stab_sum <- stab %>% group_by(sex) %>% summarise(median_ARI = median(ARI_vs_full), q25 = quantile(ARI_vs_full, 0.25),
                                                 q75 = quantile(ARI_vs_full, 0.75), frac_ARI_gt_0.5 = mean(ARI_vs_full > 0.5), .groups = "drop")
write_csv(stab, file.path(out_tab, "Table67_SNF_cluster_stability_subsampling.csv"))
cat("\n[3] Cluster stability (80% subsamples, ARI vs full-data clusters):\n"); print(as.data.frame(stab_sum), row.names = FALSE)

## ---------------------------------------------------------------------
## 4. Sample-size check: women drawn to the men's exact make-up (n = 23)
## ---------------------------------------------------------------------
male_cells <- meta %>% filter(sex == "male") %>% count(drug, responder)
fem <- meta %>% filter(sex == "female")
matched <- bind_rows(mclapply(seq_len(N_MATCH), function(b) {
  set.seed(26300 + b)
  sub <- unlist(lapply(seq_len(nrow(male_cells)), function(i)
    sample(fem$patient_id[fem$drug == male_cells$drug[i] & fem$responder == male_cells$responder[i]], male_cells$n[i])))
  d <- meta[match(sub, meta$patient_id), ]
  W <- run_snf(prep_views(sub), k_rule(length(sub)))
  cl <- cluster_W(W, C_PRIMARY)
  assoc(W, cl, d$responder, d$drug, n_perm = 999) %>% mutate(draw = b, .before = 1)
}, mc.cores = N_CORES, mc.set.seed = FALSE))
write_csv(matched, file.path(out_tab, "Table68_SNF_women_size_matched_to_men.csv"))
male_obs <- prim_df %>% filter(sex == "male")
matched_sum <- tibble(
  n_draws = nrow(matched),
  frac_fisher_p05 = mean(matched$fisher_p < 0.05), frac_graph_p05 = mean(matched$graph_perm_p < 0.05),
  median_graph_z = median(matched$graph_z), median_resp_rate_spread = median(matched$resp_rate_spread),
  male_graph_z = male_obs$graph_z, frac_women_graph_z_above_male = mean(matched$graph_z > male_obs$graph_z),
  male_resp_rate_spread = male_obs$resp_rate_spread, frac_women_spread_above_male = mean(matched$resp_rate_spread > male_obs$resp_rate_spread))
write_csv(matched_sum, file.path(out_tab, "Table68b_SNF_size_matched_summary.csv"))
cat("\n[4] Women subsampled to n=23 (men's drug x response make-up):\n"); print(as.data.frame(matched_sum), row.names = FALSE)

## ---------------------------------------------------------------------
## 5. What separates the clusters (per feature, adjusted data)
## ---------------------------------------------------------------------
feat <- bind_rows(lapply(sexes, function(s) {
  ids <- memb[[s]]$patient_id; cl <- memb[[s]]$cluster; V <- prep_views(ids)
  bind_rows(lapply(names(V), function(b) {
    X <- V[[b]]
    tibble(sex = s, block = b, feature = colnames(X),
           mean_diff_c1_minus_c2 = colMeans(X[cl == 1, , drop = FALSE]) - colMeans(X[cl == 2, , drop = FALSE]),
           p = apply(X, 2, function(v) wilcox.test(v[cl == 1], v[cl == 2], exact = FALSE)$p.value)) %>%
      mutate(fdr = p.adjust(p, "BH"))
  }))
})) %>% left_join(cpg_label, by = c("feature" = "CpG")) %>% mutate(gene = ifelse(block == "expression", feature, genes)) %>%
  select(-genes) %>% arrange(sex, block, p)
write_csv(feat, file.path(out_tab, "Table69_SNF_cluster_defining_features.csv"))
cat("\n[5] Features separating the clusters (FDR<0.05 count; top 5 genes per sex):\n")
print(feat %>% group_by(sex, block) %>% summarise(n_tested = n(), n_fdr05 = sum(fdr < 0.05), .groups = "drop") %>% as.data.frame(), row.names = FALSE)
print(feat %>% filter(block == "expression") %>% group_by(sex) %>% slice_head(n = 5) %>%
        transmute(sex, gene, diff = round(mean_diff_c1_minus_c2, 2), fdr = signif(fdr, 2)) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Figures
## ---------------------------------------------------------------------
pal_resp <- c(non = "#B2182B", resp = "#2166AC")
## 19a fused network, patients ordered by cluster, response/drug strips
hm <- bind_rows(lapply(sexes, function(s) {
  W <- nets[[s]]; m <- memb[[s]]; diag(W) <- NA
  o <- m$patient_id[order(m$cluster, m$responder, m$drug)]
  W <- W[o, o]; lim <- quantile(W, 0.98, na.rm = TRUE); W[W > lim] <- lim
  as.data.frame(as.table(W)) %>% setNames(c("i", "j", "w")) %>%
    mutate(sex = s, i = as.integer(factor(i, levels = o)), j = as.integer(factor(j, levels = o)), w = w / lim)
}))
strip <- bind_rows(lapply(sexes, function(s) {
  m <- memb[[s]]; o <- order(m$cluster, m$responder, m$drug); m <- m[o, ]
  bind_rows(tibble(sex = s, i = seq_len(nrow(m)), track = "response", value = as.character(m$responder)),
            tibble(sex = s, i = seq_len(nrow(m)), track = "cluster", value = paste0("cluster ", m$cluster)),
            tibble(sex = s, i = seq_len(nrow(m)), track = "drug", value = as.character(m$drug)))
}))
lab <- prim_df %>% transmute(sex, lab = sprintf("%s, n=%d, K=%d\nresponder rate by cluster %s\nFisher p=%.2g; graph perm p=%.2g",
                                                 sex, n, K, resp_rate_by_cluster, fisher_p, graph_perm_p))
strip <- strip %>% left_join(lab, by = "sex"); hm <- hm %>% left_join(lab, by = "sex")
p19a <- ggplot(hm, aes(i, j, fill = w)) + geom_raster() +
  scale_fill_gradient(low = "white", high = "grey15", na.value = "white", name = "fused affinity\n(scaled)") +
  geom_tile(data = strip, aes(x = i, y = -1.5 * match(track, c("response", "cluster", "drug")), colour = value), inherit.aes = FALSE,
            fill = NA, height = 1.2, width = 0.9, linewidth = 1.6) +
  scale_colour_manual(values = c(non = "#B2182B", resp = "#2166AC", `cluster 1` = "#1B9E77", `cluster 2` = "#D95F02",
                                 Adalimumab = "#7570B3", Etanercept = "#E6AB02"), name = NULL) +
  facet_wrap(~ lab, scales = "free") + scale_y_reverse() + coord_cartesian(clip = "off") +
  labs(x = "patients (ordered by cluster, then response, then drug)", y = NULL,
       title = "SNF fused patient network: 37 genes (expression) + 971 linked CpGs (methylation)",
       subtitle = "Strips above each map, bottom to top: response, SNF cluster, drug") +
  theme_minimal(base_size = 11) + theme(axis.text = element_blank(), panel.grid = element_blank())
ggsave(file.path(out_fig, "Figure19a_SNF_fused_network_by_sex.jpg"), p19a, width = 13, height = 6.5, dpi = 300)

## 19b responder share per cluster
p19b <- bind_rows(memb) %>% count(sex, cluster, responder) %>% group_by(sex, cluster) %>% mutate(frac = n / sum(n)) %>%
  ggplot(aes(factor(cluster), frac, fill = responder)) + geom_col(width = 0.7) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), colour = "white", size = 3.5) +
  scale_fill_manual(values = pal_resp, labels = c("non-responder", "responder"), name = NULL) +
  facet_wrap(~ sex) + labs(x = "SNF cluster (C = 2)", y = "share of patients") + theme_minimal(base_size = 12)
ggsave(file.path(out_fig, "Figure19b_SNF_response_by_cluster.jpg"), p19b, width = 7, height = 4.5, dpi = 300)

## 19c robustness: every variant/grid setting, graph z per sex; plus women size-matched
p19c <- ggplot() +
  geom_histogram(data = matched, aes(graph_z), bins = 40, fill = "grey75") +
  geom_vline(data = prim_df, aes(xintercept = graph_z, colour = sex), linewidth = 1) +
  geom_vline(xintercept = qnorm(0.95), linetype = 2) +
  scale_colour_manual(values = c(female = "#C51B7D", male = "#4D9221")) +
  labs(x = "graph z (same-response minus different-response fused affinity, vs within-drug permutation null)",
       y = "women subsampled to n=23", title = "Women drawn 1000x to the men's size and drug x response make-up",
       subtitle = "Lines: observed z in all women (n=56) and all men (n=23); dashed = one-sided p 0.05") +
  theme_minimal(base_size = 11)
ggsave(file.path(out_fig, "Figure19c_SNF_size_matched_women_vs_men.jpg"), p19c, width = 9, height = 4.5, dpi = 300)

p19d <- var_df %>% filter(variant == "grid") %>%
  ggplot(aes(factor(K), factor(alpha), fill = -log10(graph_perm_p))) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.3f\n(F %.2f)", graph_perm_p, fisher_p)), size = 3) +
  scale_fill_gradient(low = "white", high = "#2166AC", name = "-log10\ngraph perm p") +
  facet_wrap(~ sex, scales = "free_x") + labs(x = "K (neighbours)", y = "alpha", title = "SNF parameter grid (C = 2)",
                                              subtitle = "cell: graph permutation p (Fisher p for the 2-cluster cut)") +
  theme_minimal(base_size = 11)
ggsave(file.path(out_fig, "Figure19d_SNF_parameter_grid.jpg"), p19d, width = 9, height = 4.5, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/26_sessionInfo.txt"))
cat("\n=== Script 26 complete ===\n")
