#!/usr/bin/env Rscript
# Script 26b: unsupervised SNF on the 37 cross-omics genes (expression) and
# their linked CpGs (methylation), with ALL 79 patients pooled together
# (women and men in one run). Companion to script 26, which runs SNF
# separately per sex.
#
# Question: script 26 found no cluster-response alignment within either sex.
# Pooling raises a different question: if sex is not explicitly controlled
# for, does fusing everyone together produce patient structure that tracks
# TNFi response -- or does it just rediscover the sex split (since sex is a
# large source of variance in both expression and methylation)? This tells
# the thesis whether pooling "reveals" or "washes out" anything relative to
# the sex-stratified result (Table65 / this folder's README).
#
# Features are the identical fixed set used by script 25/26 (not selected on
# this cohort): expression logCPM of the 37 cross-omics genes, and M-values
# of every CpG linked to those genes (Zhou et al. 2017 M_general-masked
# probes removed).
#
# PRIMARY analysis, fixed before looking at any result:
#   - all 79 patients pooled; methylation NA -> row mean; every feature
#     residualised on drug + age + cellPC1 + cellPC2 (deliberately NOT sex --
#     the whole point is to see what pooling without a sex adjustment does);
#     standardNormalization per feature
#   - SNF (Wang et al. 2014; SNFtool): Euclidean distance per layer,
#     affinityMatrix(K, alpha = 0.5), SNF(K, T = 20), K = max(5, round(n/5))
#     -> K = 16 for n = 79
#   - spectral clustering of the fused network into C = 2 clusters
#   - association with responder: Fisher exact; NMI permutation p (response
#     shuffled within drug, 10,000x); graph same-minus-diff permutation test
#     (identical machinery to script 26's assoc())
#   - ALSO: cluster vs sex (Fisher exact, 2x2) and cluster vs the 4-way
#     sex x response table (Fisher, simulated p), since a pooled run's most
#     likely finding is that clusters mostly reflect sex, not response
#
# SECONDARY / robustness:
#   - variant that ALSO residualises out sex (drug + sex + age + cellPC1 +
#     cellPC2) before SNF: does fused similarity track response once the sex
#     effect itself is removed?
#   - C chosen by the data (estimateNumberOfClustersGivenGraph, eigengap)
#   - single-layer pooled networks (expression only, methylation only)
#   - K x alpha grid (K in {5,7,10,15,20}, alpha in {0.3,0.5,0.8}) at C = 2

suppressMessages({
  library(SNFtool)
  library(mclust)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(268)
base_dir <- "analyses/15_snf_37genes_by_sex"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
t13 <- "analyses/13_cross_omics_39_response/results/tables"

N_PERM <- as.integer(Sys.getenv("N_PERM", "10000"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
SNF_T <- 20; ALPHA <- 0.5; C_PRIMARY <- 2
k_rule <- function(n) max(5, round(n / 5))

cat("\n===== Script 26b: SNF on 37 genes + linked CpGs, ALL PATIENTS POOLED =====\n")
cat(sprintf("[settings] T=%d alpha=%.1f K=max(5,round(n/5)) C=%d; permutations %d; cores %d\n",
            SNF_T, ALPHA, C_PRIMARY, N_PERM, N_CORES))

## ---------------------------------------------------------------------
## Data (identical construction to scripts 25 / 26)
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
n_all <- length(ids_all)

sym <- mapIds(org.Hs.eg.db, keys = rownames(logcpm), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
ens37 <- sapply(genes37, function(g) names(sym)[which(sym == g)[1]])
stopifnot(!anyNA(ens37))
E <- logcpm[ens37, ids_all]; rownames(E) <- genes37
cpg_set <- links %>% filter(gene %in% genes37, !zhou_M_general) %>% distinct(CpG) %>% pull(CpG)
M <- readRDS("data/processed/methylation_qc.rds")$mvalue[, ids_all]
M <- M[intersect(cpg_set, rownames(M)), ]
cat(sprintf("[data] n=%d (pooled); expression %d genes; methylation %d CpGs\n", n_all, nrow(E), nrow(M)))
print(meta %>% count(sex, drug, responder) %>% pivot_wider(names_from = responder, values_from = n) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Pipeline pieces (no response labels anywhere in here)
## ---------------------------------------------------------------------
## patients x features, NA imputed, residualised on an arbitrary covariate formula
prep_views <- function(ids, form = "~ drug + age + cellPC1 + cellPC2") {
  d <- meta[match(ids, meta$patient_id), ]
  C <- model.matrix(as.formula(form), d)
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
## Response / sex association statistics (labels enter only here)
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
## adds cluster-vs-sex and cluster-vs-(sex x response) association on top of assoc()
assoc_full <- function(W, cl, d, n_perm = N_PERM) {
  a <- assoc(W, cl, d$responder, d$drug, n_perm)
  sex_tab <- table(cl, as.character(d$sex))
  sex_fisher_p <- tryCatch(fisher.test(sex_tab)$p.value, error = function(e) NA_real_)
  sex_nmi <- calNMI(cl, as.character(d$sex)); sex_ari <- adjustedRandIndex(cl, as.character(d$sex))
  sr <- tapply(as.character(d$sex) == "female", cl, mean)
  grp4 <- interaction(d$sex, d$responder, sep = "_", drop = TRUE)
  four_tab <- table(cl, as.character(grp4))
  four_fisher_p <- tryCatch(fisher.test(four_tab, simulate.p.value = TRUE, B = 1e5)$p.value, error = function(e) NA_real_)
  a %>% mutate(female_frac_by_cluster = paste(sprintf("%.2f", sr), collapse = "/"),
               sex_fisher_p = sex_fisher_p, sex_NMI = sex_nmi, sex_ARI = sex_ari,
               four_way_sex_response_fisher_p = four_fisher_p)
}

## ---------------------------------------------------------------------
## 1. Primary analysis: all 79 pooled, adjusted for drug + age + cellPCs (NOT sex)
## ---------------------------------------------------------------------
d_all <- meta[match(ids_all, meta$patient_id), ]
K_pool <- k_rule(n_all)
V_prim <- prep_views(ids_all, form = "~ drug + age + cellPC1 + cellPC2")
W_prim <- run_snf(V_prim, K_pool); dimnames(W_prim) <- list(ids_all, ids_all)
cl_prim <- cluster_W(W_prim, C_PRIMARY)
## make cluster 1 the one with the higher response rate, for readable tables
if (mean(d_all$responder[cl_prim == 1] == "resp") < mean(d_all$responder[cl_prim == 2] == "resp")) cl_prim <- 3L - cl_prim
set.seed(2681)
a_prim <- assoc_full(W_prim, cl_prim, d_all)
eg_prim <- estimateNumberOfClustersGivenGraph(W_prim, NUMC = 2:5)
prim_df <- a_prim %>% mutate(n = n_all, n_resp = sum(d_all$responder == "resp"), K = K_pool, alpha = ALPHA, C = C_PRIMARY,
                             adjustment = "drug + age + cellPC1 + cellPC2 (no sex)",
                             eigengap_best_C = eg_prim[[1]], rotcost_best_C = eg_prim[[3]], .before = 1)
memb_prim <- d_all %>% mutate(cluster = cl_prim)
ctab_prim <- memb_prim %>% count(cluster, sex, drug, response)

cat(sprintf("\n[1] POOLED n=%d K=%d | clusters %s | responder rate by cluster %s | Fisher p=%.3g | NMI perm p=%.4f | graph z=%.2f perm p=%.4f\n",
            n_all, K_pool, a_prim$cluster_sizes, a_prim$resp_rate_by_cluster, a_prim$fisher_p, a_prim$NMI_perm_p, a_prim$graph_z, a_prim$graph_perm_p))
cat(sprintf("[1] vs SEX: female fraction by cluster %s | sex Fisher p=%.3g | sex NMI=%.3f ARI=%.3f\n",
            a_prim$female_frac_by_cluster, a_prim$sex_fisher_p, a_prim$sex_NMI, a_prim$sex_ARI))
cat(sprintf("[1] vs 4-way sex x response: Fisher p=%.3g | eigengap best C=%d\n", a_prim$four_way_sex_response_fisher_p, eg_prim[[1]]))
print(table(cluster = cl_prim, sex = d_all$sex))
print(table(cluster = cl_prim, response = d_all$responder))
print(table(cluster = cl_prim, sex_response = interaction(d_all$sex, d_all$responder, sep = "_", drop = TRUE)))

write_csv(prim_df, file.path(out_tab, "Table76_SNF_pooled_cluster_response.csv"))
write_csv(memb_prim %>% select(patient_id, sex, drug, response, responder, age, cellPC1, cellPC2, cluster),
          file.path(out_tab, "Table76b_SNF_pooled_cluster_membership.csv"))
write_csv(ctab_prim, file.path(out_tab, "Table76c_SNF_pooled_cluster_by_sex_drug_response_counts.csv"))

## ---------------------------------------------------------------------
## 2. Secondary: sex-residualised variant, data-chosen C, single layers, K x alpha grid
## ---------------------------------------------------------------------
V_sexadj <- prep_views(ids_all, form = "~ drug + sex + age + cellPC1 + cellPC2")

variants <- list()
## (a) also residualise out sex
set.seed(26810)
W_sexadj <- run_snf(V_sexadj, K_pool); dimnames(W_sexadj) <- list(ids_all, ids_all)
cl_sexadj <- cluster_W(W_sexadj, C_PRIMARY)
if (mean(d_all$responder[cl_sexadj == 1] == "resp") < mean(d_all$responder[cl_sexadj == 2] == "resp")) cl_sexadj <- 3L - cl_sexadj
variants[["sex_residualised"]] <- assoc_full(W_sexadj, cl_sexadj, d_all) %>%
  mutate(variant = "sex-residualised (drug+sex+age+cellPCs), C=2", K = K_pool, alpha = ALPHA, C = C_PRIMARY, layers = "expression+methylation", .before = 1)

## (b) data-chosen C (eigengap on the primary, sex-BLIND-adjusted network)
C_eig <- eg_prim[[1]]
cl_eig <- cluster_W(W_prim, C_eig)
variants[["eigengap_C"]] <- assoc_full(W_prim, cl_eig, d_all) %>%
  mutate(variant = sprintf("fused, primary adjustment, C=eigengap(%d)", C_eig), K = K_pool, alpha = ALPHA, C = C_eig, layers = "expression+methylation", .before = 1)

## (c) single layers (primary adjustment)
for (ly in c("expression", "methylation")) {
  W_ly <- run_snf(V_prim, K_pool, layers = ly); dimnames(W_ly) <- list(ids_all, ids_all)
  cl_ly <- cluster_W(W_ly, C_PRIMARY)
  if (mean(d_all$responder[cl_ly == 1] == "resp") < mean(d_all$responder[cl_ly == 2] == "resp")) cl_ly <- 3L - cl_ly
  variants[[paste0("single_", ly)]] <- assoc_full(W_ly, cl_ly, d_all) %>%
    mutate(variant = sprintf("%s only, C=2", ly), K = K_pool, alpha = ALPHA, C = C_PRIMARY, layers = ly, .before = 1)
}

## (d) K x alpha grid (fused, primary adjustment, C = 2)
grid_cfgs <- expand.grid(K = c(5, 7, 10, 15, 20), alpha = c(0.3, 0.5, 0.8))
grid_df <- bind_rows(mclapply(seq_len(nrow(grid_cfgs)), function(i) {
  Kg <- grid_cfgs$K[i]; ag <- grid_cfgs$alpha[i]
  set.seed(26820 + i)
  W_g <- run_snf(V_prim, Kg, ag)
  cl_g <- cluster_W(W_g, C_PRIMARY)
  assoc_full(W_g, cl_g, d_all) %>% mutate(variant = "grid", K = Kg, alpha = ag, C = C_PRIMARY, layers = "expression+methylation", .before = 1)
}, mc.cores = N_CORES, mc.set.seed = FALSE))

var_df <- bind_rows(variants) %>% bind_rows(grid_df)
write_csv(var_df, file.path(out_tab, "Table77_SNF_pooled_sensitivity_variants.csv"))
cat("\n[2] Pooled sensitivity variants (non-grid):\n")
print(var_df %>% filter(variant != "grid") %>%
        transmute(variant, K, alpha, C, sizes = cluster_sizes, resp_rate = resp_rate_by_cluster,
                  fisher_p = signif(fisher_p, 3), NMI_p = signif(NMI_perm_p, 3), graph_z = round(graph_z, 2), graph_p = signif(graph_perm_p, 3),
                  sex_fisher_p = signif(sex_fisher_p, 3), four_way_p = signif(four_way_sex_response_fisher_p, 3)) %>% as.data.frame(), row.names = FALSE)
grid_sum <- var_df %>% filter(variant == "grid") %>%
  summarise(n_settings = n(), frac_fisher_p05 = mean(fisher_p < 0.05), frac_graph_p05 = mean(graph_perm_p < 0.05),
            frac_sex_fisher_p05 = mean(sex_fisher_p < 0.05), median_fisher_p = median(fisher_p), median_sex_fisher_p = median(sex_fisher_p))
cat("\n[2] K x alpha grid summary (C=2, primary adjustment):\n"); print(as.data.frame(grid_sum), row.names = FALSE)

## ---------------------------------------------------------------------
## Figure 23: composite (fused network + strips, responder share, K x alpha grid)
## ---------------------------------------------------------------------
pal_resp <- c(non = "#B2182B", resp = "#2166AC")
pal_sex <- c(female = "#C51B7D", male = "#4D9221")

## 23A fused network heatmap, patients ordered by cluster, with response/sex/cluster strips
Wv <- W_prim; diag(Wv) <- NA
o <- memb_prim$patient_id[order(memb_prim$cluster, memb_prim$sex, memb_prim$responder)]
Wv <- Wv[o, o]; lim <- quantile(Wv, 0.98, na.rm = TRUE); Wv[Wv > lim] <- lim
hm <- as.data.frame(as.table(Wv)) %>% setNames(c("i", "j", "w")) %>%
  mutate(i = as.integer(factor(i, levels = o)), j = as.integer(factor(j, levels = o)), w = w / lim)
mo <- memb_prim[match(o, memb_prim$patient_id), ]
strip <- bind_rows(
  tibble(i = seq_len(nrow(mo)), track = "response", value = as.character(mo$responder)),
  tibble(i = seq_len(nrow(mo)), track = "sex", value = as.character(mo$sex)),
  tibble(i = seq_len(nrow(mo)), track = "cluster", value = paste0("cluster ", mo$cluster)))
pA <- ggplot(hm, aes(i, j, fill = w)) + geom_raster() +
  scale_fill_gradient(low = "white", high = "grey15", na.value = "white", name = "fused affinity\n(scaled)") +
  geom_tile(data = strip, aes(x = i, y = -1.5 * match(track, c("response", "sex", "cluster")), colour = value), inherit.aes = FALSE,
            fill = NA, height = 1.2, width = 0.9, linewidth = 1.2) +
  scale_colour_manual(values = c(non = "#B2182B", resp = "#2166AC", female = "#C51B7D", male = "#4D9221",
                                 `cluster 1` = "#1B9E77", `cluster 2` = "#D95F02"), name = NULL) +
  scale_y_reverse() + coord_cartesian(clip = "off") +
  labs(x = "patients (ordered by cluster, then sex, then response)", y = NULL) +
  theme_minimal(base_size = 10) + theme(axis.text = element_blank(), panel.grid = element_blank(), legend.position = "bottom")

## 23B responder share per cluster
pB <- memb_prim %>% count(cluster, responder) %>% group_by(cluster) %>% mutate(frac = n / sum(n)) %>%
  ggplot(aes(factor(cluster), frac, fill = responder)) + geom_col(width = 0.7) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), colour = "white", size = 3.5) +
  scale_fill_manual(values = pal_resp, labels = c("non-responder", "responder"), name = NULL) +
  labs(x = "SNF cluster (C = 2, pooled)", y = "share of patients") + theme_minimal(base_size = 10) + theme(legend.position = "bottom")

## 23C K x alpha grid (graph permutation p for response)
pC <- grid_df %>% ggplot(aes(factor(K), factor(alpha), fill = -log10(graph_perm_p))) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.3f\n(F %.2f)", graph_perm_p, fisher_p)), size = 2.6) +
  scale_fill_gradient(low = "white", high = "#2166AC", name = "-log10\ngraph perm p") +
  labs(x = "K (neighbours)", y = "alpha") + theme_minimal(base_size = 10) + theme(legend.position = "bottom")

fig23 <- pA / (pB + pC) + plot_layout(heights = c(2, 1.1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out_fig, "Figure23_SNF_pooled_composite.jpg"), fig23, width = 18, height = 22, units = "cm", dpi = 600, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/26b_sessionInfo.txt"))
cat(sprintf("\nOutputs: %s/Table76*.csv, %s/Table77*.csv, %s/Figure23_*.jpg\n", out_tab, out_tab, out_fig))
cat("=== Script 26b complete ===\n")
