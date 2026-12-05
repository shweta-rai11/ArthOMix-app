#!/usr/bin/env Rscript
# Script 30: sex-pooled, genome-wide multi-omics integration (n=79)
#
# Network-based (SNF, Wang et al. 2014 Nat Methods) + matrix-factorization
# (MOFA+, Argelaguet et al. 2020 Genome Biol) integration of PBMC expression
# (18,146 genes) and methylation (autosomal CpGs, sex chromosomes excluded --
# same rationale as analysis 11: X-inactivation/Y-absence make chrX/Y vary by
# sex by construction, which would trivially "detect" sex rather than reveal
# anything biological). ALL 79 matched patients pooled in ONE model -- not
# stratified by sex like every DIABLO/SNF run elsewhere in this project.
#
# Two questions neither the panel-restricted nor the sex-stratified work in
# this project answers:
#   1. On the full feature space, in one pooled model, is sex a dominant axis
#      of multi-omic patient structure -- and is there a response signal?
#   2. Formal sex x response INTERACTION at the multivariate level: does the
#      response signal captured by SNF's fused network / MOFA's factors
#      differ BETWEEN sexes, tested on ONE pooled fit (not two separately-fit
#      stratified models compared by eye)? This mirrors analysis 11's
#      gene-level `feature ~ drug + sex*response` test, but for the
#      integrated multivariate structure instead of one feature at a time.
#
# Covariate handling: label-blind residualisation on drug + age + the full
# 11 non-redundant EpiDISH 12-cell-type fractions (Mono held out as
# reference; fractions sum to 1). Previously this collapsed to 6 lineages
# and took 2 PCs, which under-adjusted for neutrophil/granulocyte and other
# minor-lineage composition and let it leak into "sex" signal -- see
# NEGATIVE_RESULTS_AND_METHODOLOGY_LOG.md 2026-09-23 entry. Applied BEFORE
# both SNF and MOFA so the two methods see identically adjusted data. Sex
# itself is deliberately NOT regressed out (it is the variable of interest
# here, not a nuisance covariate).

suppressMessages({
  library(SNFtool)
  library(MOFA2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(30)
base_dir <- "analyses/18_multiomics_genomewide_pooled"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

N_PERM <- as.integer(Sys.getenv("N_PERM", "10000"))
N_PERM_MOFA <- as.integer(Sys.getenv("N_PERM_MOFA", "2000"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
N_MOFA_FACTORS <- as.integer(Sys.getenv("N_MOFA_FACTORS", "15"))
N_HVP_METH <- as.integer(Sys.getenv("N_HVP_METH", "20000"))

cat("\n===== Script 30: genome-wide, sex-pooled SNF + MOFA+ (n=79) =====\n")
cat(sprintf("[settings] N_PERM=%d N_PERM_MOFA=%d N_CORES=%d N_MOFA_FACTORS=%d N_HVP_METH=%d\n",
            N_PERM, N_PERM_MOFA, N_CORES, N_MOFA_FACTORS, N_HVP_METH))

## ------------------------------------------------------------------
## 1. Data (RDS, not CSV -- the genome-wide CSVs are 1GB+ and far slower)
## ------------------------------------------------------------------
matching <- readRDS("data/processed/patient_matching_master.rds")
logcpm <- readRDS("data/processed/rnaseq_qc_PBMC.rds")$logcpm
meth_obj <- readRDS("data/processed/methylation_qc.rds")
mval <- meth_obj$mvalue
ann <- readRDS("data/processed/methylation_cpg_annotation.rds")
t13 <- "analyses/13_cross_omics_39_response/results/tables"
cf12 <- read_csv(file.path(t13, "Table51a_epidish_cent12CT_fractions.csv"), show_col_types = FALSE)

cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample),
                               patient_id %in% colnames(logcpm), patient_id %in% colnames(mval))
stopifnot(setequal(cohort$patient_id, cf12$patient_id))
cell_covars <- setdiff(names(cf12), c("patient_id", "Mono"))  # 11/12 EpiDISH lineages; Mono is the reference (fractions sum to 1)
meta <- cohort %>% transmute(patient_id,
                              sex = factor(ifelse(sex == "f", "female", "male"), levels = c("female", "male")),
                              responder = factor(ifelse(response == "no", "non", "resp"), levels = c("non", "resp")),
                              response = factor(response, levels = c("no", "moderate", "good")),
                              drug = factor(treatment, levels = c("Adalimumab", "Etanercept")), age) %>%
  left_join(cf12 %>% dplyr::select(patient_id, all_of(cell_covars)), by = "patient_id")
ids <- meta$patient_id
cat(sprintf("[cohort] n=%d (female=%d, male=%d)\n", length(ids), sum(meta$sex == "female"), sum(meta$sex == "male")))
print(meta %>% count(sex, drug, responder) %>% pivot_wider(names_from = responder, values_from = n) %>% as.data.frame(), row.names = FALSE)

E <- logcpm[, ids]
autosomal <- ann$CpG[!ann$Chromosome %in% c("chrX", "chrY") & !is.na(ann$Chromosome)]
M_all <- mval[intersect(autosomal, rownames(mval)), ids]
cat(sprintf("[data] expression %d genes; methylation %d autosomal CpGs (sex-chr excluded)\n", nrow(E), nrow(M_all)))

## ------------------------------------------------------------------
## 2. Shared preprocessing: label-blind covariate residualisation
## ------------------------------------------------------------------
Cmat <- model.matrix(as.formula(paste("~ drug + age +", paste(cell_covars, collapse = " + "))), meta)
residualise <- function(X) {
  X <- X[, ids, drop = FALSE]
  mu <- rowMeans(X, na.rm = TRUE); keep <- !is.na(mu)
  X <- X[keep, , drop = FALSE]; mu <- mu[keep]
  i <- which(is.na(X), arr.ind = TRUE); if (nrow(i) > 0) X[i] <- mu[i[, 1]]
  R <- t(X) - Cmat %*% qr.coef(qr(Cmat), t(X))
  R[, apply(R, 2, sd) > 1e-8, drop = FALSE]
}
t0 <- Sys.time()
Er <- residualise(E)
Mr <- residualise(M_all)
cat(sprintf("[adjust] residualised expression %d genes, methylation %d CpGs on ~drug+age+%s (%.1fs)\n",
            ncol(Er), ncol(Mr), paste(cell_covars, collapse = "+"), as.numeric(Sys.time() - t0, units = "secs")))

## ====================================================================
## PART A -- Network-based integration: SNF, pooled, full feature space
## ====================================================================
cat("\n----- Part A: SNF (network-based), genome-wide, sex-pooled -----\n")
En <- standardNormalization(Er); Mn <- standardNormalization(Mr)
K <- max(5, round(length(ids) / 5)); ALPHA <- 0.5; SNF_T <- 20
cat(sprintf("[SNF settings] K=%d alpha=%.1f T=%d (K rule matches project convention: max(5,round(n/5)))\n", K, ALPHA, SNF_T))

t0 <- Sys.time()
W_e <- affinityMatrix((dist2(En, En))^(1 / 2), K, ALPHA)
W_m <- affinityMatrix((dist2(Mn, Mn))^(1 / 2), K, ALPHA)
W <- SNF(list(W_e, W_m), K, SNF_T); dimnames(W) <- list(ids, ids)
cat(sprintf("[SNF] fused network built (%.1fs)\n", as.numeric(Sys.time() - t0, units = "secs")))

cl2 <- spectralClustering(W, 2)
eg <- estimateNumberOfClustersGivenGraph(W, NUMC = 2:6)
d <- meta

same_minus_diff <- function(Wm, y) { S <- outer(y, y, "=="); off <- upper.tri(Wm); mean(Wm[off & S]) - mean(Wm[off & !S]) }
perm_within <- function(y, strata) { for (g in split(seq_along(y), strata)) if (length(g) > 1) y[g] <- y[g][sample.int(length(g))]; y }

## A1. Is sex a dominant axis of the pooled fused network?
sex_graph_obs <- same_minus_diff(W, as.character(d$sex))
null_sex <- unlist(mclapply(seq_len(N_PERM), function(i) same_minus_diff(W, sample(as.character(d$sex))), mc.cores = N_CORES))
sex_graph_p <- (1 + sum(null_sex >= sex_graph_obs)) / (1 + N_PERM)
sex_fisher_p <- fisher.test(table(cl2, d$sex))$p.value
sex_nmi <- calNMI(cl2, as.character(d$sex))
cat(sprintf("[A1: sex as unsupervised axis] graph obs=%.4f perm p=%.4g | 2-cluster Fisher p=%.4g | NMI=%.3f\n",
            sex_graph_obs, sex_graph_p, sex_fisher_p, sex_nmi))

## A2. Pooled response effect (baseline, not yet sex-specific)
resp_graph_obs <- same_minus_diff(W, as.character(d$responder))
null_resp <- unlist(mclapply(seq_len(N_PERM), function(i) same_minus_diff(W, perm_within(as.character(d$responder), d$drug)), mc.cores = N_CORES))
resp_graph_p <- (1 + sum(null_resp >= resp_graph_obs)) / (1 + N_PERM)
resp_fisher_p <- fisher.test(table(cl2, d$responder))$p.value
cat(sprintf("[A2: pooled response effect] graph obs=%.4f perm p=%.4g | 2-cluster Fisher p=%.4g\n",
            resp_graph_obs, resp_graph_p, resp_fisher_p))

## A3. Formal sex x response INTERACTION on the ONE pooled network:
##     response-affinity effect computed within female and within male
##     submatrices of the SAME fused W; interaction = female effect - male effect
graph_within_sex <- function(Wm, y, sexvec, s) { idx <- which(sexvec == s); same_minus_diff(Wm[idx, idx], y[idx]) }
eff_f <- graph_within_sex(W, as.character(d$responder), d$sex, "female")
eff_m <- graph_within_sex(W, as.character(d$responder), d$sex, "male")
inter_obs <- eff_f - eff_m
strata_sd <- interaction(d$sex, d$drug, drop = TRUE)
null_inter <- unlist(mclapply(seq_len(N_PERM), function(i) {
  yp <- perm_within(as.character(d$responder), strata_sd)
  graph_within_sex(W, yp, d$sex, "female") - graph_within_sex(W, yp, d$sex, "male")
}, mc.cores = N_CORES))
inter_p <- (1 + sum(abs(null_inter) >= abs(inter_obs))) / (1 + N_PERM)
inter_z <- (inter_obs - mean(null_inter)) / sd(null_inter)
cat(sprintf("[A3: SNF sex x response INTERACTION] female effect=%.4f male effect=%.4f diff=%.4f z=%.2f perm p=%.4g\n",
            eff_f, eff_m, inter_obs, inter_z, inter_p))

snf_summary <- tibble(
  n = length(ids), K = K, alpha = ALPHA, T = SNF_T, eigengap_best_C = eg[[1]],
  cluster_sizes = paste(table(cl2), collapse = "/"),
  sex_graph_obs = sex_graph_obs, sex_graph_perm_p = sex_graph_p, sex_fisher_p = sex_fisher_p, sex_NMI = sex_nmi,
  resp_graph_obs = resp_graph_obs, resp_graph_perm_p = resp_graph_p, resp_fisher_p = resp_fisher_p,
  female_resp_graph_effect = eff_f, male_resp_graph_effect = eff_m,
  interaction_diff = inter_obs, interaction_z = inter_z, interaction_perm_p = inter_p)
write_csv(snf_summary, file.path(out_tab, "Table80_SNF_genomewide_pooled_summary.csv"))

memb <- d %>% mutate(cluster = cl2)
write_csv(memb, file.path(out_tab, "Table80b_SNF_genomewide_pooled_membership.csv"))

## which genes/CpGs separate the two clusters (adjusted data, Wilcoxon + BH)
feat_cl <- bind_rows(
  tibble(block = "expression", feature = colnames(Er),
         p = apply(Er, 2, function(v) wilcox.test(v[cl2 == 1], v[cl2 == 2], exact = FALSE)$p.value),
         mean_diff = colMeans(Er[cl2 == 1, , drop = FALSE]) - colMeans(Er[cl2 == 2, , drop = FALSE])),
  tibble(block = "methylation", feature = colnames(Mr),
         p = apply(Mr, 2, function(v) wilcox.test(v[cl2 == 1], v[cl2 == 2], exact = FALSE)$p.value),
         mean_diff = colMeans(Mr[cl2 == 1, , drop = FALSE]) - colMeans(Mr[cl2 == 2, , drop = FALSE]))
) %>% group_by(block) %>% mutate(fdr = p.adjust(p, "BH")) %>% ungroup() %>% arrange(block, p)
write_csv(feat_cl, file.path(out_tab, "Table80c_SNF_cluster_defining_features.csv"))
cat("\n[SNF cluster-defining features] n significant at FDR<0.05:\n")
print(feat_cl %>% group_by(block) %>% summarise(n_tested = n(), n_fdr05 = sum(fdr < 0.05), .groups = "drop") %>% as.data.frame(), row.names = FALSE)

## Figure: fused network ordered by sex / response / cluster
Wp <- W; diag(Wp) <- NA
o <- memb$patient_id[order(memb$sex, memb$responder, memb$cluster)]
Wp <- Wp[o, o]; lim <- quantile(Wp, 0.98, na.rm = TRUE); Wp[Wp > lim] <- lim
hm <- as.data.frame(as.table(Wp)) %>% setNames(c("i", "j", "w")) %>%
  mutate(i = as.integer(factor(i, levels = o)), j = as.integer(factor(j, levels = o)), w = w / lim)
p80 <- ggplot(hm, aes(i, j, fill = w)) + geom_raster() +
  scale_fill_gradient(low = "white", high = "grey15", na.value = "white", name = "fused affinity\n(scaled)") +
  labs(x = "patients (ordered by sex, response, SNF cluster)", y = NULL,
       title = "Genome-wide SNF fused network, sex-pooled (n=79)",
       subtitle = sprintf("sex graph perm p=%.3g | response graph perm p=%.3g | sex x response interaction perm p=%.3g",
                           sex_graph_p, resp_graph_p, inter_p)) +
  theme_minimal(base_size = 11) + theme(axis.text = element_blank(), panel.grid = element_blank())
ggsave(file.path(out_fig, "Figure24_SNF_genomewide_pooled_network.jpg"), p80, width = 7, height = 6.5, dpi = 300)

## ====================================================================
## PART B -- Matrix factorization: MOFA+, pooled, single group
## ====================================================================
cat("\n----- Part B: MOFA+ (matrix factorization), genome-wide, sex-pooled -----\n")
var_cpg <- apply(Mr, 2, var)
hvp <- names(sort(var_cpg, decreasing = TRUE))[seq_len(min(N_HVP_METH, ncol(Mr)))]
Mr_hvp <- Mr[, hvp, drop = FALSE]
cat(sprintf("[MOFA feature scope] expression: all %d genes | methylation: top %d most-variable of %d autosomal CpGs\n",
            ncol(Er), ncol(Mr_hvp), ncol(Mr)))

views <- list(expression = t(Er), methylation = t(Mr_hvp))
mofa <- create_mofa(views)
dopts <- get_default_data_options(mofa)
mopts <- get_default_model_options(mofa); mopts$num_factors <- N_MOFA_FACTORS
topts <- get_default_training_options(mofa); topts$seed <- 30; topts$convergence_mode <- "fast"
mofa <- prepare_mofa(mofa, data_options = dopts, model_options = mopts, training_options = topts)

t0 <- Sys.time()
mofa <- run_mofa(mofa, outfile = file.path(base_dir, "results/mofa_genomewide_pooled_fit.hdf5"), use_basilisk = TRUE)
cat(sprintf("[MOFA] trained (%.1f min)\n", as.numeric(Sys.time() - t0, units = "mins")))
saveRDS(mofa, file.path(base_dir, "results/mofa_genomewide_pooled_fit.rds"))

Z <- get_factors(mofa)[[1]]
Z <- Z[ids, , drop = FALSE]
ve <- get_variance_explained(mofa)$r2_per_factor[[1]]
write_csv(as.data.frame(ve) %>% tibble::rownames_to_column("view"), file.path(out_tab, "Table81_MOFA_variance_explained.csv"))

fac_df <- as.data.frame(Z); colnames(fac_df) <- paste0("Factor", seq_len(ncol(Z)))
fac_df$patient_id <- rownames(Z)
fac_df <- left_join(fac_df, meta, by = "patient_id")

## B1. Per-factor sex/response association + formal sex x response interaction
##     (mirrors analysis 11's feature ~ drug + sex*response, at the factor level)
interaction_test <- function(fname) {
  f <- fac_df[[fname]]
  fac_formula <- as.formula(paste("f ~ drug + age +", paste(cell_covars, collapse = " + "), "+ sex * responder"))
  fit <- lm(fac_formula, data = fac_df)
  co <- summary(fit)$coefficients
  inter_row <- grep(":", rownames(co))
  obs_t <- co[inter_row, "t value"]
  null_t <- replicate(N_PERM_MOFA, {
    fdf2 <- fac_df
    for (g in split(seq_len(nrow(fdf2)), interaction(fdf2$sex, fdf2$drug, drop = TRUE)))
      if (length(g) > 1) fdf2$responder[g] <- fdf2$responder[g][sample.int(length(g))]
    fit0 <- lm(fac_formula, data = fdf2)
    summary(fit0)$coefficients[inter_row, "t value"]
  })
  tibble(factor = fname,
         sex_main_p = co[grep("^sexmale", rownames(co))[1], "Pr(>|t|)"],
         response_main_p = co[grep("^responderresp", rownames(co))[1], "Pr(>|t|)"],
         interaction_t = obs_t, interaction_p_parametric = co[inter_row, "Pr(>|t|)"],
         interaction_p_perm = (1 + sum(abs(null_t) >= abs(obs_t))) / (1 + length(null_t)))
}
mofa_interaction <- bind_rows(lapply(colnames(Z)[seq_len(ncol(Z))], interaction_test)) %>%
  mutate(sex_main_fdr = p.adjust(sex_main_p, "BH"), response_main_fdr = p.adjust(response_main_p, "BH"),
         interaction_fdr_perm = p.adjust(interaction_p_perm, "BH"))
write_csv(mofa_interaction, file.path(out_tab, "Table82_MOFA_factor_sex_response_interaction.csv"))
cat("\n[B1: MOFA factor-level sex x response interaction test]\n")
print(mofa_interaction %>% transmute(factor, sex_main_p = signif(sex_main_p, 3), response_main_p = signif(response_main_p, 3),
                                      interaction_t = round(interaction_t, 2), interaction_p_perm = signif(interaction_p_perm, 3),
                                      interaction_fdr_perm = signif(interaction_fdr_perm, 3)) %>% as.data.frame(), row.names = FALSE)

## B2. Top loading features for any factor reaching interaction p<0.05 (candidate sex-specific biomarkers)
sig_factors <- mofa_interaction$factor[mofa_interaction$interaction_p_perm < 0.05]
if (length(sig_factors) > 0) {
  W_list <- get_weights(mofa)
  load_tab <- bind_rows(lapply(sig_factors, function(fn) {
    fidx <- as.integer(sub("Factor", "", fn))
    bind_rows(lapply(names(W_list), function(v) {
      w <- W_list[[v]][, fidx]
      tibble(factor = fn, view = v, feature = names(w), weight = w) %>% arrange(desc(abs(weight))) %>% slice_head(n = 25)
    }))
  }))
  write_csv(load_tab, file.path(out_tab, "Table83_MOFA_interaction_factor_top_loadings.csv"))
  cat(sprintf("\n[B2] %d factor(s) reach interaction perm p<0.05: %s -- top loadings written to Table83\n",
              length(sig_factors), paste(sig_factors, collapse = ", ")))
} else {
  cat("\n[B2] No factor reaches interaction perm p<0.05 -- no candidate loading table written.\n")
}

## Figure: variance explained + factor-covariate correlation
ve_df <- as.data.frame(ve) %>% tibble::rownames_to_column("view") %>% pivot_longer(-view, names_to = "factor", values_to = "r2")
ve_df$factor <- factor(ve_df$factor, levels = paste0("Factor", seq_len(ncol(Z))))
p81 <- ggplot(ve_df, aes(factor, r2, fill = view)) + geom_col(position = "dodge") +
  labs(x = NULL, y = "variance explained (R2)", title = "MOFA+ variance explained per factor, genome-wide sex-pooled model") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_fig, "Figure25_MOFA_variance_explained.jpg"), p81, width = 9, height = 4.5, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/30_sessionInfo.txt"))
cat("\n=== Script 30 complete ===\n")
