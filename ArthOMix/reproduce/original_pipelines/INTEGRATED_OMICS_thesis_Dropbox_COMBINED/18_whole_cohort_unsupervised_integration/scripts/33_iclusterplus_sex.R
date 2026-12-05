#!/usr/bin/env Rscript
# Script 33: iClusterPlus (Mo et al. 2013 PNAS/2018 Biostatistics) joint
# latent-variable clustering, sex-pooled, genome-wide-filtered. A third,
# methodologically distinct integration family alongside SNF (network) and
# MOFA (variational factor model) -- iClusterPlus uses a penalized-regression
# joint latent model fit by EM, so it can surface structure the other two
# miss. This project's git history shows it was used once pre-rebuild
# ("Phase 6c"); this is a fresh, genome-wide-filtered run in the current
# pipeline, testing whether the K=1 (2-cluster) joint latent structure lines
# up with sex.
#
# iClusterPlus does not scale to genome-wide features (EM + lasso tuning
# across hundreds of thousands of CpGs is computationally prohibitive) --
# every published use pre-filters to O(1,000-2,000) features per block.
# Here: top-variable genes/CpGs AFTER the same drug+age+<11 EpiDISH cell
# fractions>+rf residualisation used throughout this analysis folder, sex
# chromosomes excluded from methylation.

suppressMessages({
  library(iClusterPlus)
  library(dplyr)
  library(readr)
  library(parallel)
})

set.seed(33)
base_dir <- "analyses/18_multiomics_genomewide_pooled"
out_tab <- file.path(base_dir, "results/tables")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)

N_TOP_EXPR <- as.integer(Sys.getenv("N_TOP_EXPR", "2000"))
N_TOP_METH <- as.integer(Sys.getenv("N_TOP_METH", "2000"))
N_LAMBDA <- as.integer(Sys.getenv("N_LAMBDA", "8"))  # must be one of iClusterPlus's fixed values: 8,13,21,34,55,89,144,233,377,610
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))

cat("\n===== Script 33: iClusterPlus, sex-pooled, genome-wide-filtered =====\n")
cat(sprintf("[settings] top_expr=%d top_meth=%d n_lambda=%d\n", N_TOP_EXPR, N_TOP_METH, N_LAMBDA))

## ------------------------------------------------------------------
## 1. Data + residualisation (identical recipe to script 30/34, rf added)
## ------------------------------------------------------------------
matching <- readRDS("data/processed/patient_matching_master.rds")
logcpm <- readRDS("data/processed/rnaseq_qc_PBMC.rds")$logcpm
mval <- readRDS("data/processed/methylation_qc.rds")$mvalue
ann <- readRDS("data/processed/methylation_cpg_annotation.rds")
t13 <- "analyses/13_cross_omics_39_response/results/tables"
cf12 <- read_csv(file.path(t13, "Table51a_epidish_cent12CT_fractions.csv"), show_col_types = FALSE)

cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample),
                               patient_id %in% colnames(logcpm), patient_id %in% colnames(mval))
cell_covars <- setdiff(names(cf12), c("patient_id", "Mono"))  # 11/12 EpiDISH lineages; Mono is the reference (fractions sum to 1)
meta <- cohort %>% transmute(patient_id,
                              sex = factor(ifelse(sex == "f", "female", "male"), levels = c("female", "male")),
                              responder = factor(ifelse(response == "no", "non", "resp"), levels = c("non", "resp")),
                              drug = factor(treatment, levels = c("Adalimumab", "Etanercept")), age,
                              rf = factor(rf, levels = c("Negative", "Positive"))) %>%
  left_join(cf12 %>% dplyr::select(patient_id, all_of(cell_covars)), by = "patient_id")
ids <- meta$patient_id
d <- meta

autosomal_genes <- readRDS("data/processed/autosomal_gene_ensembl_ids.rds")
E <- logcpm[intersect(autosomal_genes, rownames(logcpm)), ids]
autosomal <- ann$CpG[!ann$Chromosome %in% c("chrX", "chrY") & !is.na(ann$Chromosome)]
M_all <- mval[intersect(autosomal, rownames(mval)), ids]

Cmat <- model.matrix(as.formula(paste("~ drug + age + rf +", paste(cell_covars, collapse = " + "))), meta)
residualise <- function(X) {
  X <- X[, ids, drop = FALSE]
  mu <- rowMeans(X, na.rm = TRUE); keep <- !is.na(mu)
  X <- X[keep, , drop = FALSE]; mu <- mu[keep]
  i <- which(is.na(X), arr.ind = TRUE); if (nrow(i) > 0) X[i] <- mu[i[, 1]]
  R <- t(X) - Cmat %*% qr.coef(qr(Cmat), t(X))
  R[, apply(R, 2, sd) > 1e-8, drop = FALSE]
}
Er <- residualise(E); Mr <- residualise(M_all)

top_var <- function(X, n) X[, order(apply(X, 2, var), decreasing = TRUE)[seq_len(min(n, ncol(X)))], drop = FALSE]
Ef <- top_var(Er, N_TOP_EXPR); Mf <- top_var(Mr, N_TOP_METH)
cat(sprintf("[data] filtered to top %d expression genes, top %d methylation CpGs (post-residualisation variance)\n", ncol(Ef), ncol(Mf)))

## ------------------------------------------------------------------
## 2. iClusterPlus, K=1 (2 clusters), gaussian likelihoods for both blocks,
##    small lambda grid via BIC (tune.iClusterPlus) to keep runtime bounded
## ------------------------------------------------------------------
cat("\n[running] tune.iClusterPlus (this is the slow part)...\n")
t0 <- Sys.time()
tuned <- tune.iClusterPlus(cpus = N_CORES, dt1 = Ef, dt2 = Mf, type = c("gaussian", "gaussian"),
                            K = 1, n.lambda = N_LAMBDA, scale.lambda = c(1, 1), maxiter = 20)
cat(sprintf("[done] tuning (%.1f min)\n", as.numeric(Sys.time() - t0, units = "mins")))

bic <- sapply(tuned$fit, function(f) f$BIC)
best <- which.min(bic)
fit <- tuned$fit[[best]]
cl <- fit$clusters
cat(sprintf("[selected] lambda index %d/%d by BIC (BIC=%.1f) | cluster sizes: %s\n",
            best, N_LAMBDA, bic[best], paste(table(cl), collapse = "/")))

## ------------------------------------------------------------------
## 3. Does the joint latent cluster line up with sex / response?
## ------------------------------------------------------------------
d2 <- d %>% mutate(cluster = cl)
sex_fisher <- fisher.test(table(d2$cluster, d2$sex))
resp_fisher <- fisher.test(table(d2$cluster, d2$responder))
cat(sprintf("\n[cluster vs sex] Fisher p=%.4g | table:\n", sex_fisher$p.value)); print(table(cluster = cl, sex = d2$sex))
cat(sprintf("\n[cluster vs response] Fisher p=%.4g | table:\n", resp_fisher$p.value)); print(table(cluster = cl, responder = d2$responder))

## sex x response: within each cluster, does response rate differ by sex? (small-n exploratory)
tab3 <- d2 %>% count(cluster, sex, responder)
inter_p <- tryCatch(fisher.test(table(d2$cluster, interaction(d2$sex, d2$responder, drop = TRUE)), simulate.p.value = TRUE, B = 1e5)$p.value, error = function(e) NA_real_)
cat(sprintf("\n[cluster vs sex x response, 4-way] Fisher (simulated) p=%.4g\n", inter_p))

summary_tab <- tibble(n = nrow(d2), n_expr_features = ncol(Ef), n_meth_features = ncol(Mf), best_lambda_idx = best,
                       cluster_sizes = paste(table(cl), collapse = "/"),
                       sex_fisher_p = sex_fisher$p.value, resp_fisher_p = resp_fisher$p.value, cluster_sex_resp_4way_p = inter_p)
write_csv(summary_tab, file.path(out_tab, "Table91_iClusterPlus_sex_summary.csv"))
write_csv(d2 %>% select(patient_id, sex, drug, responder, age, rf, cluster), file.path(out_tab, "Table91b_iClusterPlus_membership.csv"))
write_csv(tab3, file.path(out_tab, "Table91c_iClusterPlus_cluster_by_sex_response.csv"))
saveRDS(fit, file.path(base_dir, "results/iclusterplus_sex_fit.rds"))

cat("\n=== Script 33 complete ===\n")
