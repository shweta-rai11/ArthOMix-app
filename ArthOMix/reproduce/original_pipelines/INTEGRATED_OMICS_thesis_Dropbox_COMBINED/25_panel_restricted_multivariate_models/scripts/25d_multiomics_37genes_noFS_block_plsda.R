#!/usr/bin/env Rscript
# Script 25d: true no-feature-selection multi-omics response model on the 37
# cross-omics genes (expression) + their linked CpGs (methylation), by sex
# and by drug. Companion to script 25, whose DIABLO model (block.splsda)
# SELECTS a subset of the 37 genes / CpGs per component via inner-CV-tuned
# keepX. This script asks the narrower question: does the FULL fixed
# 37-gene / all-linked-CpG multivariate block separate responders from
# non-responders at all, with no sparsity / feature selection applied --
# i.e. does script 25's apparent signal depend on *which* subset of features
# DIABLO selects, or is it there in the full block regardless?
#
# Model: mixOmics::block.plsda (the genuine non-sparse counterpart of
# block.splsda; NOT block.splsda with keepX set to the full width), ncomp=1,
# same DESIGN matrix as script 25. There is no sparsity hyperparameter, so
# there is no inner-CV tuning loop -- this script is deliberately simpler
# and faster than script 25's nested CV.
#
# Data construction, strata, per-fold covariate residualisation, AUROC /
# DeLong CI, and the whole-pipeline permutation null are all identical to
# script 25 (prep_fold, strata, auc_fast, strat_folds, perm_within, DESIGN,
# FORM_POOLED / FORM_DRUG all reused verbatim).

suppressMessages({
  library(mixOmics)
  library(pROC)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(parallel)
})

RNGkind("L'Ecuyer-CMRG")
set.seed(25004)
base_dir <- "analyses/14_multiomics_37genes_sex_drug"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
t13 <- "analyses/13_cross_omics_39_response/results/tables"

## N_REPEAT and N_PERM_CV match script 25's defaults: with no inner-CV
## tuning loop, each repeat/permutation here is one 5-fold block.plsda fit
## (no GRID search), so this is much cheaper per-unit than script 25 and the
## same budget is affordable.
N_REPEAT <- as.integer(Sys.getenv("N_REPEAT", "10"))
N_PERM_CV <- as.integer(Sys.getenv("N_PERM_CV", "200"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
K_OUTER <- 5
MODEL_NAME <- "block.plsda_noFS"

cat("\n===== Script 25d: no-feature-selection block.plsda, 37 genes + linked CpGs, by sex and drug =====\n")
cat(sprintf("[settings] outer %d-fold x %d repeats; CV permutations %d; cores %d; model=%s (ncomp=1, no keepX)\n",
            K_OUTER, N_REPEAT, N_PERM_CV, N_CORES, MODEL_NAME))

## ---------------------------------------------------------------------
## Data (identical construction to script 25)
## ---------------------------------------------------------------------
g39 <- read_csv("CROSS_OMICS_39_BIOMARKERS.csv", show_col_types = FALSE) %>% mutate(MHC = as.logical(toupper(as.character(MHC))))
genes37 <- setdiff(g39$gene, c("ZBTB9", "H2AC15"))
stopifnot(length(genes37) == 37)
matching <- readRDS("data/processed/patient_matching_master.rds")
logcpm <- readRDS("data/processed/rnaseq_qc_PBMC.rds")$logcpm
cf12 <- read_csv(file.path(t13, "Table51a_epidish_cent12CT_fractions.csv"), show_col_types = FALSE)
links <- read_csv(file.path(t13, "Table51c_linked_cpgs_per_gene.csv"), show_col_types = FALSE)

cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample), patient_id %in% colnames(logcpm))
stopifnot(all(cohort$response %in% c("good", "moderate", "no")), setequal(cohort$patient_id, cf12$patient_id))
lineage <- cf12 %>% transmute(patient_id, CD4T = CD4Tnv + CD4Tmem + Treg, CD8T = CD8Tnv + CD8Tmem, B = Bnv + Bmem, NK, Mono, Gran = Neu + Eos + Baso)
pcs <- prcomp(as.matrix(lineage[, -1]), center = TRUE, scale. = TRUE)$x
meta <- cohort %>% transmute(patient_id,
                             sex = factor(ifelse(sex == "f", "female", "male"), levels = c("female", "male")),
                             responder = factor(ifelse(response == "no", "non", "resp"), levels = c("non", "resp")),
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
meth_all <- readRDS("data/processed/methylation_qc.rds")$mvalue[, ids_all]
M <- meth_all[intersect(cpg_set, rownames(meth_all)), ]
rm(meth_all); invisible(gc())
cat(sprintf("[data] n=%d patients; expression block %d genes; methylation block %d CpGs\n", length(ids_all), nrow(E), nrow(M)))
print(meta %>% count(sex, drug, responder) %>% pivot_wider(names_from = responder, values_from = n) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Fold machinery (identical to script 25: all statistics learned from
## training patients only)
## ---------------------------------------------------------------------
FORM_POOLED <- "~ drug + age + cellPC1 + cellPC2"
FORM_DRUG <- "~ age + cellPC1 + cellPC2"
prep_fold <- function(tr, te, form) {
  Mtr <- M[, tr, drop = FALSE]; Mte <- M[, te, drop = FALSE]
  mu <- rowMeans(Mtr, na.rm = TRUE); keep <- !is.na(mu)
  Mtr <- Mtr[keep, , drop = FALSE]; Mte <- Mte[keep, , drop = FALSE]; mu <- mu[keep]
  i <- which(is.na(Mtr), arr.ind = TRUE); if (nrow(i) > 0) Mtr[i] <- mu[i[, 1]]
  i <- which(is.na(Mte), arr.ind = TRUE); if (nrow(i) > 0) Mte[i] <- mu[i[, 1]]
  Ctr <- model.matrix(as.formula(form), meta[match(tr, meta$patient_id), ])
  Cte <- model.matrix(as.formula(form), meta[match(te, meta$patient_id), ])
  resid <- function(Ytr, Yte) {
    B <- qr.coef(qr(Ctr), t(Ytr)); B[is.na(B)] <- 0
    list(tr = t(Ytr) - Ctr %*% B, te = t(Yte) - Cte %*% B)
  }
  e <- resid(E[, tr, drop = FALSE], E[, te, drop = FALSE]); m <- resid(Mtr, Mte)
  ok_e <- apply(e$tr, 2, sd) > 1e-8; ok_m <- apply(m$tr, 2, sd) > 1e-8
  list(tr = list(expression = e$tr[, ok_e, drop = FALSE], methylation = m$tr[, ok_m, drop = FALSE]),
       te = list(expression = e$te[, ok_e, drop = FALSE], methylation = m$te[, ok_m, drop = FALSE]))
}
DESIGN <- matrix(c(0, 0.1, 0.1, 0), 2, dimnames = list(c("expression", "methylation"), c("expression", "methylation")))
## the no-FS fit: block.plsda, NO keepX argument at all (that is what makes it non-sparse)
fit_plsda_noFS <- function(X, y) suppressMessages(suppressWarnings(block.plsda(X, y, ncomp = 1, design = DESIGN)))
score_plsda <- function(fit, Xn) suppressMessages(suppressWarnings(predict(fit, newdata = Xn)))$AveragedPredict[, "resp", 1]
auc_fast <- function(y, s) {
  ok <- !is.na(s); y <- y[ok]; s <- s[ok]; n1 <- sum(y == "resp"); n0 <- sum(y == "non")
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(s)[y == "resp"]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
strat_folds <- function(y, k) {
  f <- integer(length(y))
  for (lv in levels(y)) { idx <- which(y == lv); f[idx] <- sample(rep_len(seq_len(k), length(idx))) }
  f
}

## One outer CV repeat -> out-of-fold scores for the no-FS block.plsda model.
## No inner tuning loop: there is no sparsity hyperparameter.
cv_repeat_noFS <- function(ids, y, form, seed) {
  set.seed(seed)
  k <- min(K_OUTER, min(table(y)))
  f <- strat_folds(y, k)
  sc <- setNames(rep(NA_real_, length(ids)), ids)
  for (j in seq_len(k)) {
    tr <- ids[f != j]; te <- ids[f == j]; ytr <- y[f != j]
    P <- prep_fold(tr, te, form)
    fit <- tryCatch(fit_plsda_noFS(P$tr, ytr), error = function(e) NULL)
    if (!is.null(fit)) sc[te] <- tryCatch(score_plsda(fit, P$te), error = function(e) NA_real_)
  }
  sc
}
perm_within <- function(y, strata_fac) {
  y <- as.character(y)
  for (g in split(seq_along(y), strata_fac)) y[g] <- if (length(g) > 1) sample(y[g]) else y[g]
  factor(y, levels = c("non", "resp"))
}

## ---------------------------------------------------------------------
## Nested-CV-free (no inner tuning) prediction per stratum + permutation null
## ---------------------------------------------------------------------
strata <- list(
  female = list(sex = "female", drug = NULL), male = list(sex = "male", drug = NULL),
  female_Adalimumab = list(sex = "female", drug = "Adalimumab"), female_Etanercept = list(sex = "female", drug = "Etanercept"),
  male_Adalimumab = list(sex = "male", drug = "Adalimumab"), male_Etanercept = list(sex = "male", drug = "Etanercept"))
stratum_ids <- function(s) meta$patient_id[meta$sex == s$sex & (if (is.null(s$drug)) TRUE else meta$drug == s$drug)]

perf <- list(); oof_all <- list(); null_all <- list(); ave_inner <- list()
for (sn in names(strata)) {
  s <- strata[[sn]]; ids <- stratum_ids(s); y <- meta$responder[match(ids, meta$patient_id)]
  form <- if (is.null(s$drug)) FORM_POOLED else FORM_DRUG
  drug_fac <- meta$drug[match(ids, meta$patient_id)]
  t0 <- Sys.time()
  reps <- mclapply(seq_len(N_REPEAT), function(r) cv_repeat_noFS(ids, y, form, 25004000 + r), mc.cores = N_CORES, mc.set.seed = FALSE)
  auc_rep <- sapply(reps, function(v) auc_fast(y, v))
  nulls <- mclapply(seq_len(N_PERM_CV), function(b) {
    set.seed(25005000 + b); yp <- perm_within(y, drug_fac)
    v <- cv_repeat_noFS(ids, yp, form, 25006000 + b)
    auc_fast(yp, v)
  }, mc.cores = N_CORES, mc.set.seed = FALSE)
  nullv <- unlist(nulls)
  avg_score <- Reduce(`+`, reps) / N_REPEAT
  ro <- tryCatch(roc(y, avg_score, levels = c("non", "resp"), direction = "<", quiet = TRUE), error = function(e) NULL)
  ci <- if (is.null(ro)) c(NA, NA, NA) else as.numeric(ci.auc(ro, method = "delong"))
  obs <- mean(auc_rep, na.rm = TRUE)
  perf[[sn]] <- tibble(stratum = sn, n = length(ids), n_resp = sum(y == "resp"), model = MODEL_NAME,
                       AUROC_mean_repeats = obs, AUROC_sd_repeats = sd(auc_rep, na.rm = TRUE),
                       AUROC_min = min(auc_rep, na.rm = TRUE), AUROC_max = max(auc_rep, na.rm = TRUE),
                       AUROC_avg_score = ci[2], DeLong_CI_L = ci[1], DeLong_CI_R = ci[3],
                       null_mean = mean(nullv, na.rm = TRUE), null_q95 = unname(quantile(nullv, 0.95, na.rm = TRUE)),
                       perm_p = (1 + sum(nullv >= obs, na.rm = TRUE)) / (1 + sum(!is.na(nullv))), n_perm = sum(!is.na(nullv)))
  oof_all[[sn]] <- tibble(patient_id = ids, stratum = sn, responder = y, score = avg_score)
  null_all[[sn]] <- tibble(stratum = sn, AUROC_null = nullv)

  ## final full-data fit for this stratum: descriptive between-block canonical correlation (AVE_inner)
  set.seed(259904)
  Pfull <- prep_fold(ids, ids[1], form)
  fit_full <- fit_plsda_noFS(Pfull$tr, y)
  saveRDS(fit_full, file.path(base_dir, "results", sprintf("block_plsda37_noFS_%s_final_fit.rds", sn)))
  ave_inner[[sn]] <- tibble(stratum = sn, AVE_inner = as.numeric(fit_full$AVE$AVE_inner), AVE_outer = as.numeric(fit_full$AVE$AVE_outer))

  cat(sprintf("\n[A] %-18s n=%2d (resp %2d)  [%.1f min]\n", sn, length(ids), sum(y == "resp"), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(perf[[sn]] %>% transmute(model, AUROC = round(AUROC_mean_repeats, 3), range = sprintf("%.2f-%.2f", AUROC_min, AUROC_max),
                                  DeLong95 = sprintf("%.2f [%.2f, %.2f]", AUROC_avg_score, DeLong_CI_L, DeLong_CI_R),
                                  null_mean = round(null_mean, 3), perm_p = round(perm_p, 3)) %>% as.data.frame(), row.names = FALSE)
}
perf_df <- bind_rows(perf)
ave_df <- bind_rows(ave_inner)

## ---------------------------------------------------------------------
## Table80: joint sparse-DIABLO vs no-FS block.plsda performance, side by side
## ---------------------------------------------------------------------
t60_path <- file.path(out_tab, "Table60_multiomics_nestedCV_performance.csv")
if (file.exists(t60_path)) {
  t60 <- read_csv(t60_path, show_col_types = FALSE)
  t60_annot <- t60 %>% mutate(model_type = ifelse(model == "DIABLO", "sparse_DIABLO", "single/early-integration (sparse pipeline)"))
  sparse_diablo <- t60 %>% filter(model == "DIABLO") %>% select(stratum, AUROC_sparse_DIABLO = AUROC_mean_repeats, perm_p_sparse_DIABLO = perm_p)
  noFS_annot <- perf_df %>% mutate(model_type = "block.plsda_noFS") %>%
    left_join(sparse_diablo, by = "stratum") %>%
    left_join(ave_df, by = "stratum") %>%
    mutate(delta_noFS_minus_sparse_DIABLO = AUROC_mean_repeats - AUROC_sparse_DIABLO)
  ## bind_rows unions columns automatically (NA where a column doesn't apply to that row's model)
  table80 <- bind_rows(t60_annot, noFS_annot) %>%
    relocate(stratum, n, n_resp, model, model_type, AUROC_mean_repeats, AUROC_sd_repeats, AUROC_min, AUROC_max, AUROC_avg_score,
             DeLong_CI_L, DeLong_CI_R, null_mean, null_q95, perm_p, n_perm)
  cat("\n[Table80] Sparse DIABLO (from Table60) vs no-FS block.plsda, side by side:\n")
  print(table80 %>% filter(model %in% c("DIABLO", "block.plsda_noFS")) %>%
          transmute(stratum, model, AUROC = round(AUROC_mean_repeats, 3), perm_p = round(perm_p, 3),
                    delta_vs_sparse = round(delta_noFS_minus_sparse_DIABLO, 3)) %>% as.data.frame(), row.names = FALSE)
} else {
  cat("\n[Table80] Table60 not found on disk -- reporting new no-FS numbers only, no sparse-vs-noFS comparison possible.\n")
  table80 <- perf_df %>% left_join(ave_df, by = "stratum") %>% mutate(model_type = "block.plsda_noFS")
}
write_csv(table80, file.path(out_tab, "Table80_multiomics_37genes_noFS_vs_sparse_performance.csv"))
write_csv(bind_rows(oof_all), file.path(out_tab, "Table80b_noFS_out_of_fold_scores.csv"))
write_csv(bind_rows(null_all), file.path(out_tab, "Table80c_noFS_permutation_null_AUROC.csv"))
write_csv(ave_df, file.path(out_tab, "Table80d_noFS_final_fit_AVE_inner.csv"))

cat("\n[descriptive] Final full-data block.plsda (no FS) between-block AVE_inner / AVE_outer per stratum:\n")
print(as.data.frame(ave_df), row.names = FALSE)

## ---------------------------------------------------------------------
## Figure 24: forest-plot AUROC comparison, sparse DIABLO vs no-FS block.plsda
## ---------------------------------------------------------------------
theme_frontiers <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(color = "black", size = 8.5),
        axis.title = element_text(color = "black", face = "bold"),
        legend.position = "bottom", legend.text = element_text(size = 8.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
lab_strata <- c(female = "Female (both drugs)", male = "Male (both drugs)", female_Adalimumab = "Female, adalimumab", female_Etanercept = "Female, etanercept",
                male_Adalimumab = "Male, adalimumab", male_Etanercept = "Male, etanercept")
fig_df <- table80 %>% filter(model %in% c("DIABLO", "block.plsda_noFS")) %>%
  mutate(stratum_lab = factor(lab_strata[stratum], levels = rev(lab_strata)),
         model = factor(ifelse(model == "DIABLO", "sparse DIABLO (block.splsda)", "no-FS (block.plsda)"),
                        levels = c("sparse DIABLO (block.splsda)", "no-FS (block.plsda)")))
p24 <- ggplot(fig_df, aes(x = AUROC_mean_repeats, y = stratum_lab, color = model)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = DeLong_CI_L, xmax = DeLong_CI_R), width = 0, position = position_dodge(width = 0.5)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("sparse DIABLO (block.splsda)" = "#2166AC", "no-FS (block.plsda)" = "#B2182B"), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Nested-CV AUROC (mean of repeats; bar = DeLong 95% CI)", y = NULL) + theme_frontiers
ggsave(file.path(out_fig, "Figure24_noFS_vs_sparse_DIABLO_AUROC.jpg"), p24, width = 18, height = 11, units = "cm", dpi = 600, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/25d_sessionInfo.txt"))
cat(sprintf("\nOutputs: %s/Table80*.csv, %s/Figure24_*.jpg, results/block_plsda37_noFS_*_final_fit.rds\n", out_tab, out_fig))
cat("=== Script 25d complete ===\n")
