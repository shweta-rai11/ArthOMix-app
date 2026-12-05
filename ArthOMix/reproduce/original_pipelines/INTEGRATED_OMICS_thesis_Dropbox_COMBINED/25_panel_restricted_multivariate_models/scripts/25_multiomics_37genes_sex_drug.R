#!/usr/bin/env Rscript
# Script 25: multi-omics response models on the 37 cross-omics genes
# (expression) + their linked CpGs (methylation), by sex and by drug.
#
# Question: do these genes/CpGs predict TNFi response, and do women and men
# (and adalimumab vs etanercept) differ in HOW they relate to response?
#
# Features are fixed in advance (not selected on this cohort):
#   expression block  -- PBMC logCPM of the 37 genes measured in both omics
#                        (CROSS_OMICS_39 minus ZBTB9 [not expressed] and
#                        H2AC15 [no gene-annotated CpG])
#   methylation block -- M-values of every autosomal CpG linked to those 37
#                        genes in script 24 (promoter, discovery-DMR, MR CpG),
#                        minus Zhou et al. 2017 M_general-masked probes
# All samples are pre-treatment; response = EULAR good/moderate vs no at 6 mo.
#
# A. Prediction, per stratum (female, male, and the 4 sex x drug cells):
#    - DIABLO (mixOmics block.splsda; Singh et al. 2019), ncomp = 1, design
#      0.1 (prediction-oriented, per mixOmics guidance), keepX tuned in an
#      INNER stratified CV (3-fold x 2) over expression {5,10,20} x
#      methylation {10,25,50}.
#    - Single/early-integration comparators: elastic net (glmnet, alpha 0.5,
#      lambda by inner CV) on expression only, methylation only, and the two
#      blocks concatenated.
#    - OUTER stratified 5-fold CV x N_REPEAT (default 10). Inside every outer
#      training fold: methylation NA imputation (train means) and covariate
#      adjustment (features residualised on age + cellPC1 + cellPC2, plus
#      drug in drug-pooled strata; coefficients from training patients only,
#      applied to test patients). Nothing from a test patient touches the fit.
#    - AUROC per repeat; DeLong CI on the repeat-averaged out-of-fold score;
#      permutation p from N_PERM_CV (default 200) label permutations of the
#      WHOLE pipeline (tuning included; shuffled within drug in pooled strata).
#    - Feature stability: how often each feature is selected by DIABLO across
#      the N_REPEAT x 5 outer fits; final full-data DIABLO fit for loadings.
# B. Transfer between groups (does a response model learned in one sex / drug
#    work in the other?): female<->male, and within each sex adalimumab<->
#    etanercept, and within each drug female<->male. AUROC + DeLong CI.
# C. Formal per-feature sex x drug x response test (n = 79 pooled):
#      feature ~ 0 + group(sex.drug.responder) + age + cellPC1 + cellPC2
#    contrasts: response effect in each of the 4 cells; sex x response within
#    each drug; drug x response within each sex; sex x drug x response.
#    Blocks: 37 genes (expression), linked CpGs, 37 gene-level methylation
#    scores. BH within block, plus label-permutation Westfall-Young minP FWER
#    (N_PERM_FEAT, default 1000; responder shuffled within sex x drug).
#
# Cell PCs are the label-blind EpiDISH cent12CT lineage PCs from script 24.
# Male strata are small (23; 10 adalimumab, 13 etanercept): wide CIs are
# expected and are reported as such.

suppressMessages({
  library(mixOmics)
  library(glmnet)
  library(limma)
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
set.seed(25)
base_dir <- "analyses/14_multiomics_37genes_sex_drug"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
t13 <- "analyses/13_cross_omics_39_response/results/tables"

N_REPEAT <- as.integer(Sys.getenv("N_REPEAT", "10"))
N_PERM_CV <- as.integer(Sys.getenv("N_PERM_CV", "200"))
N_PERM_FEAT <- as.integer(Sys.getenv("N_PERM_FEAT", "1000"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
K_OUTER <- 5; K_INNER <- 3; INNER_REPEAT <- 2
GRID <- expand.grid(kE = c(5, 10, 20), kM = c(10, 25, 50))
MODELS <- c("DIABLO", "EN_expression", "EN_methylation", "EN_concatenated")

cat("\n===== Script 25: multi-omics models, 37 genes + linked CpGs, by sex and drug =====\n")
cat(sprintf("[settings] outer %d-fold x %d repeats; inner %d-fold x %d; CV permutations %d; feature permutations %d; cores %d\n",
            K_OUTER, N_REPEAT, K_INNER, INNER_REPEAT, N_PERM_CV, N_PERM_FEAT, N_CORES))

## ---------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------
g39 <- read_csv("CROSS_OMICS_39_BIOMARKERS.csv", show_col_types = FALSE) %>% mutate(MHC = as.logical(toupper(as.character(MHC))))
genes37 <- setdiff(g39$gene, c("ZBTB9", "H2AC15"))
stopifnot(length(genes37) == 37)
matching <- readRDS("data/processed/patient_matching_master.rds")
logcpm <- readRDS("data/processed/rnaseq_qc_PBMC.rds")$logcpm
cf12 <- read_csv(file.path(t13, "Table51a_epidish_cent12CT_fractions.csv"), show_col_types = FALSE)
links <- read_csv(file.path(t13, "Table51c_linked_cpgs_per_gene.csv"), show_col_types = FALSE)
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")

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
cat(sprintf("[data] n=%d patients; expression block %d genes; methylation block %d CpGs (%d masked probes dropped)\n",
            length(ids_all), nrow(E), nrow(M), n_distinct(links$CpG[links$gene %in% genes37 & links$zhou_M_general])))
print(meta %>% count(sex, drug, responder) %>% pivot_wider(names_from = responder, values_from = n) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Fold machinery (all statistics learned from training patients only)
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
fit_diablo <- function(X, y, kE, kM) suppressMessages(suppressWarnings(
  block.splsda(X, y, ncomp = 1, keepX = list(expression = min(kE, ncol(X$expression)), methylation = min(kM, ncol(X$methylation))), design = DESIGN)))
score_diablo <- function(fit, Xn) suppressMessages(suppressWarnings(predict(fit, newdata = Xn)))$AveragedPredict[, "resp", 1]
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
sub_blocks <- function(X, rows) lapply(X, function(x) x[rows, , drop = FALSE])

inner_tune <- function(X, y) {
  k <- max(2, min(K_INNER, min(table(y))))
  auc <- matrix(NA_real_, INNER_REPEAT, nrow(GRID))
  for (r in seq_len(INNER_REPEAT)) {
    f <- strat_folds(y, k); oof <- matrix(NA_real_, length(y), nrow(GRID))
    for (j in seq_len(k)) {
      tr <- f != j
      if (n_distinct(y[tr]) < 2) next
      for (g in seq_len(nrow(GRID))) {
        oof[!tr, g] <- tryCatch(score_diablo(fit_diablo(sub_blocks(X, tr), droplevels(y[tr]), GRID$kE[g], GRID$kM[g]), sub_blocks(X, !tr)),
                                error = function(e) NA_real_)
      }
    }
    auc[r, ] <- apply(oof, 2, function(s) auc_fast(y, s))
  }
  m <- colMeans(auc, na.rm = TRUE)
  if (all(is.na(m))) return(list(kE = 10, kM = 25))
  best <- order(-m, GRID$kE + GRID$kM)[1]
  list(kE = GRID$kE[best], kM = GRID$kM[best])
}
fit_en <- function(x, y) {
  k <- max(3, min(5, min(table(y))))
  suppressWarnings(cv.glmnet(x, y, family = "binomial", alpha = 0.5, foldid = strat_folds(y, k), type.measure = "deviance"))
}
score_en <- function(fit, x) as.numeric(predict(fit, newx = x, s = "lambda.min", type = "link"))

## One outer CV repeat -> out-of-fold scores for the 4 models (+ DIABLO selections)
cv_repeat <- function(ids, y, form, seed, record = FALSE) {
  set.seed(seed)
  k <- min(K_OUTER, min(table(y)))
  f <- strat_folds(y, k)
  sc <- matrix(NA_real_, length(ids), length(MODELS), dimnames = list(ids, MODELS))
  sel <- list()
  for (j in seq_len(k)) {
    tr <- ids[f != j]; te <- ids[f == j]; ytr <- y[f != j]
    P <- prep_fold(tr, te, form)
    tun <- inner_tune(P$tr, ytr)
    fit <- tryCatch(fit_diablo(P$tr, ytr, tun$kE, tun$kM), error = function(e) NULL)
    if (!is.null(fit)) {
      sc[te, "DIABLO"] <- score_diablo(fit, P$te)
      if (record) {
        sv <- selectVar(fit, comp = 1)
        sel[[j]] <- bind_rows(lapply(c("expression", "methylation"), function(b)
          tibble(block = b, feature = rownames(sv[[b]]$value), loading = sv[[b]]$value$value.var))) %>%
          mutate(fold = j, kE = tun$kE, kM = tun$kM)
      }
    }
    xs <- list(EN_expression = "expression", EN_methylation = "methylation", EN_concatenated = c("expression", "methylation"))
    for (mname in names(xs)) {
      xtr <- do.call(cbind, P$tr[xs[[mname]]]); xte <- do.call(cbind, P$te[xs[[mname]]])
      sc[te, mname] <- tryCatch(score_en(fit_en(xtr, ytr), xte), error = function(e) NA_real_)
    }
  }
  list(scores = sc, sel = bind_rows(sel))
}
perm_within <- function(y, strata_fac) {
  y <- as.character(y)
  for (g in split(seq_along(y), strata_fac)) y[g] <- if (length(g) > 1) sample(y[g]) else y[g]
  factor(y, levels = c("non", "resp"))
}

## ---------------------------------------------------------------------
## A. Nested-CV prediction per stratum + whole-pipeline permutation null
## ---------------------------------------------------------------------
strata <- list(
  female = list(sex = "female", drug = NULL), male = list(sex = "male", drug = NULL),
  female_Adalimumab = list(sex = "female", drug = "Adalimumab"), female_Etanercept = list(sex = "female", drug = "Etanercept"),
  male_Adalimumab = list(sex = "male", drug = "Adalimumab"), male_Etanercept = list(sex = "male", drug = "Etanercept"))
stratum_ids <- function(s) meta$patient_id[meta$sex == s$sex & (if (is.null(s$drug)) TRUE else meta$drug == s$drug)]

perf <- list(); stab <- list(); oof_all <- list(); null_all <- list()
for (sn in names(strata)) {
  s <- strata[[sn]]; ids <- stratum_ids(s); y <- meta$responder[match(ids, meta$patient_id)]
  form <- if (is.null(s$drug)) FORM_POOLED else FORM_DRUG
  drug_fac <- meta$drug[match(ids, meta$patient_id)]
  t0 <- Sys.time()
  reps <- mclapply(seq_len(N_REPEAT), function(r) cv_repeat(ids, y, form, 25000 + r, record = TRUE), mc.cores = N_CORES, mc.set.seed = FALSE)
  auc_rep <- t(sapply(reps, function(z) apply(z$scores, 2, function(v) auc_fast(y, v))))
  nulls <- mclapply(seq_len(N_PERM_CV), function(b) {
    set.seed(250000 + b); yp <- perm_within(y, drug_fac)
    z <- cv_repeat(ids, yp, form, 260000 + b)
    apply(z$scores, 2, function(v) auc_fast(yp, v))
  }, mc.cores = N_CORES, mc.set.seed = FALSE)
  nullm <- do.call(rbind, nulls)
  avg_score <- Reduce(`+`, lapply(reps, function(z) z$scores)) / N_REPEAT
  perf[[sn]] <- bind_rows(lapply(MODELS, function(mn) {
    ro <- tryCatch(roc(y, avg_score[, mn], levels = c("non", "resp"), direction = "<", quiet = TRUE), error = function(e) NULL)
    ci <- if (is.null(ro)) c(NA, NA, NA) else as.numeric(ci.auc(ro, method = "delong"))
    obs <- mean(auc_rep[, mn], na.rm = TRUE)
    tibble(stratum = sn, n = length(ids), n_resp = sum(y == "resp"), model = mn,
           AUROC_mean_repeats = obs, AUROC_sd_repeats = sd(auc_rep[, mn], na.rm = TRUE),
           AUROC_min = min(auc_rep[, mn], na.rm = TRUE), AUROC_max = max(auc_rep[, mn], na.rm = TRUE),
           AUROC_avg_score = ci[2], DeLong_CI_L = ci[1], DeLong_CI_R = ci[3],
           null_mean = mean(nullm[, mn], na.rm = TRUE), null_q95 = unname(quantile(nullm[, mn], 0.95, na.rm = TRUE)),
           perm_p = (1 + sum(nullm[, mn] >= obs, na.rm = TRUE)) / (1 + sum(!is.na(nullm[, mn]))), n_perm = sum(!is.na(nullm[, mn])))
  }))
  ## DIABLO vs single-omics, paired over repeats
  perf[[sn]] <- perf[[sn]] %>% mutate(
    delta_vs_DIABLO = AUROC_mean_repeats - AUROC_mean_repeats[model == "DIABLO"],
    frac_repeats_DIABLO_better = sapply(model, function(mn) mean(auc_rep[, "DIABLO"] > auc_rep[, mn], na.rm = TRUE)))
  sel <- bind_rows(lapply(seq_along(reps), function(r) reps[[r]]$sel %>% mutate(rep = r)))
  n_fits <- sel %>% distinct(rep, fold) %>% nrow()
  stab[[sn]] <- sel %>% group_by(block, feature) %>%
    summarise(sel_freq = n() / n_fits, mean_loading = mean(loading), sign_consistency = abs(mean(sign(loading))), .groups = "drop") %>%
    mutate(stratum = sn, modal_kE = as.numeric(names(which.max(table(sel$kE)))), modal_kM = as.numeric(names(which.max(table(sel$kM)))))
  oof_all[[sn]] <- tibble(patient_id = ids, stratum = sn, responder = y) %>% bind_cols(as_tibble(avg_score))
  null_all[[sn]] <- as_tibble(nullm) %>% mutate(stratum = sn)
  cat(sprintf("\n[A] %-18s n=%2d (resp %2d)  [%.1f min]\n", sn, length(ids), sum(y == "resp"), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(perf[[sn]] %>% transmute(model, AUROC = round(AUROC_mean_repeats, 3), range = sprintf("%.2f-%.2f", AUROC_min, AUROC_max),
                                  DeLong95 = sprintf("%.2f [%.2f, %.2f]", AUROC_avg_score, DeLong_CI_L, DeLong_CI_R),
                                  null_mean = round(null_mean, 3), perm_p = round(perm_p, 3)) %>% as.data.frame(), row.names = FALSE)
}
perf_df <- bind_rows(perf)
stab_df <- bind_rows(stab) %>%
  left_join(cpg_label, by = c("feature" = "CpG")) %>%
  mutate(gene = ifelse(block == "expression", feature, genes)) %>% select(-genes) %>%
  arrange(stratum, block, desc(sel_freq))
write_csv(perf_df, file.path(out_tab, "Table60_multiomics_nestedCV_performance.csv"))
write_csv(stab_df, file.path(out_tab, "Table61_DIABLO_feature_selection_stability.csv"))
write_csv(bind_rows(oof_all), file.path(out_tab, "Table60b_out_of_fold_scores.csv"))
write_csv(bind_rows(null_all), file.path(out_tab, "Table60c_permutation_null_AUROC.csv"))

## Final full-data DIABLO fit per stratum (descriptive loadings; keepX tuned by inner CV on all patients of the stratum)
final_load <- bind_rows(lapply(names(strata), function(sn) {
  s <- strata[[sn]]; ids <- stratum_ids(s); y <- meta$responder[match(ids, meta$patient_id)]
  set.seed(2599)
  P <- prep_fold(ids, ids[1], if (is.null(s$drug)) FORM_POOLED else FORM_DRUG)
  tun <- inner_tune(P$tr, y)
  fit <- fit_diablo(P$tr, y, tun$kE, tun$kM)
  saveRDS(fit, file.path(base_dir, "results", sprintf("diablo37_%s_final_fit.rds", sn)))
  sv <- selectVar(fit, comp = 1)
  ## direction: correlation of each selected feature with responder (resp = 1) on the adjusted data
  yy <- as.integer(y == "resp")
  bind_rows(lapply(c("expression", "methylation"), function(b) {
    f <- rownames(sv[[b]]$value)
    tibble(stratum = sn, block = b, feature = f, loading = sv[[b]]$value$value.var,
           cor_with_response = as.numeric(cor(P$tr[[b]][, f, drop = FALSE], yy)),
           higher_in = ifelse(as.numeric(cor(P$tr[[b]][, f, drop = FALSE], yy)) > 0, "responders", "non-responders"),
           kE = tun$kE, kM = tun$kM)
  }))
})) %>% left_join(cpg_label, by = c("feature" = "CpG")) %>% mutate(gene = ifelse(block == "expression", feature, genes)) %>% select(-genes)
write_csv(final_load, file.path(out_tab, "Table62_DIABLO_final_fit_loadings.csv"))

## Female vs male (and drug) overlap of stable features (selected in >= 50% of outer fits)
stable <- stab_df %>% filter(sel_freq >= 0.5)
jac <- function(a, b) if (length(union(a, b)) == 0) NA_real_ else length(intersect(a, b)) / length(union(a, b))
pairs <- list(c("female", "male"), c("female_Adalimumab", "male_Adalimumab"), c("female_Etanercept", "male_Etanercept"),
              c("female_Adalimumab", "female_Etanercept"), c("male_Adalimumab", "male_Etanercept"))
overlap_df <- bind_rows(lapply(pairs, function(p) bind_rows(lapply(c("expression", "methylation"), function(b) {
  a <- stable$feature[stable$stratum == p[1] & stable$block == b]; bb <- stable$feature[stable$stratum == p[2] & stable$block == b]
  sa <- stable %>% filter(stratum == p[1], block == b, feature %in% intersect(a, bb)) %>% select(feature, la = mean_loading)
  sb <- stable %>% filter(stratum == p[2], block == b, feature %in% intersect(a, bb)) %>% select(feature, lb = mean_loading)
  sh <- inner_join(sa, sb, by = "feature")
  tibble(A = p[1], B = p[2], block = b, n_stable_A = length(a), n_stable_B = length(bb), n_shared = length(intersect(a, bb)),
         jaccard = jac(a, bb), shared_same_sign = sum(sign(sh$la) == sign(sh$lb)), shared_features = paste(intersect(a, bb), collapse = ";"))
}))))
write_csv(overlap_df, file.path(out_tab, "Table61b_stable_feature_overlap_sex_drug.csv"))
cat("\n[A] Stable DIABLO features (selected in >=50% of outer fits) and their overlap:\n")
print(overlap_df %>% select(-shared_features) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## B. Transfer: train in one group, test in another
## ---------------------------------------------------------------------
transfer_pairs <- list(
  c("female", "male"), c("male", "female"),
  c("female_Adalimumab", "female_Etanercept"), c("female_Etanercept", "female_Adalimumab"),
  c("male_Adalimumab", "male_Etanercept"), c("male_Etanercept", "male_Adalimumab"),
  c("female_Adalimumab", "male_Adalimumab"), c("male_Adalimumab", "female_Adalimumab"),
  c("female_Etanercept", "male_Etanercept"), c("male_Etanercept", "female_Etanercept"))
transfer_df <- bind_rows(mclapply(transfer_pairs, function(p) {
  set.seed(2577)
  sa <- strata[[p[1]]]; sb <- strata[[p[2]]]
  tr <- stratum_ids(sa); te <- stratum_ids(sb)
  ytr <- meta$responder[match(tr, meta$patient_id)]; yte <- meta$responder[match(te, meta$patient_id)]
  form <- if (is.null(sa$drug)) FORM_POOLED else FORM_DRUG
  P <- prep_fold(tr, te, form)
  tun <- inner_tune(P$tr, ytr)
  s_d <- score_diablo(fit_diablo(P$tr, ytr, tun$kE, tun$kM), P$te)
  x_tr <- cbind(P$tr$expression, P$tr$methylation); x_te <- cbind(P$te$expression, P$te$methylation)
  s_e <- score_en(fit_en(x_tr, ytr), x_te)
  bind_rows(lapply(list(DIABLO = s_d, EN_concatenated = s_e), function(sc) {
    ro <- roc(yte, sc, levels = c("non", "resp"), direction = "<", quiet = TRUE); ci <- as.numeric(ci.auc(ro, method = "delong"))
    tibble(AUROC = ci[2], CI_L = ci[1], CI_R = ci[3],
           p_vs_chance = if (length(unique(sc)) > 1) wilcox.test(sc[yte == "resp"], sc[yte == "non"], exact = FALSE)$p.value else NA_real_)
  })) %>% mutate(model = c("DIABLO", "EN_concatenated"), train = p[1], test = p[2], n_train = length(tr), n_test = length(te), .before = 1)
}, mc.cores = N_CORES, mc.set.seed = FALSE))
write_csv(transfer_df, file.path(out_tab, "Table63_transfer_between_sex_and_drug.csv"))
cat("\n[B] Transfer (train -> test):\n")
print(transfer_df %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## C. Formal per-feature sex x drug x response model (pooled n = 79)
## ---------------------------------------------------------------------
impute_rows <- function(X) {
  na <- which(is.na(X), arr.ind = TRUE)
  if (nrow(na) > 0) X[na] <- rowMeans(X, na.rm = TRUE)[na[, 1]]
  X[rowSums(is.na(X)) == 0, , drop = FALSE]
}
autosomal <- cpg_anno %>% distinct(CpG, Chromosome) %>% filter(!Chromosome %in% c("chrX", "chrY"), CpG %in% rownames(meth_all)) %>% pull(CpG)
## gene-level methylation score (script 24 core CpGs: DMR, else promoter, else MR; masked probes removed)
core <- links %>% filter(gene %in% genes37, !zhou_M_general) %>% group_by(gene) %>%
  summarise(cpgs = list(if (any(grepl("^DMR", link))) unique(CpG[grepl("^DMR", link)])
                        else if (any(link == "promoter")) unique(CpG[link == "promoter"]) else unique(CpG[link == "MR_cpg"])), .groups = "drop")
Mi <- impute_rows(M)
S37 <- t(sapply(setNames(core$cpgs, core$gene), function(cp) colMeans(Mi[intersect(cp, rownames(Mi)), , drop = FALSE])))
prom <- cpg_anno %>% filter(Region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"), CpG %in% autosomal, !is.na(Gene), !Gene %in% genes37) %>% distinct(CpG, Gene)
set.seed(2588)
bg_prom_genes <- sample(unique(prom$Gene), 3000)
prom <- prom %>% filter(Gene %in% bg_prom_genes)
prom_M <- impute_rows(meth_all[unique(prom$CpG), ]); prom <- prom %>% filter(CpG %in% rownames(prom_M))
S_bg <- rowsum(prom_M[prom$CpG, ], prom$Gene); S_bg <- S_bg / as.vector(table(prom$Gene)[rownames(S_bg)])
bg_cpg <- sample(setdiff(autosomal, rownames(Mi)), 20000)
blocks <- list(
  expression = list(Y = rbind(E, logcpm[sample(setdiff(rownames(logcpm), ens37), 3000), ids_all]), feats = genes37),
  CpG = list(Y = rbind(Mi, impute_rows(meth_all[bg_cpg, ])), feats = rownames(Mi)),
  gene_score = list(Y = rbind(S37, S_bg[, ids_all]), feats = rownames(S37)))
rm(meth_all, prom_M); invisible(gc())

contrast_defs <- c(
  resp_F_ADA = "female.Adalimumab.resp - female.Adalimumab.non",
  resp_F_ETA = "female.Etanercept.resp - female.Etanercept.non",
  resp_M_ADA = "male.Adalimumab.resp - male.Adalimumab.non",
  resp_M_ETA = "male.Etanercept.resp - male.Etanercept.non",
  sex_x_resp_ADA = "(male.Adalimumab.resp - male.Adalimumab.non) - (female.Adalimumab.resp - female.Adalimumab.non)",
  sex_x_resp_ETA = "(male.Etanercept.resp - male.Etanercept.non) - (female.Etanercept.resp - female.Etanercept.non)",
  drug_x_resp_F = "(female.Etanercept.resp - female.Etanercept.non) - (female.Adalimumab.resp - female.Adalimumab.non)",
  drug_x_resp_M = "(male.Etanercept.resp - male.Etanercept.non) - (male.Adalimumab.resp - male.Adalimumab.non)",
  sex_x_drug_x_resp = "((male.Etanercept.resp - male.Etanercept.non) - (female.Etanercept.resp - female.Etanercept.non)) - ((male.Adalimumab.resp - male.Adalimumab.non) - (female.Adalimumab.resp - female.Adalimumab.non))")
design_for <- function(resp) {
  d <- meta; d$grp <- factor(paste(d$sex, d$drug, resp, sep = "."))
  X <- model.matrix(~ 0 + grp + age + cellPC1 + cellPC2, d); colnames(X) <- sub("^grp", "", colnames(X))
  X
}
X0 <- design_for(meta$responder)
CM <- do.call(makeContrasts, c(as.list(contrast_defs), list(levels = X0)))
fit_contrasts <- function(Y, X) eBayes(contrasts.fit(lmFit(Y, X), CM))

feat_res <- list(); null_min <- list()
for (b in names(blocks)) {
  B <- blocks[[b]]
  fit <- fit_contrasts(B$Y, X0)
  feat_res[[b]] <- bind_rows(lapply(names(contrast_defs), function(cn) {
    tt <- topTable(fit, coef = cn, number = Inf, sort.by = "none", confint = TRUE)[B$feats, ]
    tibble(block = b, feature = B$feats, contrast = cn, effect = tt$logFC, CI.L = tt$CI.L, CI.R = tt$CI.R, p = tt$P.Value)
  }))
  null_min[[b]] <- do.call(rbind, mclapply(seq_len(N_PERM_FEAT), function(k) {
    set.seed(270000 + k)
    rp <- perm_within(meta$responder, interaction(meta$sex, meta$drug, drop = TRUE))
    apply(fit_contrasts(B$Y, design_for(rp))$p.value[B$feats, names(contrast_defs), drop = FALSE], 2, min)
  }, mc.cores = N_CORES, mc.set.seed = FALSE))
}
feat_df <- bind_rows(feat_res) %>% group_by(block, contrast) %>%
  mutate(fdr_block = p.adjust(p, "BH"),
         fwer_minP = vapply(p, function(x) (1 + sum(null_min[[first(block)]][, first(contrast)] <= x)) / (1 + N_PERM_FEAT), numeric(1))) %>%
  ungroup() %>% left_join(cpg_label, by = c("feature" = "CpG")) %>%
  mutate(gene = ifelse(block == "CpG", genes, feature)) %>% select(-genes) %>% relocate(block, feature, gene, link)
write_csv(feat_df, file.path(out_tab, "Table64_feature_sex_drug_response_contrasts.csv"))
feat_sig <- feat_df %>% filter(fwer_minP < 0.1 | fdr_block < 0.1) %>% arrange(fwer_minP, p)
write_csv(feat_sig, file.path(out_tab, "Table64b_significant_feature_contrasts.csv"))
feat_count <- feat_df %>% group_by(block, contrast) %>%
  summarise(n_features = n(), n_p05 = sum(p < 0.05), expected_p05 = 0.05 * n(), n_fdr10 = sum(fdr_block < 0.1), n_fwer05 = sum(fwer_minP < 0.05),
            n_fwer10 = sum(fwer_minP < 0.1), .groups = "drop")
write_csv(feat_count, file.path(out_tab, "Table64c_feature_contrast_counts.csv"))
cat("\n[C] Per-feature contrast counts (p<0.05 vs expected; BH FDR<0.1; permutation FWER):\n")
print(feat_count %>% as.data.frame(), row.names = FALSE)
cat("\n[C] Features with FWER<0.1 or FDR<0.1:\n")
print(feat_sig %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% select(block, feature, gene, contrast, effect, CI.L, CI.R, p, fdr_block, fwer_minP) %>%
        as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Figures (Frontiers grayscale spec)
## ---------------------------------------------------------------------
theme_frontiers <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(color = "black", size = 8.5),
        axis.title = element_text(color = "black", face = "bold"),
        strip.background = element_rect(fill = "grey85", color = "black"),
        strip.text = element_text(color = "black", face = "bold", size = 9),
        legend.position = "bottom", legend.text = element_text(size = 8.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
lab_strata <- c(female = "Female (both drugs)", male = "Male (both drugs)", female_Adalimumab = "Female, adalimumab", female_Etanercept = "Female, etanercept",
                male_Adalimumab = "Male, adalimumab", male_Etanercept = "Male, etanercept")
pd <- perf_df %>% mutate(stratum = factor(lab_strata[stratum], levels = rev(lab_strata)), model = factor(model, levels = MODELS),
                         lab = sprintf("n=%d, perm p=%.2f", n, perm_p))
p18a <- ggplot(pd, aes(AUROC_mean_repeats, stratum)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = DeLong_CI_L, xmax = DeLong_CI_R), width = 0, orientation = "y", color = "grey50") +
  geom_point(aes(shape = perm_p < 0.05), size = 2.2, fill = "grey20") +
  geom_text(aes(label = lab), x = 1.02, hjust = 0, size = 2.3) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 23), labels = c(`FALSE` = "perm p >= 0.05", `TRUE` = "perm p < 0.05"), name = NULL) +
  scale_x_continuous(limits = c(0, 1.45), breaks = seq(0, 1, 0.25)) +
  facet_wrap(~ model, ncol = 2) +
  labs(x = "Nested-CV AUROC (mean of repeats; bar = DeLong 95% CI)", y = NULL) + theme_frontiers
ggsave(file.path(out_fig, "Figure18a_multiomics_nestedCV_AUROC.jpg"), p18a, width = 18, height = 12, units = "cm", dpi = 600, bg = "white")

td <- transfer_df %>% mutate(pair = factor(paste(lab_strata[train], "->", lab_strata[test]), levels = rev(unique(paste(lab_strata[train], "->", lab_strata[test])))))
p18b <- ggplot(td, aes(AUROC, pair)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = CI_L, xmax = CI_R), width = 0, orientation = "y", color = "grey50") +
  geom_point(shape = 21, fill = "grey30", size = 2) + facet_wrap(~ model) + xlim(0, 1) +
  labs(x = "AUROC in the test group (DeLong 95% CI)", y = "Train -> test") + theme_frontiers + theme(axis.text.y = element_text(size = 7))
ggsave(file.path(out_fig, "Figure18b_transfer_between_sex_and_drug.jpg"), p18b, width = 18, height = 11, units = "cm", dpi = 600, bg = "white")

top_feats <- feat_df %>% filter(!contrast %in% c("sex_x_drug_x_resp")) %>% group_by(block, feature) %>% summarise(minp = min(p), .groups = "drop") %>%
  group_by(block) %>% slice_min(minp, n = 12, with_ties = FALSE) %>% ungroup()
hd <- feat_df %>% semi_join(top_feats, by = c("block", "feature")) %>%
  mutate(label = ifelse(block == "CpG", paste0(feature, " (", gene, ")"), paste0(gene, if_else(block == "gene_score", " [meth score]", " [expr]"))),
         signed = pmax(pmin(sign(effect) * -log10(p), 4), -4),
         star = case_when(fwer_minP < 0.05 ~ "#", fdr_block < 0.1 ~ "+", p < 0.05 ~ "*", TRUE ~ ""),
         contrast = factor(contrast, levels = names(contrast_defs)))
p18c <- ggplot(hd, aes(contrast, label, fill = signed)) +
  geom_tile(color = "white") + geom_text(aes(label = star), size = 2.5) +
  scale_fill_gradient2(low = "grey10", mid = "white", high = "grey10", midpoint = 0, limits = c(-4, 4), name = "sign x -log10 p") +
  facet_grid(block ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, caption = "* p<0.05   + BH FDR<0.1 (within block)   # permutation FWER<0.05. Dark = strong; direction in Table64.") +
  theme_frontiers + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7), axis.text.y = element_text(size = 6.5), plot.caption = element_text(size = 7))
ggsave(file.path(out_fig, "Figure18c_feature_sex_drug_response_heatmap.jpg"), p18c, width = 18, height = 22, units = "cm", dpi = 600, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/25_sessionInfo.txt"))
cat(sprintf("\nOutputs: %s/Table60-64*.csv, %s/Figure18{a,b,c}_*.jpg, results/diablo37_*_final_fit.rds\n", out_tab, out_fig))
cat("=== Script 25 complete ===\n")
