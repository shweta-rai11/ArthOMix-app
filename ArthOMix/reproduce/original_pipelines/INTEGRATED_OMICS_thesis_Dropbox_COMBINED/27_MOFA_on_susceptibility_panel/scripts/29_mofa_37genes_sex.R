#!/usr/bin/env Rscript
# Script 29: MOFA+ (Argelaguet et al. 2018/2020) on the 37 cross-omics genes
# (expression) + their 971 linked CpGs (methylation) -- the same fixed panel
# used by analysis 14 (DIABLO, supervised) and analysis 15 (SNF,
# unsupervised, sex-stratified). MOFA+ is the third integration method this
# chapter wants: unsupervised latent-factor factorization, response never
# shown to the model, tested against factors only after training.
#
# This has never been run on this candidate panel before. MOFA+ WAS run
# earlier in this project's history but only on the full genome-wide feature
# space (all QC-passing genes/promoter-methylation features, not this
# 37-gene panel) -- see the recovered scripts this one reuses conventions
# from: 23_mofa_rebuild.R (basilisk-segfault workaround: reticulate points
# at a system python with mofapy2 importable, then run_mofa(...,
# use_basilisk = FALSE)), 23b_mofa_extract_correlations.R (the plain-matrix
# return shape of correlate_factors_with_covariates -- not used as the
# primary test here, but the pitfall it documents, an assumed $coeff field,
# is avoided by not using that function for the main association test) and
# 11_mofa_panel_response_analysis.R (candidate-panel per-sex MOFA fit +
# per-factor covariate-adjusted logistic regression of response on the
# factor score, FDR across factors -- the template for the association test
# below, extended here with a label-permutation null).
#
# Unlike DIABLO/SNF, no covariate residualisation is applied before fitting
# MOFA: MOFA is unsupervised and factorises the raw expression/methylation
# panel (same convention as both recovered MOFA scripts); covariates
# (drug, age, cellPC1, cellPC2, sex where relevant) enter only in the
# post-hoc factor <-> response association test, exactly as in the DIABLO/
# SNF association tests. Missing methylation values (271/971 CpGs have >=1
# NA across the 79 patients, 888/76,709 cells total, 1.2%) are left as NA
# and handled by MOFA's own generative model (its standard missing-data
# handling), not imputed -- again matching both recovered scripts, neither
# of which imputes before create_mofa().
#
# Three models, fixed before any result was seen:
#   A. sex-pooled, MOFA2 native multi-group mode: all 79 patients in one
#      model, groups = sex. MOFA2 turns on ARD-across-groups automatically
#      in this mode (get_default_model_options() -> ard_factors = TRUE only
#      when >1 group), which is what lets a factor be shared or
#      group-specific and lets variance-explained be reported per group.
#      This is the literal ask: not just everyone pooled with no group
#      structure, but sex declared as MOFA2's own grouping variable.
#   B. sex-pooled, single implicit group (no groups argument) -- the
#      contrast case: same 79 patients, same panel, but MOFA has no
#      knowledge that sex defines two groups. Shows what the multi-group
#      declaration in A specifically buys (or doesn't).
#   C. sex-stratified: two fully separate fits (female n=56, male n=23),
#      matching analysis 14/15's sex-stratified designs for direct
#      comparability.
# num_factors = 10 for every model: the smallest stratum is male (n=23,
# also the smallest group in model A), so 10 is comfortably below the
# n-1=22 ceiling and matches the factor budget order of magnitude used by
# the earlier candidate-panel MOFA run (NFACTORS=5) and the full-feature
# rebuild (up to 15, n=79); drop_factor_threshold is left at its MOFA2
# default (-1, disabled) so all 10 are retained and the ARD prior on
# weights is left to shrink uninformative factors/features rather than an
# extra manual pre-filter. convergence_mode = "slow" throughout (feasible
# here: ~1,000 combined features, far below the genome-wide rebuild).
#
# Response association (post-hoc only): per factor, per model,
#   logistic regression of responder (non/resp) on the factor score,
#   adjusted for drug + age + cellPC1 + cellPC2 (+ sex, for the pooled
#   models A/B). BH-FDR across the model's factors, PLUS a permutation p:
#   the response label is shuffled WITHIN sex x drug strata (A/B) or within
#   drug strata (C, sex fixed), the already-trained MOFA factors are left
#   untouched (they are unsupervised -- this is a valid label permutation
#   of the downstream test only, not a full model retrain), and the same
#   logistic regression is refit 1000x: p = (1+sum(|perm coef|>=|obs
#   coef|))/(1+1000). This guards against the same inflated-parametric-p
#   risk this project's methylation work has hit before (see scripts 25/26).

suppressMessages({
  library(reticulate)
  library(MOFA2)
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
set.seed(29)
base_dir <- "analyses/17_mofa_37genes_sex"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)
t13 <- "analyses/13_cross_omics_39_response/results/tables"

N_PERM <- as.integer(Sys.getenv("N_PERM", "1000"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
NUM_FACTORS <- 10
MOFA_SEED <- 42

cat("\n===== Script 29: MOFA+ on 37 genes + linked CpGs, sex-pooled (multi-group + single-group) and sex-stratified =====\n")
cat(sprintf("[settings] num_factors=%d, convergence_mode=slow, response permutations=%d, cores=%d\n", NUM_FACTORS, N_PERM, N_CORES))

## ---------------------------------------------------------------------
## Python backend for MOFA2 (basilisk segfaults on this host -- documented
## in the recovered script 23's header; try the default python3 on PATH
## first, since it already has mofapy2 importable, fall back to the
## anaconda python, and only then to use_basilisk=TRUE).
## ---------------------------------------------------------------------
py_default <- Sys.which("python3")
py_ok <- tryCatch({
  reticulate::use_python(py_default, required = TRUE)
  reticulate::py_run_string("import mofapy2")
  TRUE
}, error = function(e) { cat("[python] default python3 failed (", conditionMessage(e), "), falling back to anaconda\n"); FALSE })
if (!py_ok) {
  py_ok <- tryCatch({
    reticulate::use_python("/opt/anaconda3/bin/python3", required = TRUE)
    reticulate::py_run_string("import mofapy2")
    TRUE
  }, error = function(e) { cat("[python] anaconda python3 also failed (", conditionMessage(e), ")\n"); FALSE })
}
USE_BASILISK <- !py_ok
cat(sprintf("[python] using %s ; use_basilisk fallback = %s\n",
            if (py_ok) reticulate::py_config()$python else "basilisk-managed conda env", USE_BASILISK))

## ---------------------------------------------------------------------
## Data (identical construction to script 25 / script 26)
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
cat(sprintf("[data] n=%d patients; expression block %d genes; methylation block %d CpGs (%d NA cells, %.2f%%)\n",
            length(ids_all), nrow(E), nrow(M), sum(is.na(M)), 100 * mean(is.na(M))))
print(meta %>% count(sex, drug, responder) %>% pivot_wider(names_from = responder, values_from = n) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## MOFA training helper
## ---------------------------------------------------------------------
train_mofa <- function(data_list, groups = NULL, num_factors = NUM_FACTORS, seed = MOFA_SEED) {
  mofa_obj <- if (is.null(groups)) create_mofa(data_list) else create_mofa(data_list, groups = groups)
  model_opts <- get_default_model_options(mofa_obj); model_opts$num_factors <- num_factors
  train_opts <- get_default_training_options(mofa_obj)
  train_opts$seed <- seed; train_opts$verbose <- FALSE; train_opts$convergence_mode <- "slow"
  mofa_obj <- prepare_mofa(mofa_obj, model_options = model_opts, training_options = train_opts)
  run_mofa(mofa_obj, use_basilisk = USE_BASILISK, save_data = FALSE)
}
get_Z <- function(fit, patient_ids) {
  Z <- do.call(rbind, get_factors(fit))
  Z[patient_ids, , drop = FALSE]
}

## ---------------------------------------------------------------------
## Post-hoc factor <-> response association + label-permutation null
## (labels never touch the trained factors, only this downstream test)
## ---------------------------------------------------------------------
perm_within <- function(y, strata_fac) {
  y <- as.character(y)
  for (g in split(seq_along(y), strata_fac)) y[g] <- if (length(g) > 1) sample(y[g]) else y[g]
  factor(y, levels = c("non", "resp"))
}
fit_glm_estimate <- function(y01, factor_vec, covar_df, form_rhs) {
  d <- data.frame(y = y01, factor = factor_vec, covar_df)
  f <- as.formula(paste("y ~ factor +", form_rhs))
  m <- tryCatch(suppressWarnings(glm(f, data = d, family = binomial())), error = function(e) NULL)
  if (is.null(m)) return(c(estimate = NA_real_, p_value = NA_real_))
  co <- summary(m)$coefficients
  if (!"factor" %in% rownames(co)) return(c(estimate = NA_real_, p_value = NA_real_))
  c(estimate = unname(co["factor", "Estimate"]), p_value = unname(co["factor", "Pr(>|z|)"]))
}
factor_response_assoc <- function(Z, meta_s, covars, form_rhs, strata, n_perm = N_PERM, seed_base) {
  meta_s <- meta_s[match(rownames(Z), meta_s$patient_id), ]
  y01 <- as.integer(meta_s$responder == "resp")
  covar_df <- as.data.frame(meta_s[, covars, drop = FALSE])
  facs <- colnames(Z)
  obs <- t(sapply(facs, function(fk) fit_glm_estimate(y01, Z[, fk], covar_df, form_rhs)))
  obs_df <- tibble(factor = facs, estimate = obs[, "estimate"], p_value = obs[, "p_value"])
  perm_est <- do.call(rbind, mclapply(seq_len(n_perm), function(b) {
    set.seed(seed_base + b)
    yp <- perm_within(meta_s$responder, strata)
    yp01 <- as.integer(yp == "resp")
    sapply(facs, function(fk) fit_glm_estimate(yp01, Z[, fk], covar_df, form_rhs)["estimate"])
  }, mc.cores = N_CORES, mc.set.seed = FALSE))
  colnames(perm_est) <- facs
  obs_df$perm_p <- sapply(facs, function(fk) {
    obs_e <- abs(obs_df$estimate[obs_df$factor == fk]); pe <- abs(perm_est[, fk])
    (1 + sum(pe >= obs_e, na.rm = TRUE)) / (1 + sum(!is.na(pe)))
  })
  obs_df$n_perm_used <- sapply(facs, function(fk) sum(!is.na(perm_est[, fk])))
  obs_df$fdr <- p.adjust(obs_df$p_value, method = "BH")
  obs_df %>% mutate(n = nrow(meta_s), n_resp = sum(meta_s$responder == "resp")) %>%
    select(factor, n, n_resp, estimate, p_value, fdr, perm_p, n_perm_used)
}

## ---------------------------------------------------------------------
## Variance-explained extraction (per model, per group, per view, per factor)
## ---------------------------------------------------------------------
extract_ve <- function(fit, model_label) {
  ve <- get_variance_explained(fit)
  bind_rows(lapply(names(ve$r2_per_factor), function(g) {
    m <- ve$r2_per_factor[[g]]
    as.data.frame(as.table(m)) %>% setNames(c("factor", "view", "r2")) %>%
      mutate(model = model_label, group = g)
  })) %>% mutate(n_factors_retained = ncol(get_factors(fit)[[1]])) %>%
    select(model, group, factor, view, r2, n_factors_retained)
}
extract_ve_total <- function(fit, model_label) {
  ve <- get_variance_explained(fit)
  bind_rows(lapply(names(ve$r2_total), function(g)
    tibble(model = model_label, group = g, view = names(ve$r2_total[[g]]), r2_total = as.numeric(ve$r2_total[[g]]))))
}

## ---------------------------------------------------------------------
## Model A: sex-pooled, MOFA2 native multi-group mode (groups = sex)
## ---------------------------------------------------------------------
cat("\n[A] sex-pooled, multi-group (groups = sex), n=79 ...\n")
t0 <- Sys.time()
fitA <- train_mofa(list(expression = E, methylation = M), groups = as.character(meta$sex))
cat(sprintf("  trained in %.1f min; %d factors retained; groups: %s\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), ncol(get_factors(fitA)[[1]]), paste(groups_names(fitA), collapse = ", ")))
ZA <- get_Z(fitA, meta$patient_id)
assocA <- factor_response_assoc(ZA, meta, covars = c("drug", "age", "cellPC1", "cellPC2", "sex"),
                                 form_rhs = "drug + age + cellPC1 + cellPC2 + sex",
                                 strata = interaction(meta$sex, meta$drug, drop = TRUE), seed_base = 291000) %>%
  mutate(model = "A_pooled_multigroup", group = "pooled (sex groups)", .before = 1)

## ---------------------------------------------------------------------
## Model B: sex-pooled, single implicit group (no groups argument)
## ---------------------------------------------------------------------
cat("\n[B] sex-pooled, single group (no group structure), n=79 ...\n")
t0 <- Sys.time()
fitB <- train_mofa(list(expression = E, methylation = M), groups = NULL)
cat(sprintf("  trained in %.1f min; %d factors retained\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), ncol(get_factors(fitB)[[1]])))
ZB <- get_Z(fitB, meta$patient_id)
assocB <- factor_response_assoc(ZB, meta, covars = c("drug", "age", "cellPC1", "cellPC2", "sex"),
                                 form_rhs = "drug + age + cellPC1 + cellPC2 + sex",
                                 strata = interaction(meta$sex, meta$drug, drop = TRUE), seed_base = 292000) %>%
  mutate(model = "B_pooled_singlegroup", group = "pooled (no groups)", .before = 1)

## ---------------------------------------------------------------------
## Model C: sex-stratified (two fully separate fits)
## ---------------------------------------------------------------------
fit_stratum <- function(sex_label, seed_base) {
  ids <- meta$patient_id[meta$sex == sex_label]
  meta_s <- meta[match(ids, meta$patient_id), ]
  cat(sprintf("\n[C] %s only, n=%d ...\n", sex_label, length(ids)))
  t0 <- Sys.time()
  fit <- train_mofa(list(expression = E[, ids, drop = FALSE], methylation = M[, ids, drop = FALSE]), groups = NULL)
  cat(sprintf("  trained in %.1f min; %d factors retained\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins")), ncol(get_factors(fit)[[1]])))
  Z <- get_Z(fit, ids)
  assoc <- factor_response_assoc(Z, meta_s, covars = c("drug", "age", "cellPC1", "cellPC2"),
                                  form_rhs = "drug + age + cellPC1 + cellPC2",
                                  strata = meta_s$drug, seed_base = seed_base) %>%
    mutate(model = paste0("C_stratified_", sex_label), group = sex_label, .before = 1)
  list(fit = fit, Z = Z, assoc = assoc, ids = ids)
}
resC_f <- fit_stratum("female", 293000)
resC_m <- fit_stratum("male", 294000)

## ---------------------------------------------------------------------
## Combine: variance explained (Table72), association (Table73)
## ---------------------------------------------------------------------
ve_df <- bind_rows(
  extract_ve(fitA, "A_pooled_multigroup"),
  extract_ve(fitB, "B_pooled_singlegroup"),
  extract_ve(resC_f$fit, "C_stratified_female"),
  extract_ve(resC_m$fit, "C_stratified_male")
)
write_csv(ve_df, file.path(out_tab, "Table72_mofa_variance_explained.csv"))

ve_total_df <- bind_rows(
  extract_ve_total(fitA, "A_pooled_multigroup"),
  extract_ve_total(fitB, "B_pooled_singlegroup"),
  extract_ve_total(resC_f$fit, "C_stratified_female"),
  extract_ve_total(resC_m$fit, "C_stratified_male")
)
write_csv(ve_total_df, file.path(out_tab, "Table72b_mofa_variance_explained_total_by_view.csv"))

cat("\n=== Total variance explained per view, by model/group ===\n")
print(ve_total_df %>% mutate(r2_total = round(r2_total, 4)) %>% as.data.frame(), row.names = FALSE)
cat("\n[A vs B] Does declaring sex as a MOFA2 group change total variance explained per view?\n")
print(ve_total_df %>% filter(model %in% c("A_pooled_multigroup", "B_pooled_singlegroup")) %>%
        pivot_wider(names_from = view, values_from = r2_total) %>% as.data.frame(), row.names = FALSE)

assoc_df <- bind_rows(assocA, assocB, resC_f$assoc, resC_m$assoc)
write_csv(assoc_df, file.path(out_tab, "Table73_mofa_factor_response_association.csv"))
cat("\n=== Factor <-> response association (covariate-adjusted; BH-FDR across factors within model; permutation p) ===\n")
print(assoc_df %>% mutate(across(c(estimate, p_value, fdr, perm_p), ~ round(.x, 4))) %>% as.data.frame(), row.names = FALSE)
cat(sprintf("\n%d / %d factor tests nominally p<0.05; %d perm_p<0.05; %d perm_p<0.10; %d survive FDR<0.10\n",
            sum(assoc_df$p_value < 0.05, na.rm = TRUE), nrow(assoc_df),
            sum(assoc_df$perm_p < 0.05, na.rm = TRUE), sum(assoc_df$perm_p < 0.10, na.rm = TRUE), sum(assoc_df$fdr < 0.10, na.rm = TRUE)))

## ---------------------------------------------------------------------
## Top-loading features for any factor with permutation p < 0.10
## ---------------------------------------------------------------------
fits_by_model <- list(A_pooled_multigroup = fitA, B_pooled_singlegroup = fitB,
                       C_stratified_female = resC_f$fit, C_stratified_male = resC_m$fit)
interesting <- assoc_df %>% filter(perm_p < 0.10)
if (nrow(interesting) == 0) {
  cat("\n[top loadings] No factor reached permutation p<0.10 in any model; reporting the single best (lowest perm_p) factor per model instead, for descriptive purposes only (not a significant hit).\n")
  interesting <- assoc_df %>% group_by(model) %>% slice_min(perm_p, n = 1, with_ties = FALSE) %>% ungroup()
}
top_load <- bind_rows(lapply(seq_len(nrow(interesting)), function(i) {
  mn <- interesting$model[i]; fk <- interesting$factor[i]
  fit <- fits_by_model[[mn]]
  W <- get_weights(fit)
  bind_rows(lapply(names(W), function(v) {
    w <- W[[v]][, fk]
    tibble(model = mn, factor = fk, view = v, feature = names(w), weight = as.numeric(w)) %>%
      arrange(desc(abs(weight))) %>% mutate(rank = row_number()) %>% filter(rank <= 15)
  }))
})) %>% left_join(cpg_label, by = c("feature" = "CpG")) %>%
  mutate(gene = ifelse(view == "expression", feature, genes)) %>% select(-genes) %>%
  left_join(assoc_df %>% select(model, factor, estimate, p_value, fdr, perm_p), by = c("model", "factor")) %>%
  relocate(model, factor, view, rank, feature, gene, weight, estimate, p_value, fdr, perm_p)
write_csv(top_load, file.path(out_tab, "Table74_mofa_top_loading_features.csv"))
cat("\n=== Top-loading features for the most response-associated factor per model (top 5 shown per view) ===\n")
print(top_load %>% group_by(model, factor, view) %>% slice_head(n = 5) %>% ungroup() %>%
        transmute(model, factor, view, gene, weight = round(weight, 3), perm_p = round(perm_p, 4)) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## Figures (Frontiers grayscale-friendly conventions: dpi=600, 18cm width,
## no embedded plot titles -- descriptive text lives in the caption/README)
## ---------------------------------------------------------------------
theme_frontiers <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(color = "black", size = 8.5),
        axis.title = element_text(color = "black", face = "bold"),
        strip.background = element_rect(fill = "grey85", color = "black"),
        strip.text = element_text(color = "black", face = "bold", size = 8.5),
        legend.position = "bottom", legend.text = element_text(size = 8),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
model_lab <- c(A_pooled_multigroup = "A: pooled, multi-group (sex)", B_pooled_singlegroup = "B: pooled, single group",
               C_stratified_female = "C: female only", C_stratified_male = "C: male only")

## Figure21: variance explained -- panel A per-factor heatmap (all models/groups),
## panel B total variance per view, model A's two sex groups vs model B pooled
ve_plot <- ve_df %>%
  mutate(model_group = ifelse(model == "A_pooled_multigroup", paste0(model_lab[model], " -- ", group), model_lab[model]),
         factor_num = as.integer(gsub("Factor", "", factor)))
p21a <- ggplot(ve_plot, aes(factor_num, view, fill = r2)) + geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f", r2)), size = 2.2) +
  scale_fill_gradient(low = "white", high = "grey15", name = "% variance\nexplained") +
  scale_x_continuous(breaks = 1:NUM_FACTORS) +
  facet_wrap(~ model_group, ncol = 2) +
  labs(x = "MOFA factor", y = NULL) + theme_frontiers
p21b <- ve_total_df %>%
  mutate(label = ifelse(model == "A_pooled_multigroup", paste0("A: ", group), model_lab[model])) %>%
  ggplot(aes(label, r2_total, fill = view)) + geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c(expression = "grey20", methylation = "grey70"), name = NULL) +
  labs(x = NULL, y = "total % variance explained") + coord_flip() + theme_frontiers
p21 <- (p21a / p21b) + plot_layout(heights = c(2.4, 1)) + plot_annotation(tag_levels = "A",
  caption = "Panel A: % variance explained per factor and view, all 4 fits (Table72). Panel B: total % variance\nexplained per view -- Model A's two MOFA2 sex groups vs Model B's single pooled group with no group structure (Table72b).") &
  theme(plot.caption = element_text(size = 7, hjust = 0))
ggsave(file.path(out_fig, "Figure21_mofa_variance_explained.jpg"), p21, width = 18, height = 22, units = "cm", dpi = 600, bg = "white")

## Figure22: factor-response association dot plot + top-weights for the
## single most response-associated factor across all four model fits
pd <- assoc_df %>% mutate(model_group = model_lab[model], factor_num = as.integer(gsub("Factor", "", factor)),
                          nominal = p_value < 0.05, perm_sig10 = perm_p < 0.10)
p22a <- ggplot(pd, aes(factor_num, -log10(perm_p), color = model_group, shape = nominal)) +
  geom_hline(yintercept = -log10(c(0.05, 0.10)), linetype = c("dashed", "dotted"), color = "grey40") +
  geom_point(size = 2.4) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c(`FALSE` = "unadjusted p>=0.05", `TRUE` = "unadjusted p<0.05"), name = NULL) +
  scale_x_continuous(breaks = 1:NUM_FACTORS) +
  scale_color_brewer(palette = "Dark2", name = NULL) +
  labs(x = "MOFA factor", y = "-log10(permutation p), response association") + theme_frontiers

best <- assoc_df %>% slice_min(perm_p, n = 1, with_ties = FALSE)
best_fit <- fits_by_model[[best$model]]
p22b <- plot_top_weights(best_fit, view = "expression", factors = best$factor, nfeatures = 12) + ggtitle(NULL) + theme_frontiers +
  theme(axis.text.y = element_text(size = 7))
p22c <- plot_top_weights(best_fit, view = "methylation", factors = best$factor, nfeatures = 12) + ggtitle(NULL) + theme_frontiers +
  theme(axis.text.y = element_text(size = 6.5))
p22 <- p22a / (p22b | p22c) + plot_layout(heights = c(1.1, 1.4)) + plot_annotation(tag_levels = "A",
  caption = sprintf("Panel A: every MOFA factor across all 4 fits, response association permutation p (n_perm=%d), triangle = unadjusted p<0.05.\nPanels B-C: top |weight| features (expression, methylation) for the single most response-associated factor overall (%s, %s, perm p=%.3f) -- descriptive, see Table74.",
                     N_PERM, model_lab[best$model], best$factor, best$perm_p)) &
  theme(plot.caption = element_text(size = 7, hjust = 0))
ggsave(file.path(out_fig, "Figure22_mofa_factor_response_and_weights.jpg"), p22, width = 18, height = 20, units = "cm", dpi = 600, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(base_dir, "results/29_sessionInfo.txt"))
cat(sprintf("\nOutputs: %s/Table72{,b}-74*.csv, %s/Figure21-22_*.jpg, %s/29_sessionInfo.txt\n", out_tab, out_fig, base_dir))
cat("=== Script 29 complete ===\n")
