#!/usr/bin/env Rscript
# Script 21: cell-type replication of the PBMC response signal in CD14+
# monocytes and CD4+ T cells (GSE138746), sex-stratified.
#
# GSE138746 profiled three blood compartments per patient, but every
# response model in this project used PBMC only. This script asks, per sex:
#   (A) do the script-19 sex-specific candidates (Table47b, expression-layer
#       evidence) keep the same response direction in CD14 and CD4?
#   (B) genome-wide: do each sex's PBMC top-200 response genes (script 05's
#       Table3b definition, ~response + drug) keep their sign in CD14/CD4
#       more often than expected -- and more in the SAME sex than in the
#       other sex (a sex-specificity check)?
#
# WHY A PERMUTATION NULL IS NEEDED FOR (B): CD14/CD4 come from the SAME
# patients with the SAME response labels as PBMC. Any patient-level
# variation (age, cell composition, batch) that happens to line up with the
# labels is shared across compartments, so even a pure-noise PBMC signature
# would "replicate" above 50% sign agreement. The null therefore permutes
# response labels at the PATIENT level (within sex x drug strata, the same
# permuted label applied to all three tissues), re-derives the PBMC top-200
# and re-measures its CD14/CD4 sign agreement. Only concordance beyond that
# null is evidence of a real, compartment-robust response signal.
#
# (A) is descriptive: candidate p-values in CD14/CD4 are on the same
# patients, so "replication" here means compartment robustness, not
# independent-cohort validation (see analyses/12_* for that).

suppressMessages({
  library(edgeR)
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(parallel)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
})

set.seed(1)
out_tab <- "analyses/10_celltype_replication_CD14_CD4/results/tables"
out_fig <- "analyses/10_celltype_replication_CD14_CD4/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

N_TOP <- 200                                             # script 05's top-200 definition
N_PERM <- as.integer(Sys.getenv("N_PERM", "500"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "4"))
TISSUES <- c("PBMC", "CD14", "CD4")

cat("\n===== Script 21: CD14/CD4 cell-type replication of the PBMC response signal =====\n")

matching <- readRDS("data/processed/patient_matching_master.rds")
logcpm <- lapply(setNames(TISSUES, TISSUES), function(t) readRDS(sprintf("data/processed/rnaseq_qc_%s.rds", t))$logcpm)
triangulation <- read_csv("analyses/08_sex_specific_triangulation/results/tables/Table47_sex_specific_multiangle_evidence.csv", show_col_types = FALSE)
deg_full <- read_csv("analyses/data_preparation/results/script5/Table3_response_driven_DEG_full.csv", show_col_types = FALSE)

sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(logcpm$PBMC), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE) %>% filter(!is.na(SYMBOL))

## Patient-level labels. PBMC cohort = script 05's (PBMC RNA + methylation
## present); CD14/CD4 cohorts = every patient of that sex with that tissue.
patients <- matching %>%
  transmute(patient_id, sex = ifelse(sex == "f", "female", "male"), drug = treatment,
            responder = ifelse(response == "no", "non", "resp"),
            in_PBMC = !is.na(RNA_sample_PBMC) & !is.na(methylation_sample) & patient_id %in% colnames(logcpm$PBMC),
            in_CD14 = patient_id %in% colnames(logcpm$CD14),
            in_CD4 = patient_id %in% colnames(logcpm$CD4))
stopifnot(all(patients$responder %in% c("non", "resp")))

fit_response <- function(tissue, sex_label, labels) {
  ids <- patients$patient_id[patients$sex == sex_label & patients[[paste0("in_", tissue)]]]
  ids <- intersect(colnames(logcpm[[tissue]]), ids)
  responder <- factor(labels[ids], levels = c("non", "resp"))
  drug <- factor(patients$drug[match(ids, patients$patient_id)])
  fit <- eBayes(lmFit(logcpm[[tissue]][, ids], model.matrix(~ responder + drug)))
  tt <- topTable(fit, coef = "responderresp", number = Inf, sort.by = "none")
  tibble(ensembl_id = rownames(tt), logFC = tt$logFC, p = tt$P.Value)
}

## Sign agreement + Spearman correlation of a PBMC signature in a tissue.
concordance <- function(sig, target) {
  j <- inner_join(sig %>% select(ensembl_id, lfc_pbmc = logFC), target %>% select(ensembl_id, lfc_t = logFC), by = "ensembl_id")
  tibble(n_genes = nrow(j), frac_same_sign = mean(sign(j$lfc_pbmc) == sign(j$lfc_t)),
         spearman_rho = suppressWarnings(cor(j$lfc_pbmc, j$lfc_t, method = "spearman")))
}

run_all <- function(labels) {
  fits <- list()
  for (s in c("female", "male")) for (t in TISSUES) fits[[paste(s, t)]] <- fit_response(t, s, labels)
  stats <- bind_rows(lapply(c("female", "male"), function(s) {
    sig <- fits[[paste(s, "PBMC")]] %>% slice_min(p, n = N_TOP, with_ties = FALSE)
    bind_rows(lapply(c("CD14", "CD4"), function(t) {
      bind_rows(
        concordance(sig, fits[[paste(s, t)]]) %>% mutate(comparison = "same sex"),
        concordance(sig, fits[[paste(setdiff(c("female", "male"), s), t)]]) %>% mutate(comparison = "other sex")
      ) %>% mutate(signature_sex = s, tissue = t, .before = 1)
    }))
  }))
  list(fits = fits, stats = stats)
}

## Stratified (sex x drug) shuffle of the patient-level response label.
permute_labels <- function(seed) {
  set.seed(seed)
  p <- patients %>% group_by(sex, drug) %>% mutate(responder = sample(responder)) %>% ungroup()
  setNames(p$responder, p$patient_id)
}

## ---------------------------------------------------------------------
## Observed
## ---------------------------------------------------------------------
obs_labels <- setNames(patients$responder, patients$patient_id)
obs <- run_all(obs_labels)

## Sanity check: the PBMC fit must reproduce script 05's Table3 exactly.
chk <- bind_rows(lapply(c("female", "male"), function(s) obs$fits[[paste(s, "PBMC")]] %>% mutate(sex = s))) %>%
  inner_join(deg_full, by = c("sex", "ensembl_id"))
cat(sprintf("[check] PBMC refit vs script 05 Table3: %d genes, max |dlogFC| = %.2e, max |dp| = %.2e\n",
            nrow(chk), max(abs(chk$logFC - chk$logFC_response)), max(abs(chk$p - chk$p_response))))
stopifnot(max(abs(chk$p - chk$p_response)) < 1e-8)

full_stats <- bind_rows(lapply(names(obs$fits), function(k) {
  kk <- strsplit(k, " ")[[1]]
  obs$fits[[k]] %>% mutate(sex = kk[1], tissue = kk[2], .before = 1)
})) %>% left_join(sym_map, by = c("ensembl_id" = "ENSEMBL"))
write_csv(full_stats %>% filter(tissue != "PBMC"), file.path(out_tab, "Table49d_CD14_CD4_response_stats_full.csv"))

## ---------------------------------------------------------------------
## (B) permutation null for signature concordance
## ---------------------------------------------------------------------
cat(sprintf("[B] Permutation null: %d patient-level label shuffles (sex x drug strata), %d cores...\n", N_PERM, N_CORES))
null_stats <- bind_rows(mclapply(seq_len(N_PERM), function(b) {
  run_all(permute_labels(21000 + b))$stats %>% mutate(perm = b)
}, mc.cores = N_CORES, mc.set.seed = FALSE))
write_csv(null_stats, file.path(out_tab, "Table49c_permutation_null_signature_concordance.csv"))

conc_summary <- obs$stats %>%
  rowwise() %>%
  mutate(
    null_mean_frac = mean(null_stats$frac_same_sign[null_stats$signature_sex == signature_sex & null_stats$tissue == tissue & null_stats$comparison == comparison]),
    null_q95_frac = quantile(null_stats$frac_same_sign[null_stats$signature_sex == signature_sex & null_stats$tissue == tissue & null_stats$comparison == comparison], 0.95),
    p_perm_frac = (1 + sum(null_stats$frac_same_sign[null_stats$signature_sex == signature_sex & null_stats$tissue == tissue & null_stats$comparison == comparison] >= frac_same_sign)) / (1 + N_PERM),
    null_mean_rho = mean(null_stats$spearman_rho[null_stats$signature_sex == signature_sex & null_stats$tissue == tissue & null_stats$comparison == comparison], na.rm = TRUE),
    p_perm_rho = (1 + sum(null_stats$spearman_rho[null_stats$signature_sex == signature_sex & null_stats$tissue == tissue & null_stats$comparison == comparison] >= spearman_rho, na.rm = TRUE)) / (1 + N_PERM)
  ) %>% ungroup()
write_csv(conc_summary, file.path(out_tab, "Table49b_signature_concordance_observed_vs_null.csv"))
cat("\nPBMC top-200 signature concordance, observed vs permutation null:\n")
print(conc_summary %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% as.data.frame())

## ---------------------------------------------------------------------
## (A) script-19 candidates in CD14/CD4
## ---------------------------------------------------------------------
cands <- triangulation %>% filter(n_angles >= 2, has_expr) %>%
  select(sex, gene, tier, n_families, n_angles) %>%
  left_join(sym_map %>% group_by(SYMBOL) %>% slice(1) %>% ungroup(), by = c("gene" = "SYMBOL")) %>%
  rename(ensembl_id = ENSEMBL)

lookup <- function(s, t) full_stats %>% filter(sex == s, tissue == t) %>% select(ensembl_id, logFC, p)
cand_tab <- bind_rows(lapply(c("female", "male"), function(s) {
  o <- setdiff(c("female", "male"), s)
  cands %>% filter(sex == s) %>%
    left_join(lookup(s, "PBMC") %>% rename(PBMC_logFC = logFC, PBMC_p = p), by = "ensembl_id") %>%
    left_join(lookup(s, "CD14") %>% rename(CD14_logFC = logFC, CD14_p = p), by = "ensembl_id") %>%
    left_join(lookup(s, "CD4") %>% rename(CD4_logFC = logFC, CD4_p = p), by = "ensembl_id") %>%
    left_join(lookup(o, "CD14") %>% rename(CD14_otherSex_logFC = logFC, CD14_otherSex_p = p), by = "ensembl_id") %>%
    left_join(lookup(o, "CD4") %>% rename(CD4_otherSex_logFC = logFC, CD4_otherSex_p = p), by = "ensembl_id")
})) %>%
  mutate(
    CD14_call = case_when(is.na(CD14_logFC) ~ "not expressed (filtered)",
                          sign(CD14_logFC) == sign(PBMC_logFC) & CD14_p < 0.05 ~ "replicated (same direction, p<0.05)",
                          sign(CD14_logFC) == sign(PBMC_logFC) ~ "same direction, n.s.",
                          TRUE ~ "reversed direction"),
    CD4_call = case_when(is.na(CD4_logFC) ~ "not expressed (filtered)",
                         sign(CD4_logFC) == sign(PBMC_logFC) & CD4_p < 0.05 ~ "replicated (same direction, p<0.05)",
                         sign(CD4_logFC) == sign(PBMC_logFC) ~ "same direction, n.s.",
                         TRUE ~ "reversed direction")
  ) %>%
  arrange(sex, desc(n_families), desc(n_angles))
write_csv(cand_tab, file.path(out_tab, "Table49_candidate_celltype_replication.csv"))

cand_sum <- cand_tab %>% select(sex, CD14_call, CD4_call) %>%
  pivot_longer(-sex, names_to = "tissue", values_to = "call") %>% mutate(tissue = sub("_call", "", tissue)) %>%
  count(sex, tissue, call)
cat("\n[A] Candidate calls in CD14/CD4 (expression-layer candidates, >=2 angles):\n")
print(as.data.frame(cand_sum))
binom_rows <- cand_tab %>% select(sex, PBMC_logFC, CD14_logFC, CD4_logFC) %>%
  pivot_longer(c(CD14_logFC, CD4_logFC), names_to = "tissue", values_to = "lfc") %>% filter(!is.na(lfc), !is.na(PBMC_logFC)) %>%
  group_by(sex, tissue = sub("_logFC", "", tissue)) %>%
  summarise(n = n(), n_same = sum(sign(lfc) == sign(PBMC_logFC)), .groups = "drop") %>%
  rowwise() %>% mutate(frac_same = n_same / n,
                       binom_p_vs_half_UNCALIBRATED = binom.test(n_same, n, 0.5, alternative = "greater")$p.value) %>% ungroup() %>%
  ## 50% is the WRONG null for same-patient compartments (see header); the
  ## calibrated reference is the permutation-null sign agreement of a
  ## same-sex PBMC top-200 signature in that tissue (Table49b).
  left_join(conc_summary %>% filter(comparison == "same sex") %>%
              transmute(sex = signature_sex, tissue, null_reference_frac = null_mean_frac, null_reference_q95 = null_q95_frac),
            by = c("sex", "tissue")) %>%
  mutate(exceeds_null_q95 = frac_same > null_reference_q95)
write_csv(binom_rows, file.path(out_tab, "Table49e_candidate_direction_agreement.csv"))
print(binom_rows %>% as.data.frame())

## ===========================================================================
## Figures, Frontiers in Immunology grayscale spec (same as scripts 12/15/18/19)
##   Figure 13: PBMC vs CD14/CD4 logFC, PBMC top-200 per sex, candidates labelled
##   Figure 14: permutation null of sign agreement, observed marked
## ===========================================================================
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
save_frontiers_fig <- function(plot, path, height_cm, width_cm = FIG_WIDTH_CM) {
  ggsave(path, plot, width = width_cm, height = height_cm, units = "cm", dpi = FIG_DPI, bg = "white")
}
theme_frontiers <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8.5),
        axis.title = element_text(color = "black", face = "bold"),
        strip.background = element_rect(fill = "grey85", color = "black"),
        strip.text = element_text(color = "black", face = "bold", size = 9),
        legend.position = "bottom", legend.text = element_text(size = 8.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))

sig_pts <- bind_rows(lapply(c("female", "male"), function(s) {
  sig <- obs$fits[[paste(s, "PBMC")]] %>% slice_min(p, n = N_TOP, with_ties = FALSE)
  bind_rows(lapply(c("CD14", "CD4"), function(t) {
    inner_join(sig %>% select(ensembl_id, lfc_pbmc = logFC), lookup(s, t) %>% select(ensembl_id, lfc_t = logFC), by = "ensembl_id") %>%
      mutate(sex = s, tissue = t)
  }))
})) %>% left_join(sym_map, by = c("ensembl_id" = "ENSEMBL"))
lab_pts <- cand_tab %>% filter(n_families >= 2) %>% select(sex, ensembl_id, gene, PBMC_logFC, CD14_logFC, CD4_logFC) %>%
  pivot_longer(c(CD14_logFC, CD4_logFC), names_to = "tissue", values_to = "lfc_t") %>%
  mutate(tissue = sub("_logFC", "", tissue)) %>% filter(!is.na(lfc_t))
## Label only the 10 strongest cross-family candidates per sex (all remain as black points).
lab_top <- cand_tab %>% filter(n_families >= 2) %>% group_by(sex) %>%
  arrange(desc(n_families), desc(n_angles), PBMC_p, .by_group = TRUE) %>% slice_head(n = 10) %>% ungroup() %>% select(sex, gene)
panel_lab <- conc_summary %>% filter(comparison == "same sex") %>%
  transmute(sex = signature_sex, tissue, lab = sprintf("same sign %.0f%% (null %.0f%%, p=%.3f)", 100 * frac_same_sign, 100 * null_mean_frac, p_perm_frac))

p13 <- ggplot(sig_pts, aes(lfc_pbmc, lfc_t)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.4) + geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_point(shape = 21, fill = "grey75", color = "grey35", size = 1.3, stroke = 0.3) +
  geom_point(data = lab_pts, aes(PBMC_logFC, lfc_t), shape = 21, fill = "black", size = 2.2) +
  geom_text_repel(data = lab_pts %>% semi_join(lab_top, by = c("sex", "gene")), aes(PBMC_logFC, lfc_t, label = gene),
                  size = 2.6, min.segment.length = 0, max.overlaps = 30) +
  geom_text(data = panel_lab, aes(x = -Inf, y = Inf, label = lab), hjust = -0.03, vjust = 1.5, size = 2.6, inherit.aes = FALSE) +
  facet_grid(tissue ~ sex, labeller = labeller(sex = tools::toTitleCase)) +
  labs(x = "PBMC response logFC (top-200 genes)", y = "Cell-type response logFC") +
  theme_frontiers
save_frontiers_fig(p13, file.path(out_fig, "Figure13_PBMC_vs_CD14_CD4_response_logFC.jpg"), height_cm = 16)

obs_lines <- conc_summary %>% transmute(sex = signature_sex, tissue, comparison, frac_same_sign)
p14 <- ggplot(null_stats %>% filter(comparison == "same sex") %>% rename(sex = signature_sex), aes(frac_same_sign)) +
  geom_histogram(bins = 30, fill = "grey75", color = "grey35", linewidth = 0.3) +
  geom_vline(data = obs_lines, aes(xintercept = frac_same_sign, linetype = comparison), linewidth = 0.7) +
  scale_linetype_manual(values = c("same sex" = "solid", "other sex" = "dashed"),
                        labels = c("same sex" = "observed, same-sex tissue", "other sex" = "observed, other-sex tissue")) +
  facet_grid(tissue ~ sex, labeller = labeller(sex = tools::toTitleCase)) +
  labs(x = "Sign agreement of PBMC top-200 response genes", y = "Permutations", linetype = NULL) +
  theme_frontiers
save_frontiers_fig(p14, file.path(out_fig, "Figure14_celltype_concordance_permutation_null.jpg"), height_cm = 14)

cat(sprintf("\nOutputs: %s/Table49{,b,c,d,e}_*.csv, %s/Figure13-14_*.jpg\n", out_tab, out_fig))
cat("=== Script 21 (CD14/CD4 cell-type replication) complete ===\n")
