#!/usr/bin/env Rscript
# Script 23: external, independent-patient replication of the sex-specific
# response signal in GSE15258 (Bienkowska et al. 2009, Genomics; PMID
# 19699293) -- whole blood, pre-treatment, anti-TNF-naive RA patients,
# EULAR response at 14 weeks, Affymetrix HG-U133 Plus 2.0 (GPL570),
# GCRMA-normalised log2 values as deposited.
#
# CHECKED 2026-09-21: GSE15258 does NOT record sex. Its per-sample
# characteristics are only tissue, disease state, protocol, DAS28 at
# visits 1/3 and EULAR response (RESPONSE / MEDIUM / NORESPONSE / NA).
# Sex is therefore INFERRED from expression, the standard approach for
# public arrays: XIST (female) vs Y-chromosome genes RPS4Y1/DDX3Y/KDM5D/
# EIF1AY (male). Samples whose XIST and Y signals disagree are excluded.
#
# Tests, per inferred sex (discovery = this project's PBMC RNA-seq, script 05):
#   (A) candidate level  -- script-19 expression-layer candidates (Table47,
#       >=2 angles): same response direction in GSE15258 same-sex patients?
#   (B) signature level  -- discovery top-200 response genes per sex
#       (Table3b): sign agreement in GSE15258, same sex vs other sex,
#       calibrated by a response-label permutation null (genes are
#       correlated, so 50% is NOT the right null)
#   (C) prediction       -- a signed signature score (mean z of up genes
#       minus mean z of down genes) applied to GSE15258 patients: AUROC for
#       response, same sex vs other sex. The discovery signature is FIXED
#       before touching GSE15258, so this is a genuine external test.
#
# Known differences from the discovery cohort (state them in the thesis):
# whole blood vs PBMC; microarray vs RNA-seq; anti-TNF agent not recorded
# (not stratifiable by drug); EULAR good+moderate coded responder, as in
# the discovery cohort; lncRNAs such as IL6ST-DT are mostly absent from
# GPL570.

suppressMessages({
  library(limma)
  library(hgu133plus2.db)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(pROC)
  library(parallel)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(1)
out_tab <- "analyses/12_external_replication_GSE15258/results/tables"
out_fig <- "analyses/12_external_replication_GSE15258/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

N_PERM <- as.integer(Sys.getenv("N_PERM", "1000"))
N_CORES <- as.integer(Sys.getenv("N_CORES", "4"))
N_TOP <- 200
EXPR_FLOOR <- 3          # GCRMA log2 background sits at ~2.3-2.5
EXPR_MIN_FRAC <- 0.2     # keep a gene if its best probe exceeds EXPR_FLOOR in >=20% of samples (expressed in a subgroup)

cat("\n===== Script 23: external replication in GSE15258 (whole blood, anti-TNF, inferred sex) =====\n")

## ---------------------------------------------------------------------
## 1. Download + parse the GEO series matrix
## ---------------------------------------------------------------------
gse_file <- "data/raw/GSE15258_series_matrix.txt.gz"
if (!file.exists(gse_file)) {
  cat("[1/6] Downloading GSE15258 series matrix from GEO...\n")
  download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15258/matrix/GSE15258_series_matrix.txt.gz",
                gse_file, mode = "wb", quiet = TRUE)
}
lines <- readLines(gzfile(gse_file))
meta_line <- function(key) {
  hits <- grep(paste0("^", key), lines, value = TRUE)
  lapply(hits, function(h) gsub('"', "", strsplit(h, "\t")[[1]][-1]))
}
gsm <- meta_line("!Sample_geo_accession")[[1]]
chars <- meta_line("!Sample_characteristics_ch1")
char_df <- as_tibble(setNames(lapply(chars, function(v) sub("^[^:]+:\\s*", "", v)),
                              sapply(chars, function(v) sub(":.*$", "", v[1]))))
stopifnot(!any(grepl("sex|gender", names(char_df), ignore.case = TRUE)))   # the check the header documents
meta <- char_df %>% mutate(gsm = gsm, .before = 1) %>%
  rename(response_raw = `response to anti-tnf therapy`)
cat(sprintf("[1/6] %d samples; characteristics recorded: %s\n", nrow(meta), paste(names(char_df), collapse = " | ")))

tbl_start <- grep("^!series_matrix_table_begin", lines); tbl_end <- grep("^!series_matrix_table_end", lines)
expr <- read.delim(text = lines[(tbl_start + 1):(tbl_end - 1)], row.names = 1, check.names = FALSE)
expr <- as.matrix(expr[, gsm])
rm(lines); invisible(gc())
cat(sprintf("      expression matrix: %d probes x %d samples, range %.2f-%.2f (log2 GCRMA)\n", nrow(expr), ncol(expr), min(expr, na.rm = TRUE), max(expr, na.rm = TRUE)))

## ---------------------------------------------------------------------
## 2. Infer sex from XIST vs Y-chromosome genes
## ---------------------------------------------------------------------
xist_probes <- c("224588_at", "221728_x_at", "214218_s_at", "227671_at")
y_probes <- c("201909_at", "205000_at", "206700_s_at", "204409_s_at")   # RPS4Y1, DDX3Y, KDM5D, EIF1AY
zrow <- function(m) t(scale(t(m)))
xist_score <- colMeans(zrow(expr[xist_probes, ]))
y_score <- colMeans(zrow(expr[y_probes, ]))
sex_df <- tibble(gsm = colnames(expr), xist = colMeans(expr[xist_probes, ]), ychr = colMeans(expr[y_probes, ]),
                 score = y_score - xist_score)
km <- kmeans(sex_df$score, centers = range(sex_df$score))
male_cluster <- which.max(km$centers)
sex_df <- sex_df %>% mutate(sex_inferred = ifelse(km$cluster == male_cluster, "male", "female"),
                            xist_high = xist > mean(range(xist)), y_high = ychr > mean(range(ychr)),
                            concordant = (sex_inferred == "female" & xist_high & !y_high) | (sex_inferred == "male" & !xist_high & y_high),
                            sex = ifelse(concordant, sex_inferred, NA_character_))
meta <- meta %>% left_join(sex_df %>% select(gsm, sex, xist, ychr), by = "gsm") %>%
  mutate(responder = case_when(response_raw %in% c("RESPONSE", "MEDIUM") ~ "resp", response_raw == "NORESPONSE" ~ "non", TRUE ~ NA_character_))
write_csv(meta, file.path(out_tab, "Table51_GSE15258_sample_metadata_inferred_sex.csv"))
cat("[2/6] Inferred sex (XIST vs RPS4Y1/DDX3Y/KDM5D/EIF1AY):\n")
print(meta %>% count(sex, response_raw) %>% pivot_wider(names_from = response_raw, values_from = n, values_fill = 0) %>% as.data.frame())
cat(sprintf("      ambiguous (XIST/Y disagree, excluded): %d\n", sum(is.na(meta$sex))))

## ---------------------------------------------------------------------
## 3. Probe -> gene (highest-mean probe per Ensembl gene), expression filter
## ---------------------------------------------------------------------
pmap <- suppressMessages(AnnotationDbi::select(hgu133plus2.db, keys = rownames(expr), keytype = "PROBEID", columns = c("ENSEMBL", "SYMBOL"))) %>%
  filter(!is.na(ENSEMBL)) %>% distinct(PROBEID, .keep_all = TRUE)
pmap$mean_expr <- rowMeans(expr[pmap$PROBEID, ])
pmap$frac_above <- rowMeans(expr[pmap$PROBEID, ] > EXPR_FLOOR)
best <- pmap %>% group_by(ENSEMBL) %>% slice_max(mean_expr, n = 1, with_ties = FALSE) %>% ungroup() %>% filter(frac_above >= EXPR_MIN_FRAC)
gexpr <- expr[best$PROBEID, ]; rownames(gexpr) <- best$ENSEMBL
cat(sprintf("[3/6] %d Ensembl genes after best-probe collapse and expression filter (log2 > %.1f in >= %.0f%% of samples)\n", nrow(gexpr), EXPR_FLOOR, 100 * EXPR_MIN_FRAC))

keep <- meta %>% filter(!is.na(sex), !is.na(responder))
cat(sprintf("      analysis cohort: %d patients (female %d [%d resp / %d non], male %d [%d resp / %d non])\n", nrow(keep),
            sum(keep$sex == "female"), sum(keep$sex == "female" & keep$responder == "resp"), sum(keep$sex == "female" & keep$responder == "non"),
            sum(keep$sex == "male"), sum(keep$sex == "male" & keep$responder == "resp"), sum(keep$sex == "male" & keep$responder == "non")))

## ---------------------------------------------------------------------
## 4. Per-sex response limma in GSE15258 + pooled sex x response interaction
## ---------------------------------------------------------------------
fit_sex <- function(sex_label, labels = keep$responder) {
  idx <- keep$sex == sex_label
  responder <- factor(labels[idx], levels = c("non", "resp"))
  fit <- eBayes(lmFit(gexpr[, keep$gsm[idx]], model.matrix(~ responder)))
  tt <- topTable(fit, coef = "responderresp", number = Inf, sort.by = "none")
  tibble(ensembl_id = rownames(tt), logFC = tt$logFC, p = tt$P.Value)
}
ext <- list(female = fit_sex("female"), male = fit_sex("male"))

sexf <- factor(keep$sex, levels = c("female", "male")); respf <- factor(keep$responder, levels = c("non", "resp"))
fit_int <- eBayes(lmFit(gexpr[, keep$gsm], model.matrix(~ sexf * respf)))
tt_int <- topTable(fit_int, coef = "sexfmale:respfresp", number = Inf, sort.by = "none")
ext_full <- bind_rows(lapply(names(ext), function(s) ext[[s]] %>% mutate(sex = s, .before = 1))) %>%
  pivot_wider(names_from = sex, values_from = c(logFC, p)) %>%
  left_join(tibble(ensembl_id = rownames(tt_int), interaction_logFC = tt_int$logFC, interaction_p = tt_int$P.Value), by = "ensembl_id") %>%
  left_join(best %>% select(ENSEMBL, SYMBOL, PROBEID), by = c("ensembl_id" = "ENSEMBL"))
write_csv(ext_full, file.path(out_tab, "Table51e_GSE15258_response_stats_full.csv"))
cat(sprintf("[4/6] GSE15258 genome-wide: female FDR<0.1 = %d, male FDR<0.1 = %d, sex x response FDR<0.1 = %d\n",
            sum(p.adjust(ext$female$p, "BH") < 0.1), sum(p.adjust(ext$male$p, "BH") < 0.1), sum(p.adjust(tt_int$P.Value, "BH") < 0.1)))

## ---------------------------------------------------------------------
## 5. Replication tests (A) candidates, (B) signature sign agreement, (C) AUROC
## ---------------------------------------------------------------------
deg_full <- read_csv("analyses/data_preparation/results/script5/Table3_response_driven_DEG_full.csv", show_col_types = FALSE)
triangulation <- read_csv("analyses/08_sex_specific_triangulation/results/tables/Table47_sex_specific_multiangle_evidence.csv", show_col_types = FALSE)
sym_disc <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(deg_full$ensembl_id), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE) %>% filter(!is.na(SYMBOL))

## (A) candidates
cand <- triangulation %>% filter(n_angles >= 2, has_expr) %>% select(sex, gene, tier, n_families, n_angles) %>%
  left_join(sym_disc %>% group_by(SYMBOL) %>% slice(1) %>% ungroup(), by = c("gene" = "SYMBOL")) %>% rename(ensembl_id = ENSEMBL) %>%
  left_join(deg_full %>% select(sex, ensembl_id, disc_logFC = logFC_response, disc_p = p_response), by = c("sex", "ensembl_id"))
cand_tab <- bind_rows(lapply(c("female", "male"), function(s) {
  o <- setdiff(c("female", "male"), s)
  cand %>% filter(sex == s) %>%
    left_join(ext[[s]] %>% rename(ext_logFC = logFC, ext_p = p), by = "ensembl_id") %>%
    left_join(ext[[o]] %>% rename(ext_otherSex_logFC = logFC, ext_otherSex_p = p), by = "ensembl_id")
})) %>%
  mutate(ext_p_one_sided = ifelse(is.na(ext_logFC), NA, ifelse(sign(ext_logFC) == sign(disc_logFC), ext_p / 2, 1 - ext_p / 2)),
         call = case_when(is.na(ext_logFC) ~ "not measured on GPL570 / filtered",
                          ext_p_one_sided < 0.05 ~ "replicated (same direction, one-sided p<0.05)",
                          sign(ext_logFC) == sign(disc_logFC) ~ "same direction, n.s.",
                          TRUE ~ "reversed direction")) %>%
  arrange(sex, desc(n_families), desc(n_angles))
write_csv(cand_tab, file.path(out_tab, "Table51b_candidate_external_replication.csv"))
cat("\n[5A] Script-19 candidates in GSE15258 (same inferred sex):\n")
print(cand_tab %>% count(sex, call) %>% as.data.frame())

## Signed signature score per sample: mean z(up genes) - mean z(down genes), z within sex.
sig_score <- function(sig, sex_label) {
  idx <- keep$sex == sex_label
  g <- intersect(sig$ensembl_id, rownames(gexpr))
  z <- zrow(gexpr[g, keep$gsm[idx], drop = FALSE])
  w <- sign(sig$logFC[match(g, sig$ensembl_id)])
  colMeans(z * w, na.rm = TRUE)
}
auroc <- function(score, sex_label) {
  y <- keep$responder[keep$sex == sex_label]
  r <- roc(factor(y, levels = c("non", "resp")), score, direction = "<", quiet = TRUE)
  ci <- as.numeric(ci.auc(r))
  c(auroc = as.numeric(r$auc), ci_lo = ci[1], ci_hi = ci[3])
}
sign_agree <- function(sig, target) {
  j <- inner_join(sig %>% select(ensembl_id, a = logFC), target %>% select(ensembl_id, b = logFC), by = "ensembl_id")
  c(n_genes = nrow(j), frac_same_sign = mean(sign(j$a) == sign(j$b)), spearman_rho = suppressWarnings(cor(j$a, j$b, method = "spearman")))
}

signatures <- list(
  top200 = lapply(c(female = "female", male = "male"), function(s)
    deg_full %>% filter(sex == s) %>% slice_min(p_response, n = N_TOP, with_ties = FALSE) %>% transmute(ensembl_id, logFC = logFC_response)),
  candidates = lapply(c(female = "female", male = "male"), function(s)
    cand %>% filter(sex == s, !is.na(disc_logFC)) %>% transmute(ensembl_id, logFC = disc_logFC))
)

## Permutation null: shuffle GSE15258 response labels within each sex
## (discovery signature held fixed), recompute agreement and AUROC.
perm_labels <- function(seed) { set.seed(seed); lab <- keep$responder; for (s in c("female", "male")) { i <- keep$sex == s; lab[i] <- sample(lab[i]) }; lab }
null <- bind_rows(mclapply(seq_len(N_PERM), function(b) {
  lab <- perm_labels(23000 + b)
  fits <- list(female = fit_sex("female", lab), male = fit_sex("male", lab))
  bind_rows(lapply(names(signatures), function(nm) bind_rows(lapply(c("female", "male"), function(s) bind_rows(lapply(c("female", "male"), function(t) {
    sa <- sign_agree(signatures[[nm]][[s]], fits[[t]])
    y <- lab[keep$sex == t]
    a <- as.numeric(roc(factor(y, levels = c("non", "resp")), sig_score(signatures[[nm]][[s]], t), direction = "<", quiet = TRUE)$auc)
    tibble(perm = b, signature = nm, signature_sex = s, target_sex = t, frac_same_sign = sa[["frac_same_sign"]], auroc = a)
  }))))))
}, mc.cores = N_CORES, mc.set.seed = FALSE))
write_csv(null, file.path(out_tab, "Table51d_permutation_null_external.csv"))

obs <- bind_rows(lapply(names(signatures), function(nm) bind_rows(lapply(c("female", "male"), function(s) bind_rows(lapply(c("female", "male"), function(t) {
  sa <- sign_agree(signatures[[nm]][[s]], ext[[t]])
  au <- auroc(sig_score(signatures[[nm]][[s]], t), t)
  nl <- null %>% filter(signature == nm, signature_sex == s, target_sex == t)
  tibble(signature = nm, signature_sex = s, target_sex = t, comparison = ifelse(s == t, "same sex", "other sex"),
         n_genes_matched = sa[["n_genes"]], frac_same_sign = sa[["frac_same_sign"]], spearman_rho = sa[["spearman_rho"]],
         null_mean_frac = mean(nl$frac_same_sign), p_perm_frac = (1 + sum(nl$frac_same_sign >= sa[["frac_same_sign"]])) / (1 + N_PERM),
         auroc = au[["auroc"]], auroc_ci_lo = au[["ci_lo"]], auroc_ci_hi = au[["ci_hi"]],
         p_perm_auroc = (1 + sum(nl$auroc >= au[["auroc"]])) / (1 + N_PERM))
}))))))
write_csv(obs, file.path(out_tab, "Table51c_signature_external_replication.csv"))
cat("\n[5B/5C] Discovery signatures applied to GSE15258 (sign agreement + AUROC, permutation-calibrated):\n")
print(obs %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% as.data.frame())

## ===========================================================================
## 6. Figures (Frontiers in Immunology grayscale spec)
##   Figure 16: sex inference (XIST vs Y-gene expression)
##   Figure 17: external AUROC of discovery signatures, same vs other sex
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

p16 <- ggplot(meta %>% mutate(sex_lab = coalesce(sex, "ambiguous (excluded)")), aes(xist, ychr, fill = sex_lab)) +
  geom_point(shape = 21, size = 2.4, color = "black") +
  scale_fill_manual(values = c(female = "white", male = "grey20", `ambiguous (excluded)` = "grey60")) +
  labs(x = "XIST expression (mean log2, 4 probes)", y = "Y-chromosome genes (mean log2, 4 genes)", fill = "Inferred sex") +
  theme_frontiers
save_frontiers_fig(p16, file.path(out_fig, "Figure16_GSE15258_sex_inference.jpg"), height_cm = 12, width_cm = 12)

p17 <- ggplot(obs %>% mutate(signature = recode(signature, top200 = "Discovery top-200 genes", candidates = "Script-19 candidates"),
                             signature_sex = paste(tools::toTitleCase(signature_sex), "signature"),
                             target_sex = paste("GSE15258", target_sex)),
              aes(x = auroc, y = target_sex, xmin = auroc_ci_lo, xmax = auroc_ci_hi, shape = comparison)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  geom_errorbar(width = 0.2, orientation = "y") +
  geom_point(size = 2.8, fill = "grey20") +
  scale_shape_manual(values = c("same sex" = 16, "other sex" = 1)) +
  facet_grid(signature ~ signature_sex) +
  labs(x = "External AUROC for response (95% CI)", y = NULL, shape = NULL) +
  theme_frontiers
save_frontiers_fig(p17, file.path(out_fig, "Figure17_GSE15258_external_signature_AUROC.jpg"), height_cm = 11)

cat(sprintf("\nOutputs: %s/Table51{,b,c,d,e}_*.csv, %s/Figure16-17_*.jpg\n", out_tab, out_fig))
cat("=== Script 23 (GSE15258 external replication) complete ===\n")
