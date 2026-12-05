#!/usr/bin/env Rscript
# Script 24b: per-sex, per-gene response profile of the 39 cross-omics genes.
#
# Follow-up to script 24 (run that first: this reads its EpiDISH fractions
# and linked-CpG table). Script 24 asked whether the 39 genes predict
# response as a SET; this script asks, gene by gene and separately in women
# and men, WHICH genes differ at baseline between later responders and
# non-responders, in which layer, in which cell type, and under which drug.
#
# All samples are PRE-TREATMENT (one per patient, GSE138746/GSE138653), so
# "response" here means: baseline level in patients who later responded
# (EULAR good/moderate) vs those who did not. No on-treatment change can be
# measured in this cohort.
#
# Layers, per sex:
#   PBMC expression     ~ drug + age + cellPC1 + cellPC2 + responder
#   CD14 expression     ~ drug + age + responder   (sorted cells)
#   CD4 expression      ~ drug + age + responder   (sorted cells)
#   PBMC methylation    gene score (script 24 core CpGs), same model as PBMC
# each (a) drugs pooled, with drug as covariate, and (b) within adalimumab
# and within etanercept separately (descriptive; n = 10-29 per cell).
# limma with a genome-wide (or 25k-gene promoter-score) moderation prior.
#
# Multiple testing, per layer x sex (drugs pooled): BH within the 39, and a
# label-permutation Westfall-Young minP FWER (response shuffled within
# drug, 1000x; N_PERM env var). A gene is called a per-sex "response gene"
# at minP FWER < 0.05, "suggestive" at FWER < 0.2 or at nominal p < 0.05
# with the same sign under both drugs. Nominal hits alone are expected by
# chance (about 2 of 39 per layer).

suppressMessages({
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(2402)
base_dir <- "analyses/13_cross_omics_39_response"
out_tab <- file.path(base_dir, "results/tables")
out_fig <- file.path(base_dir, "results/figures")
N_PERM <- as.integer(Sys.getenv("N_PERM", "1000"))

cat("\n===== Script 24b: per-sex, per-gene response profile of the 39 genes =====\n")

g39 <- read_csv("CROSS_OMICS_39_BIOMARKERS.csv", show_col_types = FALSE) %>%
  mutate(MHC = as.logical(toupper(as.character(MHC))))
matching <- readRDS("data/processed/patient_matching_master.rds")
rna <- lapply(c(PBMC = "PBMC", CD14 = "CD14", CD4 = "CD4"), function(ct) readRDS(sprintf("data/processed/rnaseq_qc_%s.rds", ct))$logcpm)
cf12 <- read_csv(file.path(out_tab, "Table51a_epidish_cent12CT_fractions.csv"), show_col_types = FALSE)
links <- read_csv(file.path(out_tab, "Table51c_linked_cpgs_per_gene.csv"), show_col_types = FALSE)
cpg_anno <- readRDS("data/processed/methylation_cpg_annotation.rds")

## Same cohort, cell PCs and responder coding as script 24.
cohort <- matching %>% filter(!is.na(RNA_sample_PBMC), !is.na(methylation_sample), patient_id %in% colnames(rna$PBMC))
stopifnot(all(cohort$response %in% c("good", "moderate", "no")), setequal(cohort$patient_id, cf12$patient_id))
lineage <- cf12 %>% transmute(patient_id, CD4T = CD4Tnv + CD4Tmem + Treg, CD8T = CD8Tnv + CD8Tmem, B = Bnv + Bmem,
                              NK, Mono, Gran = Neu + Eos + Baso)
pcs <- prcomp(as.matrix(lineage[, -1]), center = TRUE, scale. = TRUE)$x
meta_all <- cohort %>% transmute(patient_id,
                                 sex = factor(ifelse(sex == "f", "female", "male"), levels = c("female", "male")),
                                 responder = factor(ifelse(response == "no", "non", "resp"), levels = c("non", "resp")),
                                 response3 = response, drug = factor(treatment), age) %>%
  mutate(cellPC1 = pcs[match(patient_id, lineage$patient_id), 1], cellPC2 = pcs[match(patient_id, lineage$patient_id), 2])

## Gene maps per RNA layer
map_layer <- function(M) {
  sm <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(M), keytype = "ENSEMBL", columns = "SYMBOL")) %>%
    filter(!is.na(SYMBOL)) %>% distinct(ENSEMBL, .keep_all = TRUE)
  sm %>% filter(SYMBOL %in% g39$gene) %>% distinct(SYMBOL, .keep_all = TRUE)
}
maps <- lapply(rna, map_layer)

## Methylation gene scores: script 24 core CpGs for the 39 (DMR CpGs, else
## promoter, else MR CpG) + promoter score of every gene as moderation background.
meth <- readRDS("data/processed/methylation_qc.rds")$mvalue[, cohort$patient_id]
impute_rows <- function(M) {
  na <- which(is.na(M), arr.ind = TRUE)
  if (nrow(na) > 0) M[na] <- rowMeans(M, na.rm = TRUE)[na[, 1]]
  M[rowSums(is.na(M)) == 0, , drop = FALSE]
}
autosomal <- cpg_anno %>% distinct(CpG, Chromosome) %>% filter(!Chromosome %in% c("chrX", "chrY"), CpG %in% rownames(meth)) %>% pull(CpG)
prom <- cpg_anno %>% filter(Region %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"), CpG %in% autosomal, !is.na(Gene)) %>% distinct(CpG, Gene)
prom_M <- impute_rows(meth[unique(prom$CpG), ])
prom <- prom %>% filter(CpG %in% rownames(prom_M))
gscore <- rowsum(prom_M[prom$CpG, ], prom$Gene)
gscore <- gscore / as.vector(table(prom$Gene)[rownames(gscore)])
core <- links %>% group_by(gene) %>%
  summarise(cpgs = list(if (any(grepl("^DMR", link))) unique(CpG[grepl("^DMR", link)])
                        else if (any(link == "promoter")) unique(CpG[link == "promoter"]) else unique(CpG[link == "MR_cpg"])), .groups = "drop")
core_M <- impute_rows(meth[unique(unlist(core$cpgs)), ])
score39 <- t(sapply(setNames(core$cpgs, core$gene), function(cp) colMeans(core_M[intersect(cp, rownames(core_M)), , drop = FALSE])))
gscore <- rbind(gscore[!rownames(gscore) %in% rownames(score39), ], score39)
rm(meth, prom_M, core_M); invisible(gc())

layers <- list(
  PBMC_expression = list(Y = rna$PBMC, feats = maps$PBMC$ENSEMBL, genes = maps$PBMC$SYMBOL, covars = "age + cellPC1 + cellPC2"),
  CD14_expression = list(Y = rna$CD14, feats = maps$CD14$ENSEMBL, genes = maps$CD14$SYMBOL, covars = "age"),
  CD4_expression = list(Y = rna$CD4, feats = maps$CD4$ENSEMBL, genes = maps$CD4$SYMBOL, covars = "age"),
  PBMC_methylation = list(Y = gscore, feats = intersect(g39$gene, rownames(gscore)), genes = intersect(g39$gene, rownames(gscore)),
                          covars = "age + cellPC1 + cellPC2"))
for (l in names(layers)) cat(sprintf("[map] %-17s %d/39 genes\n", l, length(layers[[l]]$feats)))

fit_one <- function(L, sx, dr, resp = NULL) {
  d <- meta_all %>% filter(sex == sx, patient_id %in% colnames(L$Y))
  if (!is.null(resp)) d$responder <- resp[match(d$patient_id, meta_all$patient_id)]
  if (dr != "both") d <- d %>% filter(drug == dr)
  covars <- if (dr == "both") paste("drug +", L$covars) else L$covars
  X <- model.matrix(as.formula(paste("~", covars, "+ responder")), data = d)
  fit <- eBayes(lmFit(L$Y[, d$patient_id], X))
  if (!is.null(resp)) return(fit$p.value[L$feats, "responderresp"])
  tt <- topTable(fit, coef = "responderresp", number = Inf, sort.by = "none", confint = TRUE)[L$feats, ]
  tibble(gene = L$genes, sex = sx, drug = dr, n = nrow(d), n_resp = sum(d$responder == "resp"),
         logFC = tt$logFC, CI.L = tt$CI.L, CI.R = tt$CI.R, p = tt$P.Value)
}

## ---------------------------------------------------------------------
## 1. Effects: layer x sex x drug (both / Adalimumab / Etanercept)
## ---------------------------------------------------------------------
grid <- expand.grid(layer = names(layers), sex = c("female", "male"), drug = c("both", "Adalimumab", "Etanercept"), stringsAsFactors = FALSE)
eff <- bind_rows(lapply(seq_len(nrow(grid)), function(i) fit_one(layers[[grid$layer[i]]], grid$sex[i], grid$drug[i]) %>% mutate(layer = grid$layer[i]))) %>%
  group_by(layer, sex, drug) %>% mutate(fdr39 = p.adjust(p, "BH")) %>% ungroup()

## ---------------------------------------------------------------------
## 2. Permutation minP FWER per layer x sex (drugs pooled). The prior uses
##    the 39 + 3000 random background features; labels shuffled within drug.
## ---------------------------------------------------------------------
perm_resp <- function(seed) {
  set.seed(seed); r <- as.character(meta_all$responder)
  for (g in split(seq_len(nrow(meta_all)), interaction(meta_all$sex, meta_all$drug, drop = TRUE))) r[g] <- sample(r[g])
  factor(r, levels = c("non", "resp"))
}
layers_perm <- lapply(layers, function(L) {
  set.seed(2403); L$Y <- L$Y[unique(c(L$feats, sample(setdiff(rownames(L$Y), L$feats), 3000))), ]; L
})
cat(sprintf("[perm] %d label permutations x 4 layers x 2 sexes...\n", N_PERM))
perm <- bind_rows(lapply(names(layers_perm), function(l) bind_rows(lapply(c("female", "male"), function(sx) {
  L <- layers_perm[[l]]
  obs <- fit_one(L, sx, "both", meta_all$responder)
  null_min <- vapply(seq_len(N_PERM), function(b) min(fit_one(L, sx, "both", perm_resp(24100 + b))), numeric(1))
  tibble(layer = l, sex = sx, gene = L$genes, p_prior_bg = obs,
         fwer_minP = vapply(obs, function(x) (1 + sum(null_min <= x)) / (1 + N_PERM), numeric(1)))
}))))

## ---------------------------------------------------------------------
## 3. Per-sex verdict per gene
## ---------------------------------------------------------------------
wide <- eff %>% select(layer, sex, drug, gene, logFC, p) %>%
  pivot_wider(names_from = drug, values_from = c(logFC, p)) %>%
  left_join(eff %>% filter(drug == "both") %>% select(layer, sex, gene, fdr39, CI.L, CI.R, n, n_resp), by = c("layer", "sex", "gene")) %>%
  left_join(perm %>% select(layer, sex, gene, fwer_minP), by = c("layer", "sex", "gene")) %>%
  mutate(same_sign_both_drugs = sign(logFC_Adalimumab) == sign(logFC_Etanercept),
         call = case_when(fwer_minP < 0.05 ~ "response gene (FWER<0.05)",
                          fwer_minP < 0.2 ~ "suggestive (FWER<0.2)",
                          p_both < 0.05 & same_sign_both_drugs ~ "suggestive (p<0.05, both drugs agree)",
                          p_both < 0.05 ~ "nominal only (drugs disagree)",
                          TRUE ~ "no evidence"),
         direction_in_responders = ifelse(logFC_both > 0, "higher", "lower")) %>%
  left_join(g39 %>% select(gene, MHC, found_in, logFC_F, logFC_M, DMR_dir_F, DMR_dir_M), by = "gene") %>%
  mutate(RA_expr_dir = ifelse(sex == "female", sign(coalesce(logFC_F, logFC_M)), sign(coalesce(logFC_M, logFC_F))),
         RA_meth_dir = ifelse(sex == "female", coalesce(DMR_dir_F, DMR_dir_M), coalesce(DMR_dir_M, DMR_dir_F)),
         responders_vs_RA = case_when(
           grepl("expression", layer) ~ ifelse(sign(logFC_both) == -RA_expr_dir, "less RA-like", "more RA-like"),
           RA_meth_dir == "hyper" ~ ifelse(logFC_both < 0, "less RA-like", "more RA-like"),
           RA_meth_dir == "hypo" ~ ifelse(logFC_both > 0, "less RA-like", "more RA-like"),
           TRUE ~ NA_character_)) %>%
  select(sex, gene, layer, call, direction_in_responders, responders_vs_RA, logFC_both, CI.L, CI.R, p_both, fdr39, fwer_minP,
         logFC_Adalimumab, p_Adalimumab, logFC_Etanercept, p_Etanercept, same_sign_both_drugs, n, n_resp, MHC, found_in) %>%
  arrange(sex, factor(call, levels = c("response gene (FWER<0.05)", "suggestive (FWER<0.2)", "suggestive (p<0.05, both drugs agree)",
                                       "nominal only (drugs disagree)", "no evidence")), p_both)
write_csv(eff, file.path(out_tab, "Table57a_per_sex_drug_layer_effects_39genes.csv"))
write_csv(wide, file.path(out_tab, "Table57b_per_sex_gene_response_calls.csv"))

## Gene x sex summary: best call over layers
rank_call <- c("response gene (FWER<0.05)" = 1, "suggestive (FWER<0.2)" = 2, "suggestive (p<0.05, both drugs agree)" = 3,
               "nominal only (drugs disagree)" = 4, "no evidence" = 5)
gene_sex <- wide %>% group_by(sex, gene) %>%
  summarise(best_call = names(rank_call)[min(rank_call[call])],
            layers_with_evidence = paste(sprintf("%s (%s, p=%.3g)", layer, direction_in_responders, p_both)[rank_call[call] <= 3], collapse = "; "),
            .groups = "drop") %>%
  left_join(g39 %>% select(gene, MHC, found_in), by = "gene") %>%
  arrange(sex, rank_call[best_call], gene)
write_csv(gene_sex, file.path(out_tab, "Table57c_gene_by_sex_summary.csv"))

show <- function(sx) {
  cat(sprintf("\n----- %s -----\n", toupper(sx)))
  print(wide %>% filter(sex == sx, call != "no evidence") %>%
          transmute(gene, layer, call, resp = direction_in_responders, vs_RA = responders_vs_RA,
                    logFC = signif(logFC_both, 2), p = signif(p_both, 2), FWER = signif(fwer_minP, 2),
                    ADA = sprintf("%+.2f (p=%.2g)", logFC_Adalimumab, p_Adalimumab), ETA = sprintf("%+.2f (p=%.2g)", logFC_Etanercept, p_Etanercept)) %>%
          as.data.frame(), row.names = FALSE)
}
show("female"); show("male")
cat("\nCounts of calls per sex x layer (39 genes; ~2 nominal hits per layer expected by chance):\n")
print(wide %>% count(sex, layer, call) %>% pivot_wider(names_from = call, values_from = n, values_fill = 0) %>% as.data.frame(), row.names = FALSE)

## ---------------------------------------------------------------------
## 4. Figure 17: gene x layer heatmap of signed -log10 p, per sex
## ---------------------------------------------------------------------
theme_frontiers <- theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", face = "bold"),
        strip.background = element_rect(fill = "grey85", color = "black"),
        strip.text = element_text(color = "black", face = "bold", size = 9),
        legend.position = "bottom", legend.text = element_text(size = 8),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
hm <- eff %>% mutate(signed = sign(logFC) * -log10(p),
                     col = factor(paste(sub("_", "\n", layer), ifelse(drug == "both", "pooled", substr(drug, 1, 3)), sep = "\n"),
                                  levels = unlist(lapply(names(layers), function(l) paste(sub("_", "\n", l), c("pooled", "Ada", "Eta"), sep = "\n")))),
                     sex = recode(sex, female = "Female", male = "Male"),
                     star = case_when(p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ ""))
ord <- g39 %>% arrange(MHC, gene) %>% pull(gene)
hm <- hm %>% mutate(gene = factor(gene, levels = rev(ord)))
p17 <- ggplot(hm, aes(col, gene, fill = pmax(pmin(signed, 3), -3))) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = star), size = 2.6, vjust = 0.75) +
  scale_fill_gradient2(low = "grey15", mid = "white", high = "grey15", midpoint = 0, limits = c(-3, 3),
                       breaks = c(-3, 0, 3), labels = c("lower in\nresponders", "0", "higher in\nresponders"),
                       name = "sign x -log10 p") +
  geom_vline(xintercept = c(3.5, 6.5, 9.5), linewidth = 0.4) +
  facet_wrap(~ sex) +
  labs(x = NULL, y = NULL, caption = "* p<0.05, ** p<0.01 (nominal). Shade = strength; use Table57b for direction. Genes ordered non-MHC then MHC.") +
  theme_frontiers + theme(axis.text.x = element_text(size = 5.5, lineheight = 0.85), axis.text.y = element_text(size = 6.5),
                          plot.caption = element_text(size = 7))
ggsave(file.path(out_fig, "Figure17_per_sex_gene_layer_drug_heatmap.jpg"), p17, width = 18, height = 20, units = "cm", dpi = 600, bg = "white")

cat(sprintf("\nOutputs: %s/Table57{a,b,c}_*.csv, %s/Figure17_*.jpg\n", out_tab, out_fig))
cat("=== Script 24b complete ===\n")
