#!/usr/bin/env Rscript
# Script 19: sex-specific multi-omics biomarker TRIANGULATION.
#
# Aim: nominate sex-specific candidate multi-omics biomarkers of anti-TNF
# response by asking, gene by gene and separately per sex, how many
# DIFFERENT analytical angles already run in this project point at it. No
# new model is fitted -- this script only reads existing on-disk result
# tables and lines them up. Seven evidence angles (E1-E7), per sex:
#
#   E1 genome-wide DEG      gene in script 05's top-200 DEG for this sex
#   E2 genome-wide DMP      gene has >=1 CpG in script 05's top-200 DMP for this sex
#   E3 DIABLO response      gene (or one of its CpGs) in script 11's drug-pooled response panel
#   E4 DIABLO drug x sex    gene (or one of its CpGs) in script 08's ADA or ETN panel
#   E5 SNF structure        gene (or one of its CpGs) in 07c's top-25 NMI (either drug)
#                           -- the only RESPONSE-BLIND angle
#   E6 cross-omic coupling  gene has a canonical-direction gene<->CpG pair with
#                           expr_p < 0.05 AND meth_p < 0.05 (scripts 15/18)
#   E7 sex heterogeneity    gene's expression-response effect is nominal in
#                           this sex (p < 0.05) AND differs from the other
#                           sex's (z-test on the two per-sex limma effects,
#                           p_sex_diff < 0.05) -- genome-wide, all 18,146 genes
#
# A gene is "multi-omic" if its support spans BOTH the expression and the
# methylation layer, and "sex-specific" if no angle supports it in the
# other sex.
#
# IMPORTANT NON-INDEPENDENCE CAVEAT: E1-E4 and E6 are all supervised on the
# SAME patients' response labels; agreement among them is partly expected
# and is NOT independent validation. Only E5 (response-blind) and E7 (a
# between-sex contrast) add genuinely different information. The evidence
# score is a prioritisation device for hypothesis generation -- the
# leakage-safe AUROCs (Table36) remain the only performance evidence, and
# none of the response panels exceeds chance at this n.
#
# E7 approximation: per-sex SEs are back-derived from script 05's logFC and
# two-sided p (se = |logFC| / qnorm(1 - p/2)), i.e. a normal approximation
# to limma's moderated t. Methylation has no E7 counterpart because the
# genome-wide per-CpG table (Table4) is not kept on disk (gitignored size).

suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

set.seed(1)
out_tab <- "analyses/08_sex_specific_triangulation/results/tables"
out_fig <- "analyses/08_sex_specific_triangulation/results/figures"
dir.create(out_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(out_fig, showWarnings = FALSE, recursive = TRUE)

cat("\n===== Script 19: sex-specific multi-angle biomarker triangulation =====\n")

s5 <- "analyses/data_preparation/results/script5"
a1 <- "analyses/01_female_male_adalimumab/results/tables"
a2 <- "analyses/02_female_male_etanercept/results/tables"
x7 <- "analyses/07_cross_analysis_summary/results/tables"

deg_full  <- read_csv(file.path(s5, "Table3_response_driven_DEG_full.csv"), show_col_types = FALSE)
deg_top   <- read_csv(file.path(s5, "Table3b_response_driven_DEG_top200.csv"), show_col_types = FALSE)
dmp_top   <- read_csv(file.path(s5, "Table4b_response_driven_DMP_top200.csv"), show_col_types = FALSE)
resp_pan  <- bind_rows(read_csv("analyses/05_female_response/results/tables/Table35_diablo_panel_female.csv", show_col_types = FALSE),
                       read_csv("analyses/06_male_response/results/tables/Table35_diablo_panel_male.csv", show_col_types = FALSE))
ds_expr   <- bind_rows(read_csv(file.path(a1, "Table30_diablo_panel_adalimumab_ANNOTATED_expression.csv"), show_col_types = FALSE),
                       read_csv(file.path(a2, "Table30_diablo_panel_etanercept_ANNOTATED_expression.csv"), show_col_types = FALSE))
ds_meth   <- bind_rows(read_csv(file.path(a1, "Table30_diablo_panel_adalimumab_ANNOTATED_methylation.csv"), show_col_types = FALSE),
                       read_csv(file.path(a2, "Table30_diablo_panel_etanercept_ANNOTATED_methylation.csv"), show_col_types = FALSE))
snf_expr  <- bind_rows(read_csv(file.path(a1, "Table_SNFjoint_biomarker_ranking_transcriptomics_adalimumab.csv"), show_col_types = FALSE),
                       read_csv(file.path(a2, "Table_SNFjoint_biomarker_ranking_transcriptomics_etanercept.csv"), show_col_types = FALSE))
snf_meth  <- bind_rows(read_csv(file.path(a1, "Table_SNFjoint_biomarker_ranking_methylation_adalimumab.csv"), show_col_types = FALSE),
                       read_csv(file.path(a2, "Table_SNFjoint_biomarker_ranking_methylation_etanercept.csv"), show_col_types = FALSE))
conc      <- bind_rows(read_csv(file.path(x7, "Table45_gene_cpg_concordance_male_female_response.csv"), show_col_types = FALSE),
                       read_csv(file.path(x7, "Table42_gene_cpg_concordance_male_female_ETN.csv"), show_col_types = FALSE) %>% select(-drug))

## Ensembl -> symbol, one symbol per Ensembl ID (first hit, same as script 18).
sym_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(deg_full$ensembl_id),
                                                  keytype = "ENSEMBL", columns = "SYMBOL")) %>%
  distinct(ENSEMBL, .keep_all = TRUE) %>% filter(!is.na(SYMBOL))

## CpG -> gene for the response-panel CpGs (Table35 carries raw probe IDs only).
panel_cpgs <- resp_pan %>% filter(view == "methylation") %>% pull(feature) %>% unique()
cpg_gene <- read_csv("analyses/data_preparation/results/script4/Table2_cpg_gene_annotation.csv",
                     col_select = c(CpG, Gene), show_col_types = FALSE) %>%
  filter(CpG %in% panel_cpgs, !is.na(Gene)) %>% distinct()

## Multi-gene annotations ("A;B") count toward every gene they name.
split_genes <- function(df, col = "gene") {
  df %>% filter(!is.na(.data[[col]]), .data[[col]] != "") %>%
    separate_rows(all_of(col), sep = ";") %>% filter(.data[[col]] != "")
}

## ---------------------------------------------------------------------
## E7: genome-wide sex heterogeneity of the expression-response effect
## ---------------------------------------------------------------------
het <- deg_full %>%
  mutate(z = sign(logFC_response) * qnorm(1 - p_response / 2),
         se = ifelse(abs(z) > 0, abs(logFC_response) / abs(z), NA_real_)) %>%
  select(sex, ensembl_id, logFC_response, p_response, se) %>%
  pivot_wider(names_from = sex, values_from = c(logFC_response, p_response, se)) %>%
  mutate(z_sex_diff = (logFC_response_female - logFC_response_male) / sqrt(se_female^2 + se_male^2),
         p_sex_diff = 2 * pnorm(-abs(z_sex_diff)),
         fdr_sex_diff = p.adjust(p_sex_diff, method = "BH"),
         pattern = case_when(
           p_response_female < 0.05 & p_response_male < 0.05 & sign(logFC_response_female) == sign(logFC_response_male) ~ "shared (same direction)",
           p_response_female < 0.05 & p_response_male < 0.05 ~ "opposite direction",
           p_response_female < 0.05 & p_sex_diff < 0.05 ~ "female-specific",
           p_response_male < 0.05 & p_sex_diff < 0.05 ~ "male-specific",
           TRUE ~ "not sex-differential")) %>%
  left_join(sym_map, by = c("ensembl_id" = "ENSEMBL")) %>%
  arrange(p_sex_diff)
write_csv(het, file.path(out_tab, "Table47c_genomewide_sex_heterogeneity_expression.csv"))

cat(sprintf("[E7] %d genes tested; p_sex_diff<0.05: %d (%.1f%%, ~5%% expected under null); FDR<0.1: %d\n",
            nrow(het), sum(het$p_sex_diff < 0.05, na.rm = TRUE), 100 * mean(het$p_sex_diff < 0.05, na.rm = TRUE),
            sum(het$fdr_sex_diff < 0.1, na.rm = TRUE)))
print(count(het, pattern))

e7 <- bind_rows(
  het %>% filter(pattern %in% c("female-specific", "opposite direction"), p_response_female < 0.05) %>% transmute(sex = "female", gene = SYMBOL),
  het %>% filter(pattern %in% c("male-specific", "opposite direction"), p_response_male < 0.05) %>% transmute(sex = "male", gene = SYMBOL)
) %>% filter(!is.na(gene)) %>% mutate(angle = "E7_sex_heterogeneity", layer = "expression")

## ---------------------------------------------------------------------
## E1-E6: gene-level evidence rows (sex, gene, angle, layer)
## ---------------------------------------------------------------------
e1 <- deg_top %>% left_join(sym_map, by = c("ensembl_id" = "ENSEMBL")) %>%
  transmute(sex, gene = SYMBOL, angle = "E1_genomewide_DEG", layer = "expression") %>% filter(!is.na(gene))
e2 <- dmp_top %>% transmute(sex, gene = Gene, angle = "E2_genomewide_DMP", layer = "methylation") %>% split_genes()
e3 <- bind_rows(
  resp_pan %>% filter(view == "expression") %>% left_join(sym_map, by = c("feature" = "ENSEMBL")) %>%
    transmute(sex, gene = SYMBOL, layer = "expression"),
  resp_pan %>% filter(view == "methylation") %>% inner_join(cpg_gene, by = c("feature" = "CpG"), relationship = "many-to-many") %>%
    transmute(sex, gene = Gene, layer = "methylation")
) %>% mutate(angle = "E3_DIABLO_response") %>% split_genes()
e4 <- bind_rows(
  ds_expr %>% transmute(sex, gene = gene_symbol, layer = "expression"),
  ds_meth %>% transmute(sex, gene = gene_symbol, layer = "methylation")
) %>% mutate(angle = "E4_DIABLO_drug_x_sex") %>% split_genes()
e5 <- bind_rows(
  snf_expr %>% filter(nmi_rank <= 25) %>% transmute(sex, gene = gene_symbol, layer = "expression"),
  snf_meth %>% filter(nmi_rank <= 25) %>% transmute(sex, gene = gene_symbol, layer = "methylation")
) %>% mutate(angle = "E5_SNF_structure") %>% split_genes()
e6 <- conc %>% filter(grepl("^concordant", biological_pattern), expr_p < 0.05, meth_p < 0.05) %>%
  transmute(sex, gene = SYMBOL, angle = "E6_crossomic_coupling", layer = "both")

evidence <- bind_rows(e1, e2, e3, e4, e5, e6, e7) %>% distinct(sex, gene, angle, layer)

angle_levels <- c("E1_genomewide_DEG", "E2_genomewide_DMP", "E3_DIABLO_response", "E4_DIABLO_drug_x_sex",
                  "E5_SNF_structure", "E6_crossomic_coupling", "E7_sex_heterogeneity")

gene_summary <- evidence %>%
  group_by(sex, gene) %>%
  summarise(n_angles = n_distinct(angle),
            angles = paste(sort(unique(angle)), collapse = "; "),
            ## Angle FAMILIES collapse the non-independent supervised angles
            ## into one: supervised-response (E1-E4, E6), response-blind
            ## structure (E5), between-sex contrast (E7).
            n_families = n_distinct(case_when(angle == "E5_SNF_structure" ~ "structure",
                                              angle == "E7_sex_heterogeneity" ~ "sex_contrast",
                                              TRUE ~ "supervised_response")),
            has_expr = any(layer %in% c("expression", "both")),
            has_meth = any(layer %in% c("methylation", "both")),
            .groups = "drop") %>%
  mutate(multi_omic = has_expr & has_meth)

other_sex <- gene_summary %>% transmute(sex = ifelse(sex == "female", "male", "female"), gene,
                                        n_angles_other_sex = n_angles, angles_other_sex = angles)

het_sym <- het %>% filter(!is.na(SYMBOL)) %>% distinct(SYMBOL, .keep_all = TRUE) %>%
  select(SYMBOL, logFC_response_female, p_response_female, logFC_response_male, p_response_male, p_sex_diff, pattern)

triangulation <- gene_summary %>%
  left_join(other_sex, by = c("sex", "gene")) %>%
  mutate(n_angles_other_sex = coalesce(n_angles_other_sex, 0L),
         sex_specificity = ifelse(n_angles_other_sex == 0, "sex-specific", "supported in both sexes"),
         tier = case_when(
           n_angles >= 3 & multi_omic ~ "Tier 1: >=3 angles, both omic layers",
           n_angles >= 2 & multi_omic ~ "Tier 2: 2 angles, both omic layers",
           n_angles >= 2 ~ "Tier 3: >=2 angles, one omic layer",
           TRUE ~ "single angle")) %>%
  left_join(het_sym, by = c("gene" = "SYMBOL")) %>%
  arrange(sex, desc(n_families), desc(n_angles), desc(multi_omic), p_sex_diff)

write_csv(triangulation, file.path(out_tab, "Table47_sex_specific_multiangle_evidence.csv"))

candidates <- triangulation %>% filter(n_angles >= 2) %>%
  select(sex, gene, tier, n_families, n_angles, angles, multi_omic, sex_specificity, angles_other_sex,
         logFC_response_female, p_response_female, logFC_response_male, p_response_male, p_sex_diff, pattern)
write_csv(candidates, file.path(out_tab, "Table47b_sex_specific_candidate_shortlist.csv"))

cat(sprintf("\n[E1-E7] %d sex x gene rows with >=1 angle; %d with >=2 angles.\n", nrow(triangulation), nrow(candidates)))
print(count(triangulation, sex, tier))
cat("\nTop candidates per sex (>=2 angles):\n")
print(candidates %>% group_by(sex) %>% slice_head(n = 15) %>% ungroup() %>%
        select(sex, gene, n_families, n_angles, multi_omic, sex_specificity, angles) %>% as.data.frame(), right = FALSE)
cat("\nCross-family candidates (supported by >=2 independent angle families):\n")
print(candidates %>% filter(n_families >= 2) %>% count(sex, n_families))

## ===========================================================================
## Figure 11: evidence matrix (gene x angle), top candidates per sex.
## Same Frontiers in Immunology grayscale spec as scripts 12/15/18.
## ===========================================================================
FIG_DPI <- 600
FIG_WIDTH_CM <- 18
save_frontiers_fig <- function(plot, path, height_cm, width_cm = FIG_WIDTH_CM) {
  ggsave(path, plot, width = width_cm, height = height_cm, units = "cm", dpi = FIG_DPI, bg = "white")
}
theme_frontiers <- theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 8),
    axis.text.x = element_text(angle = 40, hjust = 1),
    axis.title = element_text(color = "black", face = "bold"),
    strip.background = element_rect(fill = "grey85", color = "black"),
    strip.text = element_text(color = "black", face = "bold", size = 9),
    legend.position = "bottom",
    legend.text = element_text(size = 8.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

top_fig <- candidates %>% group_by(sex) %>% slice_head(n = 15) %>% ungroup() %>%
  mutate(gene_label = paste0(gene, ifelse(multi_omic, " †", ""), ifelse(sex_specificity == "sex-specific", "", " (both)")))
fig_df <- evidence %>% semi_join(top_fig, by = c("sex", "gene")) %>% distinct(sex, gene, angle) %>%
  left_join(top_fig %>% select(sex, gene, gene_label, n_angles), by = c("sex", "gene")) %>%
  mutate(angle = factor(sub("^E[0-9]_", "", angle), levels = sub("^E[0-9]_", "", angle_levels)),
         sex = paste0(tools::toTitleCase(sex), " candidates"),
         gene_label = reorder(paste(sex, gene_label, sep = "__"), n_angles))

p11 <- ggplot(fig_df, aes(x = angle, y = gene_label)) +
  geom_tile(fill = "grey20", color = "white", linewidth = 0.8) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(labels = function(x) sub("^.*__", "", x)) +
  facet_wrap(~ sex, scales = "free_y") +
  labs(x = "Evidence angle", y = NULL) +
  theme_frontiers
if (nrow(fig_df) > 0) {
  save_frontiers_fig(p11, file.path(out_fig, "Figure11_sex_specific_multiangle_evidence.jpg"),
                     height_cm = max(10, 0.45 * max(table(top_fig$sex)) + 6))
}

cat(sprintf("\nOutputs: %s/Table47{,b,c}_*.csv, %s/Figure11_sex_specific_multiangle_evidence.jpg\n", out_tab, out_fig))
cat("=== Script 19 (sex-specific multi-angle triangulation) complete ===\n")
