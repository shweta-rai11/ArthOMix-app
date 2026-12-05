#!/usr/bin/env Rscript
# 11_sex_response_interaction_composite.R -- Figure_sex_response_interaction_composite.png
# Rebuilds Figure15_sex_by_response_interaction_pvalue_calibration.jpg and
# Figure15b_formal_vs_approximate_sex_heterogeneity.jpg in house style.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/22_sex_by_response_interaction/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/22_sex_by_response_interaction"
TAB  <- file.path(LIVE, "tables", "script_output")

## -----------------------------------------------------------------------
## Panel A -- observed vs uniform-null QQ, expression (full) + methylation
## (top-10000-of-829002 tail, ranked against the true total N), lambda annotated
## -----------------------------------------------------------------------
calib <- fread(file.path(TAB, "Table50g_interaction_calibration_permutation.csv"))

expr <- fread(file.path(TAB, "Table50_expression_sex_by_response_interaction.csv"), select = "interaction_p")
expr <- expr[order(interaction_p)]
expr[, `:=`(rank = .I, n_total = .N)]
expr[, omic := "Expression"]

meth <- fread(file.path(TAB, "Table50b_methylation_sex_by_response_interaction_top10000.csv"), select = "interaction_p")
meth <- meth[order(interaction_p)]
meth[, `:=`(rank = .I, n_total = calib[omic == "methylation", n_features])]
meth[, omic := "Methylation"]

qq <- rbindlist(list(expr, meth))
qq[, `:=`(obs = -log10(interaction_p), exp = -log10((rank - 0.5) / n_total))]
ymax <- qq[, .(ymax = max(obs, na.rm = TRUE)), by = omic]
lab <- calib[, .(omic = tools::toTitleCase(omic),
                  lab = sprintf("lambda[obs]==%.2f~~lambda[null]==%.2f~~p[perm]==%.3f", obs_lambda, null_mean_lambda, p_perm_frac))]
lab <- merge(lab, ymax, by = "omic")
lab[, `:=`(x = 0.3, y = ymax * 0.92)]

panel_A <- ggplot(qq, aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_point(size = 0.5, alpha = 0.35, colour = "grey20") +
  geom_text(data = lab, aes(x = x, y = y, label = lab), parse = TRUE, hjust = 0, size = TXT * 0.85, colour = "firebrick") +
  facet_wrap(vars(omic), scales = "free") +
  labs(x = expression(Expected~-log[10](italic(p))), y = expression(Observed~-log[10](italic(p))),
       title = "Sex x response interaction: observed vs null p-value calibration (methylation tail = top 10,000 of 829,002 CpGs)") +
  th + ttl_theme

## -----------------------------------------------------------------------
## Panel B -- formal (pooled interaction model, Analysis 11) vs approximate
## (two-group sex-contrast z-test, Analysis 08/09) sex-heterogeneity p-values
## -----------------------------------------------------------------------
formal <- fread(file.path(TAB, "Table50_expression_sex_by_response_interaction.csv"), select = c("ensembl_id", "interaction_p"))
approx <- fread("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/20_triangulation_of_candidate_genes/tables/script_output/Table47c_genomewide_sex_heterogeneity_expression.csv",
                 select = c("ensembl_id", "p_sex_diff"))
agree <- fread(file.path(TAB, "Table50d_agreement_with_script19_approximation.csv"))
m <- merge(formal, approx, by = "ensembl_id")
m[, `:=`(lp_formal = -log10(interaction_p), lp_approx = -log10(p_sex_diff))]
subtitle_txt <- sprintf("Spearman rho(-log10 p) = %.3f | sign agreement = %.1f%% | Jaccard(p<0.05) = %.2f | n = %s genes",
                         agree$spearman_logp, agree$sign_agreement * 100, agree$jaccard_p05, format(agree$n_genes, big.mark = ","))

panel_B <- ggplot(m, aes(lp_approx, lp_formal)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_point(size = 0.5, alpha = 0.25, colour = "grey20") +
  labs(x = expression(Approximate~(sex-contrast~italic(z)*"-test")~-log[10](italic(p))),
       y = expression(Formal~(pooled~sex%*%response~interaction)~-log[10](italic(p))),
       title = "Formal interaction model vs approximate sex-contrast test, genome-wide expression",
       subtitle = subtitle_txt) +
  th + ttl_theme + theme(plot.subtitle = element_text(size = BASE - 1.5, colour = INK))

## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/22_sex_by_response_interaction/figures", "Figure_4.11__Figure_sex_response_interaction_composite.png")
assemble_and_save(list(panel_A, panel_B), c("A", "B"), design = "A\nB", heights = c(1, 1), out_path = out_path)
cat("DONE\n")
