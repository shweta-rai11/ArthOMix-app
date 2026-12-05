#!/usr/bin/env Rscript
# 18_genomewide_pooled_composite.R -- Figure_genomewide_pooled_composite.png
# Rebuilds analysis 18 (genome-wide, sex-pooled SNF + MOFA+ integration) in
# house style. Deliberately excludes the N=500 iCluster exploratory
# sub-analysis (Tables 91-95) -- that hit is self-flagged in the master
# catalog as a noise artifact (fails to replicate at N>=1500 features,
# reads as cell-composition/granulocyte contamination) and is not shown.
#   A) SNF genome-wide pooled cluster composition by sex and by response
#      (Table80b), annotated with the actual observed statistics from
#      Table80: sex_fisher_p, sex_graph_perm_p, resp_fisher_p,
#      resp_graph_perm_p (the task brief's headline numbers of 0.168/0.662
#      do not match this table -- these are the true current values,
#      substituted per the "adapt to real data" instruction)
#   B) MOFA+ variance-explained heatmap, factor x view, genome-wide pooled
#      (Table81)
#   C) MOFA+ factor-level sex/response/interaction significance (Table82,
#      15 factors) -- response and interaction are null throughout
#      (FDR>=0.48 everywhere), but sex_main_fdr for Factor13 (0.016) and
#      Factor15 (0.032) DOES survive FDR<0.05: a real but diffuse
#      genome-wide sex signal unrelated to response, consistent with the
#      catalog's broader finding that methylation splits by sex
#      (73.8% of CpGs FDR<0.05, Table80c) without localizing to genes.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/18_whole_cohort_unsupervised_integration/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/18_whole_cohort_unsupervised_integration"
TAB  <- file.path(LIVE, "tables", "script_output")

## -----------------------------------------------------------------------
## Panel A -- SNF genome-wide pooled cluster composition (sex / response)
## -----------------------------------------------------------------------
mem <- fread(file.path(TAB, "Table80b_SNF_genomewide_pooled_membership.csv"))
smy <- fread(file.path(TAB, "Table80_SNF_genomewide_pooled_summary.csv"))
bySex <- mem[, .(n = .N), by = .(cluster, grp = sex)]; bySex[, metric := "By sex"]
byResp <- mem[, .(n = .N), by = .(cluster, grp = response)]; byResp[, metric := "By response"]
pl <- rbindlist(list(bySex, byResp))
pl[, metric := factor(metric, levels = c("By sex", "By response"))]
pl[, grp := factor(grp, levels = c("female", "male", "no", "moderate", "good"),
                    labels = c("Female", "Male", "No", "Moderate", "Good"))]
lab_a <- sprintf("Sex: Fisher p=%.3f, graph-perm p=%.3f    |    Response: Fisher p=%.3f, graph-perm p=%.3f",
                  smy$sex_fisher_p, smy$sex_graph_perm_p, smy$resp_fisher_p, smy$resp_graph_perm_p)
panel_A <- ggplot(pl, aes(factor(cluster), n, fill = grp)) +
  geom_col(position = "fill", colour = "black", linewidth = 0.25, width = 0.6) +
  facet_wrap(vars(metric)) +
  scale_fill_manual(values = c(Female = "#8E4BA8", Male = "#2E9D5B", No = "#D6604D", Moderate = "#F4C05C", Good = "#4393C3"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Genome-wide pooled SNF cluster", y = "Composition", subtitle = lab_a) + th +
  theme(legend.position = "bottom", legend.margin = margin(t = -6), plot.subtitle = element_text(size = BASE - 1.3, colour = INK))

## -----------------------------------------------------------------------
## Panel B -- MOFA variance-explained, genome-wide pooled
## -----------------------------------------------------------------------
ve <- fread(file.path(TAB, "Table81_MOFA_variance_explained.csv"))
setnames(ve, "view", "factor_id")
ve[, factor := factor(factor_id, levels = paste0("Factor", 1:15))]
vel <- melt(ve, id.vars = "factor", measure.vars = c("expression", "methylation"), variable.name = "view", value.name = "r2")
panel_B <- ggplot(vel, aes(factor, view, fill = r2)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", r2)), size = TXT * 0.68, colour = "grey10") +
  scale_fill_gradient(low = "white", high = "#2166AC", name = expression(R^2~"(%)")) +
  labs(x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = BASE - 2.3), panel.grid = element_blank(),
        legend.key.height = unit(11, "pt"), legend.key.width = unit(11, "pt"))

## -----------------------------------------------------------------------
## Panel C -- MOFA factor-level sex/response/interaction FDR (15 factors)
## -----------------------------------------------------------------------
ia <- fread(file.path(TAB, "Table82_MOFA_factor_sex_response_interaction.csv"))
ia[, fnum := as.integer(sub("Factor", "", factor))]
long <- melt(ia, id.vars = "fnum",
             measure.vars = c("sex_main_fdr", "response_main_fdr", "interaction_fdr_perm"),
             variable.name = "effect", value.name = "fdr")
long[, effect := factor(effect, levels = c("sex_main_fdr", "response_main_fdr", "interaction_fdr_perm"),
                          labels = c("Sex (main effect)", "Response (main effect)", "Sex x Response (interaction)"))]
long[, sig := fdr < 0.05]
panel_C <- ggplot(long, aes(factor(fnum), -log10(fdr), fill = sig)) +
  geom_col(colour = "black", linewidth = 0.2, width = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey30", linewidth = 0.4) +
  facet_wrap(vars(effect), nrow = 1) +
  scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
  labs(x = "Factor", y = expression(-log[10]~"(BH-FDR)"),
       caption = "Dashed = FDR 0.05. Response & interaction null throughout; sex main effect survives FDR at\nFactor13 (FDR=0.016) & Factor15 (FDR=0.032) -- a real, diffuse genome-wide sex signal, not response") +
  th + theme(axis.text.x = element_text(size = BASE - 3), plot.caption = element_text(size = BASE - 3.2, colour = INK, hjust = 0))

## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/18_whole_cohort_unsupervised_integration/figures", "Figure_4.9__Figure_genomewide_pooled_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C), c("A", "B", "C"), design = "A\nB\nC",
                   heights = c(1, 0.85, 0.95), out_path = out_path)
cat("DONE\n")
