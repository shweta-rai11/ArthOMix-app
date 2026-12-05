#!/usr/bin/env Rscript
# 15_SNF_37genes_composite.R -- Figure_SNF_37genes_composite.png
# Rebuilds analysis 15 (SNF on the 37-gene panel, sex-stratified + pooled) in
# house style. No .rds fits needed -- no W (similarity) matrix table exists
# in results/tables/, so panel A is a schematic hub-and-spoke gene network
# (per house_style's allowance for a simple geom_point/geom_segment network
# view) built from the cluster-defining-features table, not a real SNF graph
# layout.
#   A) schematic network: top cluster-defining expression-block genes per
#      sex, linked to whichever cluster they're higher in (Table69) -- the
#      5 genes the catalog calls out as the real driver of both sexes'
#      clusters (HLA-DRB1, AIF1, C6orf136, PRR3, INPP5B) are bolded/flagged
#   B) response (3-level) within cluster, by sex, with each sex's Fisher p
#      annotated directly (Table65c counts + Table65 fisher_p) -- makes the
#      clean null visible: clusters are real (A) but don't track response (B)
#   C) size-matched women-vs-men null test (Table68 draw-level graph_z,
#      Table68b summary): distribution of 1000 size-matched female subsample
#      z-scores vs the observed male z-score
#   D) K x alpha parameter grid, fisher_p heatmap by sex (Table66 grid rows)
#      -- none reach p<0.05 at any setting
#   E) pooled (sex-combined) cluster x response (Table76c + Table76): pooling
#      does not rediscover the sex split either (cluster-vs-sex Fisher
#      p=0.803) nor a response signal (pooled Fisher p=0.115) -- Figure23's
#      source table (Table76/76b/76c) is materially different content from
#      A-D (it's the pooled-cohort analysis, not a stratified one), so it
#      keeps its own panel rather than being dropped.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/26_network_fusion_on_susceptibility_panel/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/26_network_fusion_on_susceptibility_panel"
TAB  <- file.path(LIVE, "tables", "script_output")
COL_SEX <- c(Female = "#8E4BA8", Male = "#2E9D5B")
key_genes <- c("HLA-DRB1", "AIF1", "C6orf136", "PRR3", "INPP5B")

## -----------------------------------------------------------------------
## Panel A -- schematic hub-and-spoke gene network, per sex
## -----------------------------------------------------------------------
feat <- fread(file.path(TAB, "Table69_SNF_cluster_defining_features.csv"))
expr <- feat[block == "expression"]
topN <- expr[order(sex, p), .SD[1:10], by = sex]
topN[, side := ifelse(mean_diff_c1_minus_c2 > 0, "Cluster 1", "Cluster 2")]
topN[, rank_in_side := seq_len(.N), by = .(sex, side)]
topN[, n_side := .N, by = .(sex, side)]
topN[, hub_x := ifelse(side == "Cluster 1", -1.3, 1.3)]
topN[, gy := (rank_in_side - (n_side + 1) / 2) * 0.62]
topN[, gx := hub_x + ifelse(side == "Cluster 1", -1.5, 1.5)]
topN[, key := gene %in% key_genes]
topN[, sex := factor(sex, levels = c("female", "male"), labels = c("Female", "Male"))]
hubs <- unique(topN[, .(sex, side, hub_x)]); hubs[, hub_y := 0]

panel_A <- ggplot() +
  geom_segment(data = topN, aes(x = hub_x, y = 0, xend = gx, yend = gy, colour = key, linewidth = -log10(p)), alpha = 0.8) +
  geom_point(data = hubs, aes(hub_x, hub_y), shape = 21, size = 7, fill = "grey35", colour = "white") +
  geom_point(data = topN, aes(gx, gy, fill = key), shape = 21, size = 3, colour = "grey20", stroke = 0.3) +
  geom_text(data = topN, aes(gx, gy, label = gene, fontface = ifelse(key, "bold", "plain")),
            size = TXT * 0.72, hjust = ifelse(topN$side == "Cluster 1", 1, 0),
            nudge_x = ifelse(topN$side == "Cluster 1", -0.14, 0.14), colour = INK) +
  geom_text(data = hubs, aes(hub_x, hub_y, label = ifelse(side == "Cluster 1", "C1", "C2")),
            size = TXT * 0.8, colour = "white", fontface = "bold") +
  facet_wrap(vars(sex)) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
  scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey80"), guide = "none") +
  scale_linewidth_continuous(range = c(0.25, 1.4), guide = "none") +
  coord_cartesian(xlim = c(-4.6, 4.6), ylim = c(-2.2, 2.2), clip = "off") +
  labs(x = NULL, y = NULL,
       caption = "Schematic gene-cluster linkage from cluster-defining features (Table69); C1/C2 = SNF cluster; bold = the 5 genes driving both sexes' clusters") +
  th + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
             plot.caption = element_text(size = BASE - 3, colour = INK, hjust = 0))

## -----------------------------------------------------------------------
## Panel B -- response within cluster, by sex (the null made visible)
## -----------------------------------------------------------------------
cnt <- fread(file.path(TAB, "Table65c_SNF_cluster_by_drug_response_counts.csv"))
prim <- fread(file.path(TAB, "Table65_SNF_primary_cluster_response_by_sex.csv"))
agg <- cnt[, .(n = sum(n)), by = .(sex, cluster, response)]
agg[, response := factor(response, levels = c("no", "moderate", "good"))]
agg[, sex_lab := factor(sex, levels = c("female", "male"), labels = c("Female", "Male"))]
pann <- prim[, .(sex_lab = factor(sex, levels = c("female", "male"), labels = c("Female", "Male")),
                  lab = sprintf("Fisher p=%.3f", fisher_p))]
panel_B <- ggplot(agg, aes(factor(cluster), n, fill = response)) +
  geom_col(position = "fill", colour = "black", linewidth = 0.25, width = 0.65) +
  geom_text(data = pann, aes(x = 1.5, y = 1.08, label = lab), inherit.aes = FALSE, size = TXT * 0.85, fontface = "bold") +
  facet_wrap(vars(sex_lab)) +
  scale_fill_manual(values = c(no = "#D6604D", moderate = "#F4C05C", good = "#4393C3"), name = "Response") +
  scale_y_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
  coord_cartesian(ylim = c(0, 1.15), clip = "off") +
  labs(x = "SNF cluster", y = "Response composition") + th +
  theme(legend.position = "bottom", legend.margin = margin(t = -6))

## -----------------------------------------------------------------------
## Panel C -- size-matched women vs men (graph z-score) null test
## -----------------------------------------------------------------------
sm  <- fread(file.path(TAB, "Table68_SNF_women_size_matched_to_men.csv"))
smb <- fread(file.path(TAB, "Table68b_SNF_size_matched_summary.csv"))
panel_C <- ggplot(sm, aes(graph_z)) +
  geom_histogram(bins = 40, fill = "#8E4BA8", colour = "white", linewidth = 0.15, alpha = 0.85) +
  geom_vline(xintercept = smb$male_graph_z, colour = "#2E9D5B", linewidth = 0.9, linetype = 2) +
  annotate("text", x = smb$male_graph_z, y = Inf, label = "observed\nmale", colour = "#2E9D5B",
           vjust = 1.2, hjust = -0.1, size = TXT * 0.8, fontface = "bold") +
  labs(x = "Graph z-score (1000 size-matched female subsamples)", y = "Draws",
       caption = sprintf("%.1f%% of size-matched female draws exceed the observed male z (Table68b)", 100 * smb$frac_women_graph_z_above_male)) +
  th + theme(plot.caption = element_text(size = BASE - 3, colour = INK, hjust = 0))

## -----------------------------------------------------------------------
## Panel D -- K x alpha parameter-grid sensitivity, fisher_p by sex
## -----------------------------------------------------------------------
sens <- fread(file.path(TAB, "Table66_SNF_sensitivity_variants.csv"))
grid <- sens[variant == "grid"]
grid[, sex_lab := factor(sex, levels = c("female", "male"), labels = c("Female (12 settings)", "Male (9 settings)"))]
panel_D <- ggplot(grid, aes(factor(alpha), factor(K), fill = fisher_p)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", fisher_p)), size = TXT * 0.78, colour = "grey10") +
  facet_wrap(vars(sex_lab)) +
  scale_fill_gradient(low = "#4393C3", high = "grey95", limits = c(0, 1), name = "Fisher p") +
  labs(x = expression(alpha), y = "K (neighbours)",
       caption = "0/12 (female) and 0/9 (male) grid settings reach p<0.05") + th +
  theme(panel.grid = element_blank(), plot.caption = element_text(size = BASE - 3, colour = INK, hjust = 0))

## -----------------------------------------------------------------------
## Panel E -- pooled (sex-combined) cluster x response; pooling doesn't
## rediscover the sex split either
## -----------------------------------------------------------------------
pc  <- fread(file.path(TAB, "Table76c_SNF_pooled_cluster_by_sex_drug_response_counts.csv"))
pr  <- fread(file.path(TAB, "Table76_SNF_pooled_cluster_response.csv"))
paggR <- pc[, .(n = sum(n)), by = .(cluster, response)]
paggR[, response := factor(response, levels = c("no", "moderate", "good"))]
paggS <- pc[, .(n = sum(n)), by = .(cluster, sex)]
paggS[, metric := "By sex"]; paggR[, metric := "By response"]
setnames(paggS, "sex", "grp"); setnames(paggR, "response", "grp")
pl <- rbindlist(list(paggS, paggR), use.names = TRUE)
pl[, grp := factor(grp, levels = c("female", "male", "no", "moderate", "good"),
                    labels = c("Female", "Male", "No", "Moderate", "Good"))]
lab_e <- sprintf("Pooled response Fisher p=%.3f   |   cluster-vs-sex Fisher p=%.3f", pr$fisher_p, pr$sex_fisher_p)
panel_E <- ggplot(pl, aes(factor(cluster), n, fill = grp)) +
  geom_col(position = "fill", colour = "black", linewidth = 0.25, width = 0.6) +
  facet_wrap(vars(metric)) +
  scale_fill_manual(values = c(Female = "#8E4BA8", Male = "#2E9D5B", No = "#D6604D", Moderate = "#F4C05C", Good = "#4393C3"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Pooled SNF cluster", y = "Composition", subtitle = lab_e) + th +
  theme(legend.position = "bottom", legend.margin = margin(t = -6), plot.subtitle = element_text(size = BASE - 1, colour = INK))

## -----------------------------------------------------------------------
## Assemble
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/26_network_fusion_on_susceptibility_panel/figures", "Figure_A4.7__Figure_SNF_37genes_composite.png")
assemble_and_save(list(panel_A, panel_B, panel_C, panel_D, panel_E), c("A", "B", "C", "D", "E"),
                   design = "AB\nCD\nEE", heights = c(1, 1, 0.85), out_path = out_path)
cat("DONE\n")
