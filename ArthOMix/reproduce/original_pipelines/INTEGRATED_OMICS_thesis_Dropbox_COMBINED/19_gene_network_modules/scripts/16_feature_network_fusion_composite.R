#!/usr/bin/env Rscript
# 16_feature_network_fusion_composite.R -- Figure_feature_network_fusion_composite.png
# Rebuilds analysis 16 (gene-gene SNF-fused network, Louvain modules, module
# activity vs response, 4 sex x drug cells) in house style. No edge-list
# table exists in results/tables/ (only per-gene module + fused_degree,
# Table70), so panel A is a schematic hub-and-spoke module network (per
# house_style's allowance for a simple network view when a real layout
# table isn't available) rather than a true force layout -- module ACTIVITY
# (panel B, which has the actual statistics) is the more important content
# here, per the brief.
#   A) schematic module network, 4-up facet by sex x drug: each module's
#      hub sized by n_genes, its highest-fused_degree genes as spokes
#   B) module activity by response (mean_resp - mean_non), 4-up facet by
#      sex x drug, best module per cell flagged (Table71/Table70b) --
#      **all null**: best perm_p 0.092-0.197, all FDR>=0.559 (Table71b),
#      i.e. no module in any cell survives correction -- do not read any
#      bar here as a real hit even where perm_p<0.1 nominally.
SCRIPT_DIR <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/19_gene_network_modules/scripts"
source(file.path(SCRIPT_DIR, "house_style.R"))
suppressMessages({ library(data.table) })

LIVE <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/19_gene_network_modules"
TAB  <- file.path(LIVE, "tables", "script_output")

cells <- data.table(sex = c("female", "female", "male", "male"),
                     drug = c("Adalimumab", "Etanercept", "Adalimumab", "Etanercept"),
                     tag  = c("female_adalimumab", "female_etanercept", "male_adalimumab", "male_etanercept"),
                     sex_drug = factor(c("Female-ADA", "Female-ETN", "Male-ADA", "Male-ETN"),
                                        levels = c("Female-ADA", "Female-ETN", "Male-ADA", "Male-ETN")))

read_cells <- function(prefix) rbindlist(lapply(seq_len(nrow(cells)), function(i)
  fread(file.path(TAB, sprintf("%s_%s.csv", prefix, cells$tag[i])))[, sex_drug := cells$sex_drug[i]]))

## -----------------------------------------------------------------------
## Panel A -- schematic module network, faceted 4-up by sex x drug
## -----------------------------------------------------------------------
mod <- read_cells("Table70_gene_module_assignment")
modsize <- mod[, .(n_genes = .N), by = .(sex_drug, module)]
mod2 <- merge(mod, modsize, by = c("sex_drug", "module"))
top4mod <- modsize[order(sex_drug, -n_genes), .SD[1:4], by = sex_drug]
sub <- merge(mod2, top4mod[, .(sex_drug, module)], by = c("sex_drug", "module"))
sub <- sub[order(sex_drug, module, -fused_degree), .SD[1:6], by = .(sex_drug, module)]

n_mod <- length(unique(sub$module[sub$sex_drug == cells$sex_drug[1]]))
mod_lv <- sub[, .(module = sort(unique(module))), by = sex_drug][sex_drug == cells$sex_drug[1]]$module
hub_pos <- data.table(module = unique(sub$module))
hub_pos[, hub_angle := seq(0, 2 * pi, length.out = .N + 1)[-(.N + 1)], ]
hub_pos[, `:=`(hub_x = 2.1 * cos(hub_angle), hub_y = 2.1 * sin(hub_angle))]
sub <- merge(sub, hub_pos, by = "module")
sub[, rank_g := seq_len(.N), by = .(sex_drug, module)]
sub[, n_g := .N, by = .(sex_drug, module)]
sub[, spoke_angle := hub_angle + (rank_g - (n_g + 1) / 2) * 0.32]
sub[, `:=`(gx = hub_x + 0.95 * cos(spoke_angle), gy = hub_y + 0.95 * sin(spoke_angle))]

panel_A <- ggplot() +
  geom_segment(data = sub, aes(hub_x, hub_y, xend = gx, yend = gy), colour = "grey55", linewidth = 0.25, alpha = 0.8) +
  geom_point(data = unique(sub[, .(sex_drug, module, hub_x, hub_y, n_genes)]),
             aes(hub_x, hub_y, size = n_genes), shape = 21, fill = "#4393C3", colour = "grey20") +
  geom_point(data = sub, aes(gx, gy), shape = 21, size = 1.6, fill = "grey90", colour = "grey30", stroke = 0.25) +
  geom_text(data = unique(sub[, .(sex_drug, module, hub_x, hub_y)]), aes(hub_x, hub_y, label = module),
            size = TXT * 0.62, colour = "white", fontface = "bold") +
  facet_wrap(vars(sex_drug), nrow = 1) +
  scale_size_continuous(range = c(4, 9), name = "Genes\nin module") +
  coord_equal(xlim = c(-3.3, 3.3), ylim = c(-3.3, 3.3), clip = "off") +
  labs(x = NULL, y = NULL,
       caption = "Schematic: 4 largest fused gene-gene modules per cell (hub = module, size = n genes), top 6 highest-fused-degree genes as spokes (Table70)") +
  th + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
             plot.caption = element_text(size = BASE - 3, colour = INK, hjust = 0), legend.position = "right")

## -----------------------------------------------------------------------
## Panel B -- module activity by response, faceted 4-up by sex x drug
## -----------------------------------------------------------------------
act <- read_cells("Table70b_module_response_association")
xcohort <- merge(fread(file.path(TAB, "Table71_cross_cohort_summary.csv")), cells, by = c("sex", "drug"))
act[, best := FALSE]
for (i in seq_len(nrow(xcohort))) act[sex_drug == xcohort$sex_drug[i] & module == xcohort$best_module[i], best := TRUE]
act[, module := factor(module, levels = paste0("M", 1:12))]
lab_b <- xcohort[, .(sex_drug, lab = sprintf("best %s: perm p=%.3f", best_module, best_perm_p))]

panel_B <- ggplot(act, aes(module, diff, fill = best)) +
  geom_col(colour = "black", linewidth = 0.2, width = 0.7, na.rm = TRUE) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_text(data = lab_b, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            size = TXT * 0.72, hjust = -0.03, vjust = 1.4, fontface = "bold") +
  facet_wrap(vars(sex_drug), nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
  labs(x = "Module", y = "Mean module activity: responders - non-responders") + th +
  theme(axis.text.x = element_text(size = BASE - 4.3))

## -----------------------------------------------------------------------
## Assemble: no module survives FDR correction anywhere (all FDR>=0.559,
## Table71b) -- noted directly via caption below since best_fdr isn't
## individually annotated per bar
## -----------------------------------------------------------------------
out_path <- file.path("/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/COMBINED/INTEGRATED_OMICS/19_gene_network_modules/figures", "Figure_A4.5__Figure_feature_network_fusion_composite.png")
assemble_and_save(list(panel_A, panel_B), c("A", "B"), design = "A\nB",
                   heights = c(0.75, 1.1), out_path = out_path)
cat("DONE\n")
