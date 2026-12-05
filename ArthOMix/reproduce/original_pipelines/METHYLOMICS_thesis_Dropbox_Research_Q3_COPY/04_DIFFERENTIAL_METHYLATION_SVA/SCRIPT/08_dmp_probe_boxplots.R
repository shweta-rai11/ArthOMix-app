#!/usr/bin/env Rscript
# 08_dmp_probe_boxplots.R -- "differentially methylated probes in RA vs control"
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({library(data.table); library(ggplot2)})
set.seed(PARAM$seed)   # jitter only
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
MODELS  <- c("female", "male", "combined")
TABLE_OF <- c(female = "DMP_female_SVA.csv", male = "DMP_male_SVA.csv", combined = "DMP_COMBINED_SVA.csv")
SEX_OF   <- list(female = "F", male = "M", combined = c("F", "M"))
grp_col  <- c(Control = "#0072B2", RA = "#D55E00")

## ---- samples: exactly those of the SVA models (01 / 07) ------------------------
log("loading beta_raw.rds, pheno_celltype.rds")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
pheno <- pheno[gsm %in% train_gsms()]

stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
p_label <- function(db, p) sprintf('Delta*beta == "%s" * "," ~~ italic(P) == "%s"', sprintf("%.3f", db), sprintf("%.2E", p))
adj_label <- function(q) sprintf('"adjusted" ~ italic(P) * "-value" == "%s"', sprintf("%.2E", q))

make_boxplots <- function(model) {
  tab <- fread(file.path(DIR$tab, TABLE_OF[[model]]))
  if (model == "combined") tab <- tab[adj_p < 0.05]
  ph  <- pheno[sex %in% SEX_OF[[model]]]
  n_grp <- table(ph$group)
  log(sprintf("%s: %d CpGs, %d samples (%d Control, %d RA)", model, nrow(tab), nrow(ph), n_grp[["Control"]], n_grp[["RA"]]))

  tab[, panel := ifelse(is.na(gene) | gene == "", probe_id, paste0(sub(";.*", "", gene), "\n", probe_id))]
  tab[, panel := factor(panel, levels = panel)]                      # table order = by p value
  d <- rbindlist(lapply(seq_len(nrow(tab)), function(i)
    data.table(panel = tab$panel[i], gsm = ph$gsm, group = ph$group, beta = beta[tab$probe_id[i], ph$gsm])))
  d[, group := factor(group, levels = c("Control", "RA"))]

  ## check the plotted values reproduce the table's Delta-beta
  chk <- d[, .(db = mean(beta[group == "RA"]) - mean(beta[group == "Control"])), by = panel]
  stopifnot(all(abs(chk$db - tab$delta_beta) < 1e-10))

  ## bracket + annotation positions, per panel (free y scales)
  ann <- d[, .(lo = min(beta), hi = max(beta)), by = panel]
  ann[, rng := hi - lo]
  ann <- merge(ann, tab[, .(panel, delta_beta, p_value, adj_p)], by = "panel")
  ann[, `:=`(y_br = hi + 0.06 * rng, y_tick = hi + 0.03 * rng, y_star = hi + 0.10 * rng, y_adj = hi + 0.23 * rng,
             y_p = hi + 0.35 * rng, y_top = hi + 0.43 * rng, star = stars(p_value),
             lab = p_label(delta_beta, p_value), lab_adj = adj_label(adj_p))]

  xlab <- setNames(sprintf("%s\n(n = %d)", names(grp_col), n_grp[names(grp_col)]), names(grp_col))
  g <- ggplot(d, aes(group, beta)) +
    geom_jitter(aes(colour = group), width = .18, height = 0, size = .55, alpha = .35) +
    geom_boxplot(aes(colour = group), fill = NA, width = .5, outlier.shape = NA, linewidth = .5) +
    geom_segment(data = ann, aes(x = 1, xend = 2, y = y_br, yend = y_br), linewidth = .35, inherit.aes = FALSE) +
    geom_segment(data = ann, aes(x = 1, xend = 1, y = y_tick, yend = y_br), linewidth = .35, inherit.aes = FALSE) +
    geom_segment(data = ann, aes(x = 2, xend = 2, y = y_tick, yend = y_br), linewidth = .35, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 1.5, y = y_star, label = star), size = 4.2, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 1.5, y = y_p, label = lab), parse = TRUE, size = 2.7, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 1.5, y = y_adj, label = lab_adj), parse = TRUE, size = 2.7, inherit.aes = FALSE) +
    geom_blank(data = ann, aes(x = 1.5, y = y_top), inherit.aes = FALSE) +
    facet_wrap(~ panel, scales = "free_y", ncol = 4) +
    scale_colour_manual(values = grp_col, guide = "none") +
    scale_x_discrete(labels = xlab) +
    labs(x = NULL, y = expression("DNA methylation (" * beta * " value)")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey95"), strip.text = element_text(size = 8.5, lineheight = .9),
          axis.text.x = element_text(size = 8, colour = "grey20"))

  n_row <- ceiling(nrow(tab) / 4)
  out <- file.path(DIR$fig, sprintf("%s_boxplots.png", sub("\\.csv$", "", TABLE_OF[[model]])))
  ggsave(out, g, width = 10, height = 0.5 + 3.1 * n_row, dpi = 300, bg = "white")
  log("wrote", basename(out))
}

## ---- sex x group interaction: four boxes per CpG ---------------------------------
make_interaction_boxplots <- function() {
  tab <- fread(file.path(DIR$tab, "DMP_sex_x_group_interaction.csv"))[adj_p < 0.05]
  ph  <- copy(pheno)
  lev <- c("F.Control", "F.RA", "M.Control", "M.RA")
  ph[, cell := factor(paste(sex, group, sep = "."), levels = lev)]
  n_cell <- table(ph$cell)
  log(sprintf("interaction: %d CpGs, %d samples (F: %d Control, %d RA | M: %d Control, %d RA)", nrow(tab), nrow(ph),
              n_cell[["F.Control"]], n_cell[["F.RA"]], n_cell[["M.Control"]], n_cell[["M.RA"]]))

  tab[, panel := ifelse(is.na(gene) | gene == "", probe_id, paste0(sub(";.*", "", gene), "\n", probe_id))]
  tab[, panel := factor(panel, levels = panel)]                      # table order = by interaction p value
  d <- rbindlist(lapply(seq_len(nrow(tab)), function(i)
    data.table(panel = tab$panel[i], cell = ph$cell, sex = ph$sex, group = ph$group, beta = beta[tab$probe_id[i], ph$gsm])))
  d[, group := factor(group, levels = c("Control", "RA"))]

  ## check the plotted values reproduce the table's per-sex Delta-beta
  chk <- d[, .(f = mean(beta[cell == "F.RA"]) - mean(beta[cell == "F.Control"]),
               m = mean(beta[cell == "M.RA"]) - mean(beta[cell == "M.Control"])), by = panel]
  stopifnot(all(abs(chk$f - tab$delta_beta_females) < 1e-10), all(abs(chk$m - tab$delta_beta_males) < 1e-10))

  ann <- d[, .(lo = min(beta), hi = max(beta)), by = panel]
  ann[, rng := hi - lo]
  ann <- merge(ann, tab[, .(panel, delta_beta_females, delta_beta_males, p_value, adj_p)], by = "panel")
  ann[, `:=`(y_br1 = hi + 0.06 * rng, y_tk1 = hi + 0.03 * rng, y_db = hi + 0.12 * rng,     # per-sex brackets + Delta-beta
             y_br2 = hi + 0.22 * rng, y_tk2 = hi + 0.19 * rng, y_star = hi + 0.26 * rng,   # bracket joining the sexes + stars
             y_adj = hi + 0.39 * rng, y_p = hi + 0.51 * rng, y_top = hi + 0.59 * rng,
             star = stars(p_value),
             lab_f = sprintf('Delta*beta == "%s"', sprintf("%.3f", delta_beta_females)),
             lab_m = sprintf('Delta*beta == "%s"', sprintf("%.3f", delta_beta_males)),
             lab_p = sprintf('"interaction" ~ italic(P) == "%s"', sprintf("%.2E", p_value)), lab_adj = adj_label(adj_p))]
  seg <- function(x, xend, y, yend) geom_segment(data = ann, aes(x = {{x}}, xend = {{xend}}, y = {{y}}, yend = {{yend}}), linewidth = .35, inherit.aes = FALSE)

  g <- ggplot(d, aes(cell, beta)) +
    geom_jitter(aes(colour = group), width = .18, height = 0, size = .45, alpha = .35) +
    geom_boxplot(aes(colour = group), fill = NA, width = .55, outlier.shape = NA, linewidth = .5) +
    geom_vline(xintercept = 2.5, colour = "grey80", linewidth = .3) +
    seg(1, 2, y_br1, y_br1) + seg(1, 1, y_tk1, y_br1) + seg(2, 2, y_tk1, y_br1) +          # females
    seg(3, 4, y_br1, y_br1) + seg(3, 3, y_tk1, y_br1) + seg(4, 4, y_tk1, y_br1) +          # males
    seg(1.5, 3.5, y_br2, y_br2) + seg(1.5, 1.5, y_tk2, y_br2) + seg(3.5, 3.5, y_tk2, y_br2) +  # females vs males
    geom_text(data = ann, aes(x = 1.5, y = y_db, label = lab_f), parse = TRUE, size = 2.4, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 3.5, y = y_db, label = lab_m), parse = TRUE, size = 2.4, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 2.5, y = y_star, label = star), size = 4.2, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 2.5, y = y_p, label = lab_p), parse = TRUE, size = 2.7, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x = 2.5, y = y_adj, label = lab_adj), parse = TRUE, size = 2.7, inherit.aes = FALSE) +
    geom_blank(data = ann, aes(x = 2.5, y = y_top), inherit.aes = FALSE) +
    facet_wrap(~ panel, scales = "free_y", ncol = 4) +
    scale_colour_manual(values = grp_col, guide = "none") +
    scale_x_discrete(labels = c(F.Control = "Control\nfemale", F.RA = "RA\nfemale", M.Control = "Control\nmale", M.RA = "RA\nmale")) +
    labs(x = NULL, y = expression("DNA methylation (" * beta * " value)")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey95"), strip.text = element_text(size = 8.5, lineheight = .9),
          axis.text.x = element_text(size = 7, colour = "grey20", lineheight = .9))

  n_row <- ceiling(nrow(tab) / 4)
  out <- file.path(DIR$fig, "DMP_sex_x_group_interaction_boxplots.png")
  ggsave(out, g, width = 11, height = 0.5 + 3.4 * n_row, dpi = 300, bg = "white")
  log("wrote", basename(out))
}

only <- commandArgs(trailingOnly = TRUE)
for (m in MODELS) if (!length(only) || m %in% only) make_boxplots(m)
if (!length(only) || "interaction" %in% only) make_interaction_boxplots()
cat("DONE\n")
