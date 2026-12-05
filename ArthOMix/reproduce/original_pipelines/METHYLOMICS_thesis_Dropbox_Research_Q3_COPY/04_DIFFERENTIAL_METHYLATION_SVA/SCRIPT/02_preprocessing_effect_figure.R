#!/usr/bin/env Rscript
# 02_preprocessing_effect_figure.R -- preprocessing-summary figure for this
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(ggplot2); library(patchwork); library(cowplot); library(matrixStats)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

for (needed in c(F$resid_female_rds, F$resid_male_rds, F$split_female_rds, F$split_male_rds))
  stopifnot("missing required upstream output -- run 04_DIFFERENTIAL_METHYLATION_SVA and 09_FEATURE_SELECTION first" =
              file.exists(needed))

## ---- 1. reconstruct the pre-adjustment M-values, matching 01_dmp_sva_sexstratified.R exactly ----
log("loading beta_raw.rds + pheno_celltype.rds")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno <- pheno[gsm %in% train_gsms()]
beta  <- beta[, pheno$gsm]
pheno[, group := factor(group, levels = c("Control", "RA"))]

eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
rm(beta, beta_c); gc()

resid_rds <- list(F = F$resid_female_rds, M = F$resid_male_rds)

sex_data <- list()
for (sx in c("F", "M")) {
  idx <- which(pheno$sex == sx)
  ph  <- pheno[idx]
  Ms  <- M[, idx]
  rv  <- matrixStats::rowVars(Ms)
  topv <- order(rv, decreasing = TRUE)[1:20000]         # identical selection rule to 01_dmp_sva_sexstratified.R
  before <- Ms[topv, ]
  after  <- readRDS(resid_rds[[sx]])
  stopifnot(identical(dim(before), dim(after)), identical(rownames(before), rownames(after)))
  colnames(before) <- ph$gsm; colnames(after) <- ph$gsm   # same sample order as 01_dmp_sva_sexstratified.R's ph
  sex_data[[sx]] <- list(before = before, after = after, group = ph$group)
  log(sprintf("%s: reconstructed %d x %d pre-adjustment M-value matrix (matches post-adjustment residual dims)",
              sx, nrow(before), ncol(before)))
}
rm(M); gc()

sex_lab <- c(F = "Female", M = "Male")

## ---- 2. panel A: per-sex, per-sample M-value boxplots, before vs after -----
box_summary <- function(mat, stage, sx) {
  q <- matrixStats::colQuantiles(mat, probs = c(0, .25, .5, .75, 1))
  data.table(sample = colnames(mat), stage = stage, sex = sex_lab[[sx]],
             ymin = q[, 1], lower = q[, 2], middle = q[, 3], upper = q[, 4], ymax = q[, 5])
}
box_df <- rbindlist(lapply(c("F", "M"), function(sx)
  rbind(box_summary(sex_data[[sx]]$before, "BEFORE SVA/covariate adjustment", sx),
        box_summary(sex_data[[sx]]$after,  "AFTER SVA/covariate adjustment",  sx))))
box_df[, stage := factor(stage, levels = c("BEFORE SVA/covariate adjustment", "AFTER SVA/covariate adjustment"))]
box_df[, sex   := factor(sex, levels = c("Female", "Male"))]
fwrite(box_df, file.path(DIR$tab, "preprocessing_effect_boxplot_summary.csv"))

stage_cols <- c("BEFORE SVA/covariate adjustment" = "#BDBDBD",
                "AFTER SVA/covariate adjustment"  = "#00838F")

make_sex_box <- function(sx_lab) {
  d <- box_df[sex == sx_lab]
  d[, sample := factor(sample, levels = d[stage == levels(stage)[1]][order(middle), sample])]
  ggplot(d, aes(sample, fill = stage)) +
    geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax),
                 stat = "identity", outlier.shape = NA, linewidth = .1) +
    facet_wrap(~ stage, ncol = 2) +
    scale_fill_manual(values = stage_cols, guide = "none") +
    labs(title = sx_lab, x = "Sample", y = "M-value (top 20,000 variable probes)") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(face = "bold", size = 11),
          strip.text = element_text(size = 9),
          strip.background = element_rect(fill = "grey95", color = "grey70"),
          panel.grid.minor = element_blank())
}
panel_A <- make_sex_box("Female") / make_sex_box("Male")
ggsave(file.path(DIR$fig, "fig_preprocessing_boxplot_bysex.png"), panel_A, width = 10, height = 9.5, dpi = 300, bg = "white")

## ---- 3. panels B/C: PCA before vs after, one per sex, marginal densities --
pub_theme <- theme_bw(base_size = 7) +
  theme(axis.title = element_text(size = 7), axis.text = element_text(size = 6, colour = "grey20"),
        legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        legend.key.size = unit(3, "mm"), panel.border = element_rect(linewidth = .3, colour = "grey40"),
        axis.ticks = element_line(linewidth = .3, colour = "grey40"))
grp_col <- c(Control = "#0072B2", RA = "#D55E00")

pcp <- function(mat, group) {
  m <- mat[matrixStats::rowSds(mat) > 0, ]
  p <- prcomp(t(m), scale. = TRUE)
  v <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
  list(df = data.frame(PC1 = p$x[, 1], PC2 = p$x[, 2], group = group), v1 = v[1], v2 = v[2])
}
mk_panel <- function(pc, title, xlim, ylim) {
  d <- pc$df
  xlab <- sprintf("PC1: %.1f%% expl.var", pc$v1); ylab <- sprintf("PC2: %.1f%% expl.var", pc$v2)
  main <- ggplot(d, aes(PC1, PC2, color = group)) +
    geom_vline(xintercept = 0, linetype = "dotted", linewidth = .25, colour = "grey45") +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = .25, colour = "grey45") +
    stat_ellipse(aes(group = group), type = "norm", level = 0.9, linewidth = .35, alpha = .6, show.legend = FALSE) +
    geom_point(size = 1.1, alpha = .8, stroke = .3) +
    scale_color_manual(values = grp_col, name = "Group") +
    coord_cartesian(xlim = xlim, ylim = ylim) + labs(x = xlab, y = ylab) +
    pub_theme + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
  top <- ggplot(d, aes(PC1, fill = group, color = group)) +
    geom_density(alpha = .4, linewidth = .3, show.legend = FALSE) +
    scale_fill_manual(values = grp_col) + scale_color_manual(values = grp_col) +
    coord_cartesian(xlim = xlim) + labs(title = title) + theme_void() +
    theme(plot.title = element_text(hjust = .5, size = 8, face = "bold"), plot.margin = margin(2, 2, 0, 2))
  right <- ggplot(d, aes(PC2, fill = group, color = group)) +
    geom_density(alpha = .4, linewidth = .3, show.legend = FALSE) +
    scale_fill_manual(values = grp_col) + scale_color_manual(values = grp_col) +
    coord_flip(xlim = ylim) + theme_void() + theme(plot.margin = margin(2, 2, 2, 0))
  top + plot_spacer() + main + right + plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4))
}
pad <- function(r) r + c(-1, 1) * diff(r) * 0.04
pca_scores <- list()

make_sex_pca <- function(sx) {
  log(sprintf("%s: PCA before/after (prcomp on 20,000 x %d)", sx, ncol(sex_data[[sx]]$before)))
  pc_before <- pcp(sex_data[[sx]]$before, sex_data[[sx]]$group)
  pc_after  <- pcp(sex_data[[sx]]$after,  sex_data[[sx]]$group)
  pca_scores[[sx]] <<- rbindlist(lapply(list(before = pc_before, after = pc_after), function(pc)
    data.table(sex = sex_lab[[sx]], gsm = rownames(pc$df), group = pc$df$group, PC1 = pc$df$PC1, PC2 = pc$df$PC2, var1 = pc$v1, var2 = pc$v2)),
    idcol = "stage")
  xlim <- pad(range(c(pc_before$df$PC1, pc_after$df$PC1)))
  ylim <- pad(range(c(pc_before$df$PC2, pc_after$df$PC2)))
  (mk_panel(pc_before, sprintf("%s -- Before adjustment", sex_lab[[sx]]), xlim, ylim) |
    mk_panel(pc_after,  sprintf("%s -- After adjustment",  sex_lab[[sx]]), xlim, ylim)) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.margin = margin(t = 0))
}
panel_B <- make_sex_pca("F")
panel_C <- make_sex_pca("M")
fwrite(rbindlist(pca_scores), file.path(DIR$tab, "preprocessing_effect_pca_scores.csv"))
ggsave(file.path(DIR$fig, "fig_preprocessing_pca_female.png"), panel_B, width = 7.1, height = 3.9, dpi = 300, bg = "white")
ggsave(file.path(DIR$fig, "fig_preprocessing_pca_male.png"),   panel_C, width = 7.1, height = 3.9, dpi = 300, bg = "white")

rm(sex_data); gc()

## ---- 4. panel D: train/test split, by sex --------------------------------
sf <- readRDS(F$split_female_rds); sf[, sex := "Female"]
sm <- readRDS(F$split_male_rds);   sm[, sex := "Male"]
splitd <- rbind(sf, sm)
d <- splitd[, .(n = .N), by = .(sex, fold)]
d[, N := sum(n), by = sex]; d[, pct := 100 * n / N]
d[, fold := factor(ifelse(fold == "train", "Training", "Testing (hold-out)"),
                    levels = c("Training", "Testing (hold-out)"))]
d[, sex := factor(sex, levels = c("Female", "Male"))]
d[, xlab := sprintf("%s\n(N=%d)", sex, N)]
d[, xlab := factor(xlab, levels = d[order(sex), unique(xlab)])]
fwrite(d, file.path(DIR$tab, "traintest_split_summary_bysex.csv"))

pal_split <- c(Training = "black", "Testing (hold-out)" = "grey65")
panel_D <- ggplot(d, aes(xlab, pct, fill = fold)) +
  geom_col(width = 0.6, position = position_dodge(width = 0.7), colour = "black") +
  geom_hline(yintercept = 70, linetype = 2, colour = "grey50") +
  geom_text(aes(label = sprintf("n = %d\n%.1f%%", n, pct)), position = position_dodge(width = 0.7),
            vjust = -0.3, size = 3.2, lineheight = 0.9) +
  scale_fill_manual(values = pal_split, name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 10), expand = c(0, 0)) +
  labs(x = "Sex", y = "Percentage of samples") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), axis.title = element_text(face = "bold"), legend.position = "bottom")
ggsave(file.path(DIR$fig, "fig_traintest_split_bysex.png"), panel_D, width = 5.5, height = 5, dpi = 300, bg = "white")

## ---- 5. composite: A / B / C / D stacked in one column -------------------
panel_paths <- c(A = "fig_preprocessing_boxplot_bysex.png", B = "fig_preprocessing_pca_female.png",
                  C = "fig_preprocessing_pca_male.png",     D = "fig_traintest_split_bysex.png")
panels <- lapply(panel_paths, function(f) {
  p <- file.path(DIR$fig, f)
  info <- magick::image_info(magick::image_read(p))
  list(g = ggdraw() + draw_image(p), ar = as.numeric(info$height / info$width))
})
pad_top <- function(p, frac = 0.06) plot_grid(NULL, p, ncol = 1, rel_heights = c(frac, 1 - frac))
ars <- sapply(panels, `[[`, "ar") * 1.06
composite <- plot_grid(plotlist = lapply(panels, function(x) pad_top(x$g)),
                        labels = paste0(names(panels), ")"), label_size = 18, label_fontface = "bold",
                        ncol = 1, rel_heights = ars)
W <- 9; Htot <- W * sum(ars)
ggsave2(file.path(DIR$fig, "fig_preprocessing_effect_composite.png"), composite, width = W, height = Htot, dpi = 300, bg = "white", limitsize = FALSE)
ggsave2(file.path(DIR$fig, "fig_preprocessing_effect_composite.pdf"), composite, width = W, height = Htot, bg = "white", limitsize = FALSE)
cat("Wrote fig_preprocessing_effect_composite.{png,pdf} (+ component panels A-D)\nDONE\n")
