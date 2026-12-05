#!/usr/bin/env Rscript
# 06_mr_panel_summary_sexstratified.R -- one 4-panel MR summary figure per sex
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

harm <- as.data.table(readRDS(F$mr_screen_harmonised_rds))
loo_all <- fread(file.path(DIR$tab, "mr_screen_leaveoneout.csv"))
glabel_of <- function(gene, id) ifelse(is.na(gene) | gene == "", id, sprintf("%s (%s)", gene, id))
glabel_of_wrap <- function(gene, id) ifelse(is.na(gene) | gene == "", id, sprintf("%s\n(%s)", gene, id))

## ---- A) forest of FDR<0.05 CpGs, coloured by direction of effect ----------
build_forest <- function(pr) {
  fd <- pr[FDR_stratum < 0.05]
  if (nrow(fd) == 0) return(NULL)
  fd <- copy(fd)
  fd[, glabel := glabel_of(gene, cpg)]
  setorder(fd, OR)
  fd[, glabel := factor(glabel, levels = glabel)]
  fd[, `:=`(lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
            dir2 = fifelse(OR > 1, "risk (OR>1)", "protective (OR<1)"))]
  ggplot(fd, aes(OR, glabel, colour = dir2)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) +
    geom_point(size = 1.8) +
    scale_x_log10() +
    scale_colour_manual(values = c(`protective (OR<1)` = "steelblue", `risk (OR>1)` = "firebrick"), name = NULL) +
    labs(x = "Odds ratio for RA per SD methylation (log scale)", y = NULL) +
    theme_bw(base_size = 9) +
    theme(legend.position = "top", axis.text.y = element_text(size = 6.5))
}

pick_multi_instrument <- function(pr, n = 3) {
  m <- pr[n_snp >= 3]
  if (nrow(m) == 0) return(character(0))
  setorder(m, pval)
  head(m$cpg, n)
}

## ---- B) per-SNP instrument precision vs Wald ratio -------------------------
build_scatter <- function(pr, cpgs) {
  if (length(cpgs) == 0) return(NULL)
  sub <- harm[exposure %in% cpgs]
  sub <- merge(sub, pr[, .(cpg, gene)], by.x = "exposure", by.y = "cpg", all.x = TRUE)
  sub[, glabel := glabel_of(gene, exposure)]
  sub[, `:=`(wald = beta.outcome / beta.exposure, precision = abs(beta.exposure / se.outcome))]
  ggplot(sub, aes(wald, precision, colour = glabel)) +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey50") +
    geom_point(size = 2.2) +
    labs(x = "SNP-specific Wald ratio (beta outcome / beta exposure)",
         y = "Instrument precision |beta exposure / SE outcome|", colour = "CpG (gene)") +
    theme_bw(base_size = 9) + theme(legend.position = "right")
}

## ---- C) instruments-retained-per-CpG histogram, all tested CpGs in sex ----
build_bar <- function(pr) {
  ct <- pr[, .N, by = n_snp][order(n_snp)]
  ggplot(ct, aes(factor(n_snp), N)) +
    geom_col(fill = "white", colour = "steelblue") +
    geom_text(aes(label = N), vjust = -0.4, size = 3) +
    labs(x = "Number of cis-mQTL instruments retained after harmonisation",
         y = "Number of CpGs tested") +
    theme_bw(base_size = 9)
}

## ---- D) leave-one-out (IVW OR omitting each SNP), faceted per CpG ---------
build_loo <- function(pr, cpgs) {
  if (length(cpgs) == 0) return(NULL)
  sub <- loo_all[exposure %in% cpgs]
  sub <- merge(sub, pr[, .(cpg, gene)], by.x = "exposure", by.y = "cpg", all.x = TRUE)
  sub[, `:=`(glabel = glabel_of_wrap(gene, exposure), is_all = SNP == "All", OR = exp(b))]
  sub[, snplab := fifelse(is_all, "(all SNPs)", SNP)]
  sub[, snplab := factor(snplab, levels = c(sort(unique(snplab[!is_all])), "(all SNPs)"))]
  ggplot(sub, aes(OR, snplab, colour = is_all)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
    geom_point(size = 2) +
    scale_x_log10() +
    scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey30"), guide = "none") +
    facet_wrap(~ glabel, scales = "free_y") +
    labs(x = "IVW odds ratio omitting each SNP (log scale)", y = NULL) +
    theme_bw(base_size = 9) + theme(strip.text = element_text(size = 7, lineheight = 0.85))
}

make_sex_panel <- function(sx) {
  pr <- fread(file.path(DIR$tab, sprintf("mr_screen_estimates_%s.csv", sx)))
  multi_cpgs <- pick_multi_instrument(pr)
  log(sprintf("%s: %d FDR<0.05 CpGs for panel A | instrument-diagnostic CpGs for B/D: %s",
              sx, sum(pr$FDR_stratum < 0.05),
              if (length(multi_cpgs) == 0) "none (no CpG in this sex has >=3 instruments)" else paste(multi_cpgs, collapse = ", ")))

  pA <- build_forest(pr); pB <- build_scatter(pr, multi_cpgs)
  pC <- build_bar(pr);    pD <- build_loo(pr, multi_cpgs)
  if (is.null(pA)) stop(sx, ": no FDR<0.05 CpGs -- nothing to plot in panel A")
  if (is.null(pB)) pB <- patchwork::plot_spacer()
  if (is.null(pD)) pD <- patchwork::plot_spacer()

  pA + pB + pC + pD + plot_layout(design = "AB\nCD") +
    plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold"))
}

for (sx in c("female", "male")) {
  log(sprintf("building %s MR panel summary", sx))
  g <- make_sex_panel(sx)
  fig_sx <- file.path(DIR$fig, sprintf("%s_MR", toupper(sx))); dir.create(fig_sx, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_sx, sprintf("mr_panel_summary_%s.png", sx)), g, width = 10, height = 9.5, dpi = 300, bg = "white")
}

cat("Wrote mr_panel_summary_{female,male}.png\nDONE\n")
