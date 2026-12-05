#!/usr/bin/env Rscript
# 03_mr_screen.R -- two-sample MR of every instrumented candidate CpG on RA
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(TwoSampleMR); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FDR_CUT <- 0.05; MIN_FS <- 10

dat  <- readRDS(F$mr_screen_harmonised_rds)
cand <- fread(file.path(DIR$tab, "mr_screen_candidate_coverage.csv"))
tier_methods <- function(n) if (n == 1) "mr_wald_ratio" else if (n == 2) "mr_ivw" else c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode", "mr_simple_mode")

## ---- 1. MR for every instrumented CpG (once; sex membership applied after) ----
cpgs <- unique(dat$exposure)
log(sprintf("running tiered MR for %d instrumented CpGs", length(cpgs)))
mr_all <- rbindlist(lapply(cpgs, function(id) {
  sub <- dat[dat$exposure == id, ]; res <- mr(sub, method_list = tier_methods(nrow(sub))); res$n_snp <- nrow(sub); as.data.table(res)
}), fill = TRUE)
mr_all[, cpg := exposure]
primary <- mr_all[method %in% c("Wald ratio", "Inverse variance weighted")]
primary <- primary[!duplicated(cpg)]
primary <- merge(primary[, .(cpg, method, n_snp, b, se, pval)], cand[, .(cpg, gene, chr, pos, in_MHC, in_female, in_male, instrument_source)], by = "cpg")
primary[, OR := exp(b)]

## sensitivity suite for >=3-instrument CpGs
ge3 <- unique(dat$exposure[dat$exposure %in% primary[n_snp >= 3, cpg]])
if (length(ge3) > 0) {
  d3 <- dat[dat$exposure %in% ge3, ]
  fwrite(as.data.table(mr_heterogeneity(d3, method_list = c("mr_ivw", "mr_egger_regression"))), file.path(DIR$tab, "mr_screen_heterogeneity.csv"))
  fwrite(as.data.table(mr_pleiotropy_test(d3)), file.path(DIR$tab, "mr_screen_pleiotropy_egger_intercept.csv"))
  fwrite(as.data.table(mr_leaveoneout(d3)), file.path(DIR$tab, "mr_screen_leaveoneout.csv"))
  log(sprintf("sensitivity suite written for %d CpGs with >=3 instruments", length(ge3)))
}
fwrite(unique(as.data.table(dat)[, .(cpg = exposure, SNP, steiger_dir, steiger_pval)]), file.path(DIR$tab, "mr_screen_steiger.csv"))
fwrite(mr_all[, .(cpg, method, n_snp, b, se, pval)], file.path(DIR$tab, "mr_screen_estimates_all_methods.csv"))

## ---- 2. per-sex FDR and FS_input --------------------------------------------
summ <- list()
for (sx in c("female", "male")) {
  member <- if (sx == "female") cand$in_female else cand$in_male
  pr <- primary[cpg %in% cand$cpg[member]]
  pr[, FDR_stratum := p.adjust(pval, "BH")]
  pr[, direction := fifelse(b > 0, "risk (hypermethylation raises RA risk)", "protective (hypermethylation lowers RA risk)")]
  pr[, tier := fifelse(FDR_stratum < FDR_CUT, "FDR<0.05", fifelse(pval < 0.05, "nominal_p<0.05", "ns"))]
  setorder(pr, pval)
  fwrite(pr, file.path(DIR$tab, sprintf("mr_screen_estimates_%s.csv", sx)))
  fwrite(pr[FDR_stratum < FDR_CUT], file.path(DIR$tab, sprintf("MR_causal_FDR_%s.csv", sx)))
  fs <- pr[FDR_stratum < FDR_CUT]
  tier_used <- "FDR<0.05"
  if (nrow(fs) < MIN_FS) { fs <- pr[tier != "ns"]; tier_used <- sprintf("FDR<0.05 plus nominal p<0.05 fallback (FDR set had %d < MIN_FS=%d)", sum(pr$FDR_stratum < FDR_CUT), MIN_FS) }
  fs_out <- fs[, .(cpg, gene, chr, pos, in_MHC, n_snp, instrument_source, method, b, se, OR, pval, FDR_stratum, direction, tier)]
  fwrite(fs_out, file.path(DIR$tab, sprintf("FS_input_%s.csv", sx)))
  fwrite(fs_out[in_MHC == FALSE], file.path(DIR$tab, sprintf("FS_input_%s_noMHC.csv", sx)))
  n_noMHC_fdr <- nrow(pr[in_MHC == FALSE & FDR_stratum < FDR_CUT])
  summ[[sx]] <- data.table(sex = sx, candidates = sum(member), with_godmc_row = sum(cand$has_any_godmc_row[member]),
                           with_instrument = sum(cand$has_instrument[member]), MR_tested = nrow(pr),
                           nominal_p_lt_0.05 = sum(pr$pval < 0.05), FDR_lt_0.05 = sum(pr$FDR_stratum < FDR_CUT),
                           FDR_lt_0.05_in_MHC = sum(pr$FDR_stratum < FDR_CUT & pr$in_MHC), FDR_lt_0.05_noMHC = n_noMHC_fdr,
                           FS_input_n = nrow(fs_out), FS_input_noMHC_n = sum(fs_out$in_MHC == FALSE), FS_input_tier = tier_used)
  log(sprintf("%s: candidates %d | instrumented %d | tested %d | nominal %d | FDR<%.2f %d (MHC %d) | FS_input %d [%s]",
              sx, sum(member), sum(cand$has_instrument[member]), nrow(pr), sum(pr$pval < 0.05), FDR_CUT,
              sum(pr$FDR_stratum < FDR_CUT), sum(pr$FDR_stratum < FDR_CUT & pr$in_MHC), nrow(fs_out), tier_used))
  log(sprintf("%s FS_input: %s", sx, paste(sprintf("%s(%s)", fs_out$cpg, ifelse(fs_out$gene == "" | is.na(fs_out$gene), "-", fs_out$gene)), collapse = ", ")))

  ## figures: forest of FS_input CpGs; effect-vs-significance plot of all tested CpGs
  fig_sx <- file.path(DIR$fig, sprintf("%s_MR", toupper(sx))); dir.create(fig_sx, showWarnings = FALSE, recursive = TRUE)
  if (nrow(fs_out) > 0) {
    fd <- copy(fs_out)[, label := sprintf("%s %s", cpg, ifelse(gene == "" | is.na(gene), "", gene))]
    fd[, label := factor(label, levels = rev(label))]
    p <- ggplot(fd, aes(x = b, y = label, colour = in_MHC)) + geom_vline(xintercept = 0, linetype = "dotted") +
      geom_errorbarh(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se), height = 0) + geom_point(aes(shape = tier), size = 2.2) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "firebrick"), name = "extended MHC") +
      labs(x = "MR effect on RA risk per SD methylation (log OR, 95% CI)", y = NULL, shape = "tier") + theme_bw(base_size = 10)
    ggsave(file.path(fig_sx, sprintf("mr_screen_forest_%s.png", sx)), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
  }
  p2 <- ggplot(pr, aes(x = b, y = -log10(pval), colour = in_MHC)) + geom_point(alpha = 0.7, size = 1.6) +
    geom_hline(yintercept = -log10(max(pr$pval[pr$FDR_stratum < FDR_CUT], 0)), linetype = "dashed") +
    scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "firebrick"), name = "extended MHC") +
    labs(x = "MR effect on RA risk (log OR per SD methylation)", y = "-log10 p (primary MR estimate)") + theme_bw(base_size = 11)
  ggsave(file.path(fig_sx, sprintf("mr_screen_volcano_%s.png", sx)), p2, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
}
summ <- rbindlist(summ); fwrite(summ, file.path(DIR$tab, "mr_screen_summary.csv")); print(summ)
log("DONE")
