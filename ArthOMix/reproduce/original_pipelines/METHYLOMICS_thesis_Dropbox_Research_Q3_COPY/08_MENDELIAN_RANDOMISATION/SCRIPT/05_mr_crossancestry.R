#!/usr/bin/env Rscript
# 05_mr_crossancestry.R -- do the MR-prioritised CpGs' causal estimates hold
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(TwoSampleMR); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
OUTCOMES <- c(okada_eur = "ieu-a-832", bbj_eas = "bbj-a-151")
fs <- rbind(fread(file.path(DIR$tab, "FS_input_female.csv"))[, sex := "female"], fread(file.path(DIR$tab, "FS_input_male.csv"))[, sex := "male"])
dat <- readRDS(F$mr_screen_harmonised_rds); dat <- dat[dat$exposure %in% fs$cpg, ]
exp_cols <- grep("\\.exposure$|^SNP$|^exposure$|^id\\.exposure$", names(dat), value = TRUE)
exp_dat <- unique(dat[, exp_cols]); exp_dat$eaf.exposure <- as.numeric(exp_dat$eaf.exposure)
log(sprintf("%d instruments for %d MR-prioritised CpGs", nrow(exp_dat), length(unique(exp_dat$exposure))))
primary_of <- function(d) {
  rbindlist(lapply(unique(d$exposure), function(id) { s <- d[d$exposure == id, ]; n <- nrow(s)
    r <- tryCatch(mr(s, method_list = if (n == 1) "mr_wald_ratio" else "mr_ivw"), error = function(e) NULL)
    if (is.null(r) || nrow(r) == 0) return(NULL)
    data.table(cpg = id, n_snp = n, b = r$b[1], se = r$se[1], pval = r$pval[1], eaf_gap = mean(abs(s$eaf.exposure - s$eaf.outcome), na.rm = TRUE)) }))
}
status <- list(); res <- list()
for (nm in names(OUTCOMES)) {
  out <- tryCatch(extract_outcome_data(snps = unique(exp_dat$SNP), outcomes = OUTCOMES[[nm]]), error = function(e) { log(sprintf("%s: OpenGWAS fetch failed: %s", nm, conditionMessage(e))); NULL })
  if (is.null(out) || nrow(out) == 0) { status[[nm]] <- data.table(outcome = nm, id = OUTCOMES[[nm]], status = "fetch failed / no SNPs", n_snps_found = 0L); next }
  h <- harmonise_data(exp_dat, out, action = 2); h <- h[h$mr_keep, ]
  r <- primary_of(h); setnames(r, c("n_snp", "b", "se", "pval", "eaf_gap"), paste0(c("n_snp", "b", "se", "pval", "eaf_gap"), "_", nm))
  res[[nm]] <- r; status[[nm]] <- data.table(outcome = nm, id = OUTCOMES[[nm]], status = "ok", n_snps_found = length(unique(out$SNP)))
  log(sprintf("%s: %d/%d instrument SNPs found, %d CpGs estimated", nm, length(unique(out$SNP)), length(unique(exp_dat$SNP)), nrow(r)))
}
fwrite(rbindlist(status), file.path(DIR$tab, "crossancestry_status.csv")); print(rbindlist(status))
base <- fs[, .(cpg, sex, gene, in_MHC, n_snp_ishigaki_eur = n_snp, b_ishigaki_eur = b, se_ishigaki_eur = se, pval_ishigaki_eur = pval, FDR_ishigaki_eur = FDR_stratum)]
for (nm in names(res)) base <- merge(base, res[[nm]], by = "cpg", all.x = TRUE)
if ("b_bbj_eas" %in% names(base)) base[, `:=`(same_direction_eas = sign(b_ishigaki_eur) == sign(b_bbj_eas), nominal_eas = pval_bbj_eas < 0.05)]
if ("b_okada_eur" %in% names(base)) base[, `:=`(same_direction_okada = sign(b_ishigaki_eur) == sign(b_okada_eur), nominal_okada = pval_okada_eur < 0.05)]
fwrite(base[order(sex, pval_ishigaki_eur)], file.path(DIR$tab, "crossancestry_mr_estimates.csv"))
summ <- base[, .(n_cpgs = .N,
                 n_estimable_okada = if ("b_okada_eur" %in% names(base)) sum(!is.na(b_okada_eur)) else NA_integer_,
                 n_same_direction_okada = if ("b_okada_eur" %in% names(base)) sum(same_direction_okada, na.rm = TRUE) else NA_integer_,
                 n_nominal_okada = if ("b_okada_eur" %in% names(base)) sum(nominal_okada, na.rm = TRUE) else NA_integer_,
                 n_estimable_eas = if ("b_bbj_eas" %in% names(base)) sum(!is.na(b_bbj_eas)) else NA_integer_,
                 n_same_direction_eas = if ("b_bbj_eas" %in% names(base)) sum(same_direction_eas, na.rm = TRUE) else NA_integer_,
                 n_nominal_eas = if ("b_bbj_eas" %in% names(base)) sum(nominal_eas, na.rm = TRUE) else NA_integer_,
                 median_eaf_gap_eas = if ("eaf_gap_bbj_eas" %in% names(base)) round(median(eaf_gap_bbj_eas, na.rm = TRUE), 3) else NA_real_), by = sex]
fwrite(summ, file.path(DIR$tab, "crossancestry_summary.csv")); print(summ)
if ("b_bbj_eas" %in% names(base) && any(!is.na(base$b_bbj_eas))) {
  pd <- base[!is.na(b_bbj_eas)]
  p <- ggplot(pd, aes(x = b_ishigaki_eur, y = b_bbj_eas, colour = in_MHC)) + geom_abline(linetype = "dotted") + geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_errorbar(aes(ymin = b_bbj_eas - 1.96 * se_bbj_eas, ymax = b_bbj_eas + 1.96 * se_bbj_eas), width = 0, alpha = 0.5) +
    geom_errorbarh(aes(xmin = b_ishigaki_eur - 1.96 * se_ishigaki_eur, xmax = b_ishigaki_eur + 1.96 * se_ishigaki_eur), height = 0, alpha = 0.5) +
    geom_point(aes(shape = sex), size = 2) + scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "firebrick"), name = "extended MHC") +
    labs(x = "MR effect, Ishigaki 2022 European (log OR)", y = "MR effect, Biobank Japan East Asian (log OR)") + theme_bw(base_size = 11)
  ggsave(file.path(DIR$fig, "crossancestry_eur_vs_eas.png"), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
}
log("DONE")
