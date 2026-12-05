#!/usr/bin/env Rscript
# 08_module_summary_tables.R — one row per consolidated module per sex, joining
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
MHC <- c(28.5e6, 33.4e6)   # extended MHC, chr6, hg19

kme  <- fread(file.path(DIR$tab, "wgcna_kme_gs_all_cpgs.csv"))
sv   <- fread(file.path(DIR$tab, "module_trait_sv_sensitivity_check.csv"))[version == "merged"]
pres <- fread(file.path(DIR$tab, "wgcna_module_preservation_cross_sex.csv"))

out <- rbindlist(lapply(c("female", "male"), function(sx) {
  mt <- fread(file.path(DIR$tab, sprintf("module_trait_%s_merged10.csv", sx)))
  k  <- kme[sex == sx]

  ## network CpGs inside a region of the nominally seeded DMRcate run
  dmr <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", sprintf("dmr_%s_full.csv", sx)))[dmr_fdr < 0.05]
  setnames(dmr, "seqnames", "chr"); setkey(dmr, chr, start, end)
  k[, `:=`(start = pos, end = pos)]
  k[, in_region := cpg %in% foverlaps(k, dmr, by.x = c("chr", "start", "end"), nomatch = NULL)$cpg]
  log(sprintf("%s: %d of %d network CpGs lie inside one of %d regions", sx, sum(k$in_region), nrow(k), nrow(dmr)))

  per <- k[, {
    ft <- fisher.test(table(factor(k$module == .BY$module, c(TRUE, FALSE)), factor(k$in_region, c(TRUE, FALSE))))
    .(pct_positive_GS = round(100 * mean(GS_RA > 0), 1), n_hubs = sum(is_hub),
      n_chr6 = sum(chr == "chr6"), n_mhc = sum(chr == "chr6" & pos >= MHC[1] & pos <= MHC[2]),
      n_in_region = sum(in_region), pct_in_region = round(100 * mean(in_region), 1),
      region_OR = signif(unname(ft$estimate), 3), region_p = signif(ft$p.value, 3))
  }, by = module]

  s <- sv[sex == toupper(substr(sx, 1, 1)), .(module, t_RA, t_RA_adjSV, p_RA_adjSV, fdr_RA_adjSV, R2_by_SVs, cor_PC1 = cor_PC1.V1)]
  p <- pres[reference == sx, .(module, Zsummary, preservation)]
  d <- Reduce(function(a, b) merge(a, b, by = "module", all.x = TRUE), list(mt, s, per, p))
  d[, sex := sx][order(module == "grey", -abs(cor_RA))]
}))
setcolorder(out, "sex")
fwrite(out, file.path(DIR$tab, "wgcna_module_summary_by_sex.csv"))
log("wrote wgcna_module_summary_by_sex.csv")
print(out[, .(sex, module, n_cpgs, cor_RA = round(cor_RA, 3), fdr_RA = signif(fdr_RA, 2), t_RA_adjSV = round(t_RA_adjSV, 2),
              fdr_RA_adjSV = signif(fdr_RA_adjSV, 2), R2_by_SVs = round(R2_by_SVs, 2), pct_positive_GS, n_hubs, n_mhc, n_in_region, region_OR, Zsummary)])
