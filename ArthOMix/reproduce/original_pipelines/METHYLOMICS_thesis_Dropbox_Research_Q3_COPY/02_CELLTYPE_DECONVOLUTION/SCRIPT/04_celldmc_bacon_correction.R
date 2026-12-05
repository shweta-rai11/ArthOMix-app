#!/usr/bin/env Rscript
# 04_celldmc_bacon_correction.R -- bacon bias/inflation correction (van
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(bacon) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro")

all_summ <- list()
for (sx in c("female", "male")) {
  dmct_list <- list()
  for (ct in CELLTYPES) {
    coe <- fread(file.path(DIR$tab, sprintf("celldmc_coef_%s_%s.csv", sx, ct)))
    bc <- bacon(teststatistics = coe$t)
    coe[, `:=`(p_bacon = as.numeric(bacon::pval(bc, corrected = TRUE)), lambda = as.numeric(bacon::inflation(bc))[1])]
    coe[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
    fwrite(coe, file.path(DIR$tab, sprintf("celldmc_coef_%s_%s_bacon.csv", sx, ct)))
    n_sig <- sum(coe$fdr_bacon < 0.05, na.rm = TRUE)
    log(sprintf("%s %-6s: raw lambda=%.2f, bacon-corrected significant CpGs (FDR<0.05) = %d (was %d before correction)",
                sx, ct, coe$lambda[1], n_sig, sum(coe$adjP < 0.05, na.rm = TRUE)))
    dmct_list[[ct]] <- data.table(cpg = coe$cpg, sig = coe$fdr_bacon < 0.05)
    all_summ[[length(all_summ) + 1]] <- data.table(sex = sx, celltype = ct, lambda_raw = coe$lambda[1], n_sig_raw = sum(coe$adjP < 0.05, na.rm = TRUE), n_sig_bacon = n_sig, n_tested = nrow(coe))
  }
  any_sig <- Reduce(`|`, lapply(dmct_list, `[[`, "sig"))
  log(sprintf("%s: any-cell-type significant DMCs after bacon correction: %d / %d probes", sx, sum(any_sig), length(any_sig)))
  all_summ[[length(all_summ) + 1]] <- data.table(sex = sx, celltype = "ANY", lambda_raw = NA_real_, n_sig_raw = NA_integer_, n_sig_bacon = sum(any_sig), n_tested = length(any_sig))
}
summ <- rbindlist(all_summ)
fwrite(summ, file.path(DIR$tab, "celldmc_summary_bacon.csv"))
print(summ)
log("DONE")
