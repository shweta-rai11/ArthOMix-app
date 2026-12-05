#!/usr/bin/env Rscript
# 03_celldmc_cell_specific_dmc.R -- cell-type-specific differential
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(EpiDISH) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION")
DIR$tab <- file.path(STAGE_DIR, "TABLE"); DIR$fig <- file.path(STAGE_DIR, "FIGURE")
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro")

beta <- readRDS(F$beta_rds)
pheno_ct <- as.data.table(readRDS(F$pheno_celltype_rds))
keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno_ct <- pheno_ct[keep_smoke]
pheno_ct[, group := factor(group, levels = c("Control", "RA"))]

run_sex <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s ===", SEX_LABEL))
  ph <- droplevels(pheno_ct[sex == SEX_LVL])
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  beta_s <- beta[, ph$gsm, drop = FALSE]
  pheno.v <- as.numeric(ph$group == "RA")
  frac.m <- as.matrix(ph[, CELLTYPES, with = FALSE])
  cov.mod <- model.matrix(~ age + smoking, data = ph)[, -1, drop = FALSE]
  log(sprintf("%s: CellDMC on %d probes x %d samples, %d cell types, cov.mod cols: %s",
              SEX_LABEL, nrow(beta_s), ncol(beta_s), ncol(frac.m), paste(colnames(cov.mod), collapse = ", ")))

  t0 <- Sys.time()
  cdmc <- CellDMC(beta.m = beta_s, pheno.v = pheno.v, frac.m = frac.m, cov.mod = cov.mod,
                  adjPMethod = "fdr", adjPThresh = 0.05, mc.cores = PARAM$cores)
  log(sprintf("%s: CellDMC done in %.1f min", SEX_LABEL, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  dmct <- as.data.table(cdmc$dmct, keep.rownames = "cpg")
  sig_by_ct <- sapply(CELLTYPES, function(ct) sum(dmct[[ct]] != 0))
  n_sig_any <- sum(rowSums(as.matrix(dmct[, ..CELLTYPES]) != 0) > 0)
  log(sprintf("%s: significant cell-type-specific DMCs (FDR<0.05) by cell type: %s | any cell type: %d / %d probes tested",
              SEX_LABEL, paste(sprintf("%s=%d", CELLTYPES, sig_by_ct), collapse = ", "), n_sig_any, nrow(dmct)))

  fwrite(dmct, file.path(DIR$tab, sprintf("celldmc_dmct_%s.csv", SEX_LABEL)))
  for (ct in CELLTYPES) {
    coe <- as.data.table(cdmc$coe[[ct]], keep.rownames = "cpg")
    fwrite(coe, file.path(DIR$tab, sprintf("celldmc_coef_%s_%s.csv", SEX_LABEL, ct)))
  }
  summ <- data.table(sex = SEX_LABEL, celltype = CELLTYPES, n_sig_dmc = sig_by_ct, n_tested = nrow(dmct))
  summ <- rbind(summ, data.table(sex = SEX_LABEL, celltype = "ANY", n_sig_dmc = n_sig_any, n_tested = nrow(dmct)))
  summ
}

all_summ <- rbind(run_sex("F", "female", F$split_female_rds), run_sex("M", "male", F$split_male_rds))
fwrite(all_summ, file.path(DIR$tab, "celldmc_summary.csv"))
print(all_summ)
log("DONE")
