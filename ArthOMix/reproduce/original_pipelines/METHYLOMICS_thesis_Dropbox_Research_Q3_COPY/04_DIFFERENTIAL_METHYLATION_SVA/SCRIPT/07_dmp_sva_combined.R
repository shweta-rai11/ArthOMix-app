#!/usr/bin/env Rscript
# 07_dmp_sva_combined.R -- combined (both-sex) SVA-adjusted DMP model, the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(bacon); library(sva); library(matrixStats)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. load, drop unresolved smoking, restrict to training fold (as in 01) --
log("loading beta_raw.rds, pheno_celltype.rds")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
stopifnot(all(celltypes %in% names(pheno)))

n0 <- nrow(pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
stopifnot(n0 - nrow(pheno) == 2)
pheno <- pheno[gsm %in% train_gsms()]
beta  <- beta[, pheno$gsm]
gc()
log(sprintf("training fold, both sexes: %d samples (%d F, %d M; %d RA, %d Control)", nrow(pheno),
            sum(pheno$sex == "F"), sum(pheno$sex == "M"), sum(pheno$group == "RA"), sum(pheno$group == "Control")))

pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, sex     := factor(sex,   levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]

ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
ref_ct   <- names(which.max(ct_means))
adj_ct   <- setdiff(celltypes, ref_ct)
log(sprintf("cell-type covariates: %s as implicit reference; adjusting for: %s", ref_ct, paste(adj_ct, collapse = ", ")))

eps <- 1e-6
M <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(M / (1 - M))

## ---- 2. SVA + limma + bacon ---------------------------------------------------
full_form <- as.formula(paste("~ group + sex + age + smoking +", paste(adj_ct, collapse = " + ")))
null_form <- as.formula(paste("~ sex + age + smoking +", paste(adj_ct, collapse = " + ")))
mod  <- model.matrix(full_form, data = pheno)
mod0 <- model.matrix(null_form, data = pheno)

topv <- order(matrixStats::rowVars(M), decreasing = TRUE)[1:20000]
log("estimating surrogate variables (sva, top 20000 variable probes)")
sv_obj <- sva::sva(M[topv, ], mod = mod, mod0 = mod0, method = "irw", B = 5)
log(sprintf("sva estimated %d surrogate variables", sv_obj$n.sv))

design <- mod
if (sv_obj$n.sv > 0) {
  sv_df <- as.data.frame(sv_obj$sv)
  colnames(sv_df) <- paste0("SV", seq_len(ncol(sv_df)))
  design <- cbind(mod, sv_df)
}
coef_name <- "groupRA"
stopifnot(coef_name %in% colnames(design))

log("fitting genome-wide model")
fit <- eBayes(lmFit(M, design))
bc  <- bacon(teststatistics = fit$t[, coef_name])

tt <- data.table(
  cpg     = rownames(M),
  logFC_M = fit$coefficients[, coef_name],
  dbeta   = rowMeans(beta[, pheno$group == "RA", drop = FALSE]) - rowMeans(beta[, pheno$group == "Control", drop = FALSE]),
  t       = fit$t[, coef_name],
  p_raw   = fit$p.value[, coef_name],
  p_bacon = as.numeric(bacon::pval(bc, corrected = TRUE))
)
tt[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
setorder(tt, p_bacon)

lambda_gc <- function(p) median(qchisq(1 - p, df = 1), na.rm = TRUE) / qchisq(0.5, df = 1)
stats <- data.table(model = "combined_sva", n = nrow(pheno), n_sv = sv_obj$n.sv, n_cpg = nrow(tt),
                    bacon_bias = as.numeric(bacon::bias(bc))[1], bacon_inflation = as.numeric(bacon::inflation(bc))[1],
                    lambda_raw = lambda_gc(tt$p_raw), lambda_bacon = lambda_gc(tt$p_bacon),
                    n_bonf_bacon = sum(tt$p_bacon < 0.05 / nrow(tt)), n_fdr_bacon = sum(tt$fdr_bacon < 0.05),
                    n_suggestive_bacon = sum(tt$p_bacon < 1e-4), min_fdr_bacon = min(tt$fdr_bacon),
                    prop_p05_raw = mean(tt$p_raw < 0.05), prop_p05_bacon = mean(tt$p_bacon < 0.05))
print(stats)

fwrite(tt,    file.path(DIR$tab, "dmp_combined_full.csv"))
fwrite(stats, file.path(DIR$tab, "dmp_combined_calibration_stats.csv"))
cat("Wrote dmp_combined_full.csv, dmp_combined_calibration_stats.csv\nDONE\n")
