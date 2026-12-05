#!/usr/bin/env Rscript
# 09_dmp_sva_interaction.R -- SVA-adjusted sex x group interaction model, the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(bacon); library(sva); library(matrixStats)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. load, drop unresolved smoking, restrict to training fold (as in 07) --
log("loading beta_raw.rds, pheno_celltype.rds, gene annotation")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
stopifnot(all(celltypes %in% names(pheno)))

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- data.table(cpg = rownames(pf), gene = pf$gene)
gene_map[gene == "", gene := NA_character_]
gene_map <- gene_map[cpg %in% rownames(beta)]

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
full_form <- as.formula(paste("~ group * sex + age + smoking +", paste(adj_ct, collapse = " + ")))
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
coef_name <- "groupRA:sexM"
stopifnot(coef_name %in% colnames(design))

log("fitting genome-wide model")
fit <- eBayes(lmFit(M, design))
bc  <- bacon(teststatistics = fit$t[, coef_name])

# per-sex descriptive Delta-beta (RA - Control), as in the stage-03 panel
isF <- pheno$sex == "F"; isRA <- pheno$group == "RA"
tt <- data.table(
  cpg          = rownames(M),
  logFC_M      = fit$coefficients[, coef_name],
  dbeta_female = rowMeans(beta[,  isF &  isRA, drop = FALSE]) - rowMeans(beta[,  isF & !isRA, drop = FALSE]),
  dbeta_male   = rowMeans(beta[, !isF &  isRA, drop = FALSE]) - rowMeans(beta[, !isF & !isRA, drop = FALSE]),
  t            = fit$t[, coef_name],
  p_raw        = fit$p.value[, coef_name],
  p_bacon      = as.numeric(bacon::pval(bc, corrected = TRUE))
)
tt[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
tt <- merge(tt, gene_map, by = "cpg", all.x = TRUE)
setorder(tt, p_bacon)

lambda_gc <- function(p) median(qchisq(1 - p, df = 1), na.rm = TRUE) / qchisq(0.5, df = 1)
stats <- data.table(model = "interaction_sva", n = nrow(pheno), n_sv = sv_obj$n.sv, n_cpg = nrow(tt),
                    bacon_bias = as.numeric(bacon::bias(bc))[1], bacon_inflation = as.numeric(bacon::inflation(bc))[1],
                    lambda_raw = lambda_gc(tt$p_raw), lambda_bacon = lambda_gc(tt$p_bacon),
                    n_bonf_bacon = sum(tt$p_bacon < 0.05 / nrow(tt)), n_fdr_bacon = sum(tt$fdr_bacon < 0.05),
                    n_suggestive_bacon = sum(tt$p_bacon < 1e-4), min_fdr_bacon = min(tt$fdr_bacon),
                    prop_p05_raw = mean(tt$p_raw < 0.05), prop_p05_bacon = mean(tt$p_bacon < 0.05))
print(stats)

## ---- 3. interaction-significant panel + comparison with the no-SV model -------
sig <- tt[fdr_bacon < 0.05]
sig[, dominant_sex := ifelse(abs(dbeta_female) >= abs(dbeta_male), "F", "M")]
log(sprintf("interaction panel (SVA): %d CpGs at FDR<0.05 | female-dominant=%d | male-dominant=%d",
            nrow(sig), sum(sig$dominant_sex == "F"), sum(sig$dominant_sex == "M")))

# the same CpG in the stage-03 interaction model fitted without surrogate variables
noSV <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "interaction_dmp_full.csv"))
cmp <- merge(noSV[, .(cpg, t_noSV = t, p_bacon_noSV = p_bacon, fdr_noSV = fdr_bacon)],
             tt[,   .(cpg, gene, dbeta_female, dbeta_male, t_SVA = t, p_raw_SVA = p_raw, p_bacon_SVA = p_bacon, fdr_SVA = fdr_bacon)], by = "cpg")
cmp <- cmp[fdr_noSV < 0.05 | fdr_SVA < 0.05]
cmp[, same_direction := sign(t_noSV) == sign(t_SVA)]
cmp[, status := fifelse(fdr_noSV < 0.05 & fdr_SVA < 0.05, "both",
                fifelse(fdr_noSV < 0.05, "noSV_only", "SVA_only"))]
setorder(cmp, p_bacon_noSV)
log(sprintf("no-SV vs SVA interaction panels: both=%d | no-SV only=%d | SVA only=%d | genome-wide t correlation=%.3f",
            sum(cmp$status == "both"), sum(cmp$status == "noSV_only"), sum(cmp$status == "SVA_only"),
            cor(noSV$t[match(tt$cpg, noSV$cpg)], tt$t)))
print(cmp)

fwrite(tt,    file.path(DIR$tab, "dmp_interaction_sva_full.csv"))
fwrite(stats, file.path(DIR$tab, "dmp_interaction_sva_calibration_stats.csv"))
fwrite(sig,   file.path(DIR$tab, "gene_panel_interaction_sva.csv"))
fwrite(cmp,   file.path(DIR$tab, "interaction_noSV_vs_SVA_comparison.csv"))
cat("Wrote dmp_interaction_sva_full.csv, dmp_interaction_sva_calibration_stats.csv, gene_panel_interaction_sva.csv, interaction_noSV_vs_SVA_comparison.csv\nDONE\n")
