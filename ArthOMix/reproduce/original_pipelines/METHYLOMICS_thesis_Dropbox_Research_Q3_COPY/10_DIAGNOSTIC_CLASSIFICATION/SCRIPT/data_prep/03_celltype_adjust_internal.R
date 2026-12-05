#!/usr/bin/env Rscript
# 03_celltype_adjust_internal.R -- adjust GSE42861's (internal/training)
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_frozen.rds"))
pheno_ct <- readRDS(F$pheno_celltype_rds)
stopifnot(all(colnames(frozen$beta) %in% pheno_ct$gsm))
ct <- pheno_ct[match(colnames(frozen$beta), pheno_ct$gsm), ]
stopifnot(identical(ct$gsm, colnames(frozen$beta)))
log(sprintf("aligned cell-type proportions for %d samples (mean Neutro=%.3f, mean Eosino=%.4f)",
            nrow(ct), mean(ct$Neutro), mean(ct$Eosino)))

eps <- 1e-6
beta <- frozen$beta
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))

M_adj <- M
granulocyte_coefs <- data.table(cpg = rownames(M), coef_neutro = NA_real_, coef_eosino = NA_real_, r_squared = NA_real_)
for (i in seq_len(nrow(M))) {
  fit <- lm(M[i, ] ~ ct$Neutro + ct$Eosino)
  cf <- coef(fit)
  M_adj[i, ] <- M[i, ] - cf["ct$Neutro"] * ct$Neutro - cf["ct$Eosino"] * ct$Eosino
  granulocyte_coefs[i, `:=`(coef_neutro = cf["ct$Neutro"], coef_eosino = cf["ct$Eosino"], r_squared = summary(fit)$r.squared)]
}
log("granulocyte-fraction regression per panel CpG:")
print(granulocyte_coefs)

# back-transform to beta scale so downstream scripts' beta->M conversion is unchanged
beta_adj <- 1 / (1 + 2^(-M_adj))

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
fwrite(granulocyte_coefs, file.path(STAGE_DIR, "TABLE", "granulocyte_adjustment_coefficients.csv"))
saveRDS(list(beta = beta_adj, pheno = frozen$pheno), file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
log(sprintf("saved cell-type-adjusted internal panel data: %d CpGs x %d samples", nrow(beta_adj), ncol(beta_adj)))
log("DONE.")
