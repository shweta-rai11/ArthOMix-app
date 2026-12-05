#!/usr/bin/env Rscript
# =============================================================================
# 09g_celltype_adjust_internal.R -- adjust GSE42861's (internal/training)
# panel-CpG methylation to remove the granulocyte-fraction contribution,
# making it more directly comparable to GSE111942 (external), which is
# PBMC (peripheral blood mononuclear cells -- excludes granulocytes by
# density-gradient centrifugation).
#
# WHY: confirmed directly from GEO metadata (not assumed) that GSE42861's
# own tissue description is "peripheral blood leukocytes (PBLs)" -- whole
# blood leukocytes, including granulocytes -- while GSE111942 is
# explicitly PBMC. This is a real, large, mechanistically clear sample-type
# mismatch: this project's own EpiDISH cell-type deconvolution
# (script02_celltype, F$pheno_celltype_rds) estimates GSE42861's Neutro
# fraction at a mean of 0.70 (range 0.22-0.99) and Eosino at a mean of
# 0.0008 (occasionally up to 0.27) -- both granulocyte lineages, both
# structurally absent from a PBMC preparation. DNA methylation is highly
# cell-type-specific, so comparing PBL methylation directly to PBMC
# methylation confounds any disease signal with this compositional
# difference, independent of population/ancestry (Section 2.GG.4's other
# documented limitation).
#
# METHOD: for each panel CpG, fit M-value ~ Neutro + Eosino (linear
# regression across all 689 GSE42861 samples, using this project's already-
# computed EpiDISH proportions, script02), then subtract each sample's own
# fitted granulocyte contribution (coef_Neutro*Neutro_i + coef_Eosino*
# Eosino_i) from its M-value. This is equivalent to asking "what would this
# sample's methylation look like if its granulocyte fraction were zero,
# holding everything else about that sample fixed" -- the same logic as
# this project's existing age/smoking residualisation (Section 2.EE), just
# targeted at the compositional confound identified here rather than left
# as an unadjusted mismatch. Adjusted M-values are converted back to the
# beta scale so downstream scripts (09b-09f) need no logic changes, only a
# different input file.
#
# Run after 09a_process_internal_gse42861_frozen.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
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

STAGE_DIR <- file.path(ROOT, "script09_diagnostic_classifier")
fwrite(granulocyte_coefs, file.path(STAGE_DIR, "tables", "granulocyte_adjustment_coefficients.csv"))
saveRDS(list(beta = beta_adj, pheno = frozen$pheno), file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
log(sprintf("saved cell-type-adjusted internal panel data: %d CpGs x %d samples", nrow(beta_adj), ncol(beta_adj)))
log("DONE.")
