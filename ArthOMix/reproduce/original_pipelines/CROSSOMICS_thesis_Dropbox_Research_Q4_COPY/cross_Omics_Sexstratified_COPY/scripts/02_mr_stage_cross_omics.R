#!/usr/bin/env Rscript
# =============================================================================
# 02_mr_stage_cross_omics.R
#
# Cross-omics convergence AT THE CAUSAL-INFERENCE (MR) STAGE ITSELF, not just
# at the observational (DEG/DMP/DMR) stage.
#
# Motivation: 01_cross_omics_eqtl_mqtl_biomarkers.R showed that this chapter's
# existing eQTL-MR gene panel (33 unique genes, FDR<0.05, male+female union)
# and existing mQTL-MR CpG panel (21 candidate CpGs, from script07's ML
# feature-selection ensemble) share ZERO genes -- confirmed directly by
# intersecting the eQTL-MR panel against the FULL eQTL-MR-tested gene
# universe (1478 male / 1477 female genes; MR_{sex}_TABLE2_results_allmethods.csv)
# and the mQTL candidate genes: still zero overlap. This is not a coincidence
# of significance filtering -- the two MR analyses were run on entirely
# disjoint target sets by original design (genome-wide eQTLGen scan vs. a
# small ML-selected CpG panel), so no gene in the existing pipeline output
# has both an eQTL-MR estimate and an mQTL-MR estimate to compare.
#
# This script closes that gap for the eQTL-MR-significant gene set (33 genes,
# union of MR_causal_FDR_{male,female}.csv) by asking, at the genetic-
# instrument level: does each of these genes ALSO carry detectable cis-mQTL
# genetic architecture (GoDMC, Min et al. 2021), and if so, does that
# methylation show a genetically-instrumented causal effect on RA using the
# SAME outcome GWAS (Ishigaki et al. 2022, GCST90132223) and the SAME
# cis-window/significance conventions already established in
# script08_mendelian_randomization/08_mr_instrument_prep.R?
#
# DESIGN CONSTRAINT, STATED EXPLICITLY: the original mQTL-MR design
# (08_mr_instrument_prep.R) LD-clumps each CpG's candidate instruments via
# ieugwasr::ld_clump(), which calls the OpenGWAS API and requires an
# OPENGWAS_JWT credential. That credential is NOT set in this environment
# (checked directly: `Sys.getenv("OPENGWAS_JWT")` is empty), so that step
# cannot be run here. This script uses a single-instrument (lead cis-SNP per
# CpG, minimum GoDMC p-value) design instead: LD clumping exists to remove
# correlated SNPs from a MULTI-instrument set, so it is not needed when only
# one instrument is used per CpG by construction. This mirrors, rather than
# invents, existing pipeline practice: 6 of the 8 CpGs in the original
# mr_estimates_{male,female}.csv already used exactly this "Wald ratio"
# single-instrument method because only one qualifying instrument existed
# for them. All estimates below use the same method for the same reason
# scaled to more CpGs, not a new or looser method.
#
# Everything else matches 08_mr_instrument_prep.R / 08b / 08c exactly: same
# GoDMC candidate-list source, same cis window (+/-1Mb) and significance
# threshold (P<5e-8, at least as strict as GoDMC's own P<1e-8 cis flag), same
# outcome GWAS and file (Ishigaki et al. 2022, local GRCh37 flat file, no
# OpenGWAS call), same harmonisation package (TwoSampleMR::harmonise_data(),
# action=2: palindromic SNPs dropped, not guessed, since the outcome file has
# no per-SNP EAF), same F>=10 instrument-strength filter, same Steiger
# filtering, same BH-FDR correction (now across this gene panel's tests).
# =============================================================================
suppressMessages({
  library(data.table); library(TwoSampleMR)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

Q3  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"
OUT <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY/cross_Omics_Sexstratified_COPY"
MIN_F_STAT <- 10  # matches 08_mr_instrument_prep.R

## ---- 1. lead cis-mQTL instrument per CpG (already extracted; see console log
##          in this session for the extraction commands: GoDMC assoc_meta_all.csv.gz
##          filtered to cistrans==TRUE, pval<5e-8, within 1Mb of the CpG,
##          ChAMPdata cpg position, minimum p-value SNP retained per CpG) ------
lead <- fread(file.path(OUT, "data", "eqtl_sig_genes_lead_snps.csv"))
rsid_lookup <- fread(file.path(OUT, "data", "lead_snp_rsid_lookup.csv"))
setnames(rsid_lookup, "name", "snp")
lead <- merge(lead, rsid_lookup[, .(snp, rsid, snp_qc)], by = "snp", all.x = TRUE)

n_no_rsid <- sum(is.na(lead$rsid) | !grepl("^rs", lead$rsid))
log(sprintf("%d/%d lead SNPs have no true dbSNP rsid -- dropped (untyped indels / absent from snps.csv.gz), same rule as 08_mr_instrument_prep.R", n_no_rsid, nrow(lead)))
lead <- lead[!is.na(rsid) & grepl("^rs", rsid)]
log(sprintf("%d CpGs (%d genes) retain a usable rsid-resolved lead instrument", nrow(lead), uniqueN(lead$gene)))

## ---- 2. format as exposure, F-stat filter (same MIN_F_STAT as 08) -----------
exp_dt <- lead[, .(SNP = rsid, cpg, gene, effect_allele = allele1, other_allele = allele2,
                    eaf = freq_a1, beta = beta_a1, se = se, pval = pval, samplesize = samplesize)]
exp_fmt <- format_data(
  as.data.frame(exp_dt), type = "exposure",
  snp_col = "SNP", phenotype_col = "cpg", id_col = "cpg",
  effect_allele_col = "effect_allele", other_allele_col = "other_allele",
  eaf_col = "eaf", beta_col = "beta", se_col = "se", pval_col = "pval",
  samplesize_col = "samplesize"
)
exp_fmt$F_stat <- (exp_fmt$beta.exposure / exp_fmt$se.exposure)^2
n_before <- nrow(exp_fmt)
exp_fmt <- exp_fmt[exp_fmt$F_stat >= MIN_F_STAT, ]
log(sprintf("%d/%d lead instruments retained after F>=%d filter", nrow(exp_fmt), n_before, MIN_F_STAT))

## ---- 3. outcome: Ishigaki et al. 2022 RA GWAS, local file, no OpenGWAS call -
ra_gwas <- file.path(Q3, "data", "raw", "ishigaki_ra_gwas", "GCST90132223_buildGRCh37.tsv.gz")
stopifnot("Ishigaki RA GWAS file not found" = file.exists(ra_gwas))
out_fmt <- read_outcome_data(
  snps = unique(exp_fmt$SNP), filename = ra_gwas, sep = "\t",
  snp_col = "variant_id", chr_col = "chromosome", pos_col = "base_pair_location",
  effect_allele_col = "effect_allele", other_allele_col = "other_allele",
  beta_col = "beta", se_col = "standard_error", pval_col = "p_value"
)
RA_NCASE <- 22350L; RA_NCONTROL <- 74823L
out_fmt$outcome <- "Rheumatoid arthritis || Ishigaki et al. 2022 (European) || GCST90132223"
out_fmt$id.outcome <- "GCST90132223"
out_fmt$samplesize.outcome <- RA_NCASE + RA_NCONTROL
out_fmt$ncase.outcome <- RA_NCASE
out_fmt$ncontrol.outcome <- RA_NCONTROL
log(sprintf("outcome SNPs extracted: %d / %d requested", nrow(out_fmt), uniqueN(exp_fmt$SNP)))

## ---- 4. harmonise (action=2: drop unresolvable palindromic SNPs, no OpenGWAS) -
harmonised <- harmonise_data(exp_fmt, out_fmt, action = 2)
n_dropped <- sum(!harmonised$mr_keep, na.rm = TRUE)
harmonised <- harmonised[harmonised$mr_keep, ]
log(sprintf("%d SNP-CpG-outcome rows retained after harmonisation (%d dropped, palindromic/unresolvable)", nrow(harmonised), n_dropped))

## ---- 5. Steiger filtering (methylation should explain more variance than RA) -
harmonised <- steiger_filtering(harmonised)
n_wrong_dir <- sum(!harmonised$steiger_dir, na.rm = TRUE)
log(sprintf("Steiger filtering flags %d/%d instrument(s) as outcome-driven (retained, flagged not dropped)", n_wrong_dir, nrow(harmonised)))

## ---- 6. MR estimation: single instrument per CpG -> Wald ratio --------------
res <- as.data.table(mr(harmonised, method_list = "mr_wald_ratio"))
gene_lookup <- unique(lead[, .(cpg, gene)])
setnames(gene_lookup, "cpg", "exposure")
res <- merge(res, gene_lookup, by = "exposure", all.x = TRUE)
res[, OR := exp(b)]; res[, OR_lo := exp(b - 1.96 * se)]; res[, OR_hi := exp(b + 1.96 * se)]
res[, FDR := p.adjust(pval, method = "BH")]
res[, mr_significant := FDR < 0.05]
# mr() output has no SNP column (already one row per exposure for Wald ratio);
# each exposure (CpG) has exactly one instrument by construction (lead-SNP
# design), so a straight join on exposure alone is unambiguous here.
steiger_cols <- as.data.table(harmonised)[, .(SNP, exposure, steiger_dir, steiger_pval)]
stopifnot("expected exactly one instrument SNP per exposure CpG" = !any(duplicated(steiger_cols$exposure)))
res <- merge(res, steiger_cols, by = "exposure", all.x = TRUE)
setnames(res, "exposure", "cpg")
setorder(res, pval)

fwrite(res, file.path(OUT, "results", "mr_stage_eqtl_significant_genes_mqtl_mr.csv"))

## ---- 7. per-gene summary (best CpG per gene) ---------------------------------
per_gene <- res[order(pval)][!duplicated(gene)]
fwrite(per_gene, file.path(OUT, "results", "mr_stage_cross_omics_per_gene_summary.csv"))

log("=== MR-stage cross-omics summary ===")
log(sprintf("CpGs with a usable single-instrument mQTL-MR estimate: %d, covering %d genes", nrow(res), uniqueN(res$gene)))
log(sprintf("of these, FDR<0.05 (BH across this test set): %d CpG(s) / %d gene(s)", sum(res$mr_significant), uniqueN(res[mr_significant == TRUE, gene])))
sig <- res[mr_significant == TRUE]
if (nrow(sig) > 0) {
  log("significant CpG-level mQTL-MR results (gene, cpg, OR, FDR):")
  print(sig[, .(gene, cpg, OR = round(OR, 3), pval = signif(pval, 3), FDR = signif(FDR, 3), steiger_dir)])
}
log("nominal (uncorrected p<0.05) hits, for context:")
print(res[pval < 0.05][, .(gene, cpg, OR = round(OR, 3), pval = signif(pval, 3), FDR = signif(FDR, 3))])

log("Wrote:")
log(file.path(OUT, "results", "mr_stage_eqtl_significant_genes_mqtl_mr.csv"))
log(file.path(OUT, "results", "mr_stage_cross_omics_per_gene_summary.csv"))
