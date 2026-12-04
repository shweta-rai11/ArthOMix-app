#!/usr/bin/env Rscript
# =============================================================================
# 08d_mr_coloc.R — colocalization (coloc.abf) between the GoDMC cis-mQTL
# signal and the RA GWAS signal at each CpG carried into MR (08b/08c),
# implementing the check flagged as an unaddressed gap in
# METHODS_mendelian_randomization.md Section 2.FF.1/2.FF.4.
#
# Why this is needed on top of 08b/08c's MR estimates: a single cis-mQTL
# SNP can simultaneously associate with a nearby CpG's methylation AND with
# a neighbouring CpG's methylation or a nearby gene's expression, purely
# through LD -- MR-Egger/Cochran's Q cannot detect this at the 1-3
# instrument counts expected for most CpGs here (see 08b_mr_female.R's
# tiering comment). Colocalization asks a different question that does NOT
# require multiple genome-wide-significant instruments to be informative:
# across the full set of SNPs tested in the cis region (significant or
# not), do the methylation and RA association signals share one causal
# variant (PP.H4, supporting the MR result) or two distinct, LD-linked
# variants (PP.H3, undermining it)? This is precisely why coloc
# complements, rather than duplicates, the sparse-instrument tiering in
# 08b/08c -- it uses the region's full association profile, not just the
# clumped instrument set.
#
# RA side (dataset2): reads the SAME local Ishigaki et al. (2022)
# GCST90132223 file used by 08_mr_instrument_prep.R's outcome extraction
# (build GRCh37, matching GoDMC/ChAMPdata) -- confirmed by direct
# inspection to be real, complete summary statistics (13,297,690 data
# rows, not limited to genome-wide-significant hits), so the RA side of
# every region is as complete as the source data allows. This replaced an
# earlier draft of this script that queried ieugwasr::associations() live
# against OpenGWAS -- removed because Ishigaki et al. 2022 does not have a
# confirmed OpenGWAS entry, and the local file is both more reliable (no
# live-API/token dependency for this step) and denser than a REST region
# query would have been.
#
# GoDMC side (dataset1): reads the SAME assoc_meta_all.csv.gz used by
# 08_mr_instrument_prep.R's read_godmc_cis(), via the identical rsid-join
# adapter (real schema confirmed by direct inspection of the downloaded
# file -- see that script's header comment for the full account, including
# a real, reproduced system2()-hangs-on-this-exact-piped-command bug found
# and worked around during testing, not assumed away).
#
# IMPORTANT CAVEAT, upgraded here from a hypothetical to a confirmed fact
# by reading GoDMC's own README: assoc_meta_all.csv.gz is NOT an
# exhaustive dense scan of every SNP against every CpG. It is a *candidate
# list*: every contributing study's own per-cohort scan was thresholded at
# p<1e-5 before meta-analysis, and only cis associations passing that
# threshold in >=1 study (or trans in >=2 studies) were carried forward to
# the meta-analysis released here. So the GoDMC side of every coloc region
# below is denser than the MR instrument set (which is further restricted
# to genome-wide-significant, LD-clumped hits) but is NOT literally "every
# SNP tested in the region" -- coloc's power to distinguish PP.H3 from
# PP.H4 is bounded by this pre-filtering, a property of the GoDMC release
# itself, not a gap in this script, and should be reported alongside any
# PP.H4/PP.H3 estimate produced. The RA side does not carry this caveat
# (Ishigaki et al. 2022's file has no such per-SNP threshold applied).
#
# Run after 08_mr_instrument_prep.R (needs F$cpg_pos_rds, F$mr_harmonised_rds,
# F$mr_outcome_meta_rds, F$ra_gwas_tsv_gz) and independently of
# 08b_mr_female.R/08c_mr_male.R (does not depend on their output).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
if (!requireNamespace("coloc", quietly = TRUE)) install.packages("coloc")
suppressMessages({ library(data.table); library(coloc) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script08_mendelian_randomization")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")

## ---- 1. CpGs to run coloc for: every CpG that reached MR (08_mr_instrument_prep output) ----
harmonised <- readRDS(F$mr_harmonised_rds)
cpgs <- unique(harmonised$exposure)
cpg_pos <- readRDS(F$cpg_pos_rds)[cpg %in% cpgs]
outcome_meta <- readRDS(F$mr_outcome_meta_rds)
stopifnot(!is.na(outcome_meta$ncase), !is.na(outcome_meta$ncontrol))
s_ra <- outcome_meta$ncase / (outcome_meta$ncase + outcome_meta$ncontrol)
log(sprintf("coloc will run for %d CpGs against outcome id=%s (%s, ncase=%d, ncontrol=%d, s=%.4f)",
            length(cpgs), outcome_meta$id, outcome_meta$trait, outcome_meta$ncase, outcome_meta$ncontrol, s_ra))

CIS_WINDOW_BP <- 1e6  # same window as instrument selection (08_mr_instrument_prep.R), for consistency

## ---- 2. GoDMC cis region reader, from pre-extracted files (no subprocess) ----
# Reads the SAME pre-extracted files as 08_mr_instrument_prep.R's
# read_godmc_cis() (data/processed/godmc_candidate_rows.csv,
# godmc_snp_rsid_lookup.csv, produced once by 08a_extract_godmc_subset.sh),
# both loaded ONCE below and filtered per-CpG in memory -- not re-scanning
# the raw 5.9GB/204MB gzip files per CpG via fread(cmd=...)/system2(), both
# of which were found, by direct timed testing against the real files (see
# 08_mr_instrument_prep.R's header comment for the full account, including
# an extrapolated ~19-hour runtime for one fread(cmd=...) call that a plain
# shell script did in 35 seconds), to be unusably slow or unreliable at
# this scale -- confirmed again here: an earlier version of this script
# used the same live-grep approach per CpG and reproduced the identical
# pathology on the real file before being rewritten to this pre-extracted
# design. Unlike read_godmc_cis(), no p<5e-8 filter is applied here: coloc
# uses whatever of GoDMC's own candidate-list rows exist in the region
# (Section 2.FF.1/2.FF.4 -- denser than the MR instruments, not exhaustive).
godmc_candidate_rows <- fread(file.path(DIR$proc, "godmc_candidate_rows.csv"))
godmc_snp_rsid_lookup <- fread(file.path(DIR$proc, "godmc_snp_rsid_lookup.csv"))
log(sprintf("loaded pre-extracted GoDMC files: %d candidate rows, %d rsid lookups",
            nrow(godmc_candidate_rows), nrow(godmc_snp_rsid_lookup)))

read_godmc_region <- function(cpg_id, chr, pos, window = CIS_WINDOW_BP) {
  raw <- godmc_candidate_rows[cpg == cpg_id]
  if (nrow(raw) == 0) return(NULL)

  snp_parts <- tstrsplit(raw$snp, ":", fixed = TRUE)
  raw[, `:=`(snp_chr = snp_parts[[1]], snp_pos = as.integer(snp_parts[[2]]))]
  raw <- raw[snp_chr == chr & abs(snp_pos - pos) <= window]
  if (nrow(raw) == 0) return(NULL)

  raw <- merge(raw, godmc_snp_rsid_lookup[, .(snp = name, rsid)], by = "snp", all.x = TRUE)
  raw <- raw[!is.na(rsid) & grepl("^rs", rsid)]
  if (nrow(raw) == 0) return(NULL)

  data.table(SNP = raw$rsid, pos = raw$snp_pos, beta = raw$beta_a1, se = raw$se,
             eaf = raw$freq_a1, samplesize = raw$samplesize)
}

## ---- 2b. dense RA GWAS data, loaded ONCE for all CpGs -------------------------
# The full Ishigaki et al. (2022) GCST90132223 file (13,297,691 rows,
# confirmed by direct inspection) is read a single time here and filtered
# per-CpG in-memory below, rather than re-reading the ~310MB gz file once
# per CpG (read_outcome_data()-style full-file reads took ~70s each in
# testing; re-doing that 21 times would cost 20+ minutes for no benefit).
# No effect-allele-frequency or per-SNP N column exists in this file
# (confirmed by header inspection) -- MAF is therefore omitted from the RA
# side of the coloc.abf() call below (dataset2$type="cc" with beta/varbeta
# supplied directly does not require MAF; it is only needed when
# approximating a Bayes factor from p-values alone, which is not the case
# here).
log("loading full Ishigaki et al. 2022 RA GWAS file for regional coloc queries (large file, may take ~1 min)")
ra_gwas_full <- fread(
  F$ra_gwas_tsv_gz, select = c("variant_id", "chromosome", "base_pair_location", "beta", "standard_error"),
  col.names = c("SNP", "chr", "pos", "beta", "se")
)
log(sprintf("loaded %d RA GWAS rows", nrow(ra_gwas_full)))

## ---- 3. per-CpG coloc ---------------------------------------------------------
run_coloc_one <- function(cpg_id) {
  chr_num <- sub("^chr", "", cpg_pos[cpg == cpg_id, chr])
  pos <- cpg_pos[cpg == cpg_id, pos]

  meth <- tryCatch(read_godmc_region(cpg_id, paste0("chr", chr_num), pos), error = function(e) NULL)
  if (is.null(meth) || nrow(meth) < 10) {
    log(sprintf("%s: skipped, fewer than 10 GoDMC SNPs in +/-%.0fkb region (dense regional coverage unavailable)",
                cpg_id, CIS_WINDOW_BP / 1e3))
    return(NULL)
  }

  ra_region <- ra_gwas_full[chr == as.integer(chr_num) & abs(pos - cpg_pos[cpg == cpg_id, pos]) <= CIS_WINDOW_BP]
  if (nrow(ra_region) < 10) {
    log(sprintf("%s: skipped, fewer than 10 RA GWAS SNPs in the region", cpg_id))
    return(NULL)
  }

  common <- intersect(meth$SNP, ra_region$SNP)
  if (length(common) < 10) {
    log(sprintf("%s: skipped, only %d SNPs shared between GoDMC and RA GWAS regions (need >=10)", cpg_id, length(common)))
    return(NULL)
  }
  meth_c <- meth[SNP %in% common][!duplicated(SNP)][order(SNP)]
  ra_c   <- ra_region[SNP %in% common][!duplicated(SNP)][order(SNP)]
  stopifnot(identical(meth_c$SNP, ra_c$SNP))

  d1 <- list(snp = meth_c$SNP, beta = meth_c$beta, varbeta = meth_c$se^2,
             N = meth_c$samplesize, MAF = pmin(meth_c$eaf, 1 - meth_c$eaf), type = "quant")
  d2 <- list(snp = ra_c$SNP, beta = ra_c$beta, varbeta = ra_c$se^2, s = s_ra, type = "cc")

  res <- tryCatch(coloc.abf(dataset1 = d1, dataset2 = d2), error = function(e) {
    log(sprintf("%s: coloc.abf() failed: %s", cpg_id, conditionMessage(e))); NULL
  })
  if (is.null(res)) return(NULL)

  as.list(res$summary)
}

coloc_results <- rbindlist(lapply(cpgs, function(cpg_id) {
  r <- run_coloc_one(cpg_id)
  if (is.null(r)) return(NULL)
  data.table(cpg = cpg_id, nsnps = r$nsnps, PP.H0 = r$PP.H0.abf, PP.H1 = r$PP.H1.abf,
             PP.H2 = r$PP.H2.abf, PP.H3 = r$PP.H3.abf, PP.H4 = r$PP.H4.abf)
}), fill = TRUE)

if (nrow(coloc_results) == 0) {
  log("no CpG produced a coloc result -- most likely no GoDMC data present under DIR$godmc yet, or the ieugwasr region-query call needs adjusting for your installed version (see this script's header)")
} else {
  coloc_results[, verdict := fifelse(PP.H4 >= 0.8, "coloc-supported (shared causal variant)",
                              fifelse(PP.H3 >= 0.8, "coloc-refuted (distinct causal variants -- MR estimate may reflect LD-driven pleiotropy, not a real methylation effect)",
                                      "inconclusive (<0.8 posterior for either H3 or H4)"))]
  fwrite(coloc_results, file.path(DIR$tab, "coloc_results.csv"))
  print(coloc_results)
  log(sprintf("coloc completed for %d/%d CpGs; %d coloc-supported, %d coloc-refuted, %d inconclusive",
              nrow(coloc_results), length(cpgs),
              sum(coloc_results$verdict == "coloc-supported (shared causal variant)"),
              sum(grepl("^coloc-refuted", coloc_results$verdict)),
              sum(coloc_results$verdict == "inconclusive (<0.8 posterior for either H3 or H4)")))
}

log("DONE.")
