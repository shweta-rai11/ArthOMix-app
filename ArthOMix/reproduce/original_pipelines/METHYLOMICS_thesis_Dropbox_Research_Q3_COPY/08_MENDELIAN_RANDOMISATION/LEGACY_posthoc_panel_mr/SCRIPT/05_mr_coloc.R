#!/usr/bin/env Rscript
# 05_mr_coloc.R — colocalization (coloc.abf) between the GoDMC cis-mQTL
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
if (!requireNamespace("coloc", quietly = TRUE)) install.packages("coloc")
suppressMessages({ library(data.table); library(coloc) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. CpGs to run coloc for: every CpG that reached MR (08_mr_instrument_prep output) ----
harmonised <- readRDS(F$mr_harmonised_rds)
cpgs <- unique(harmonised$exposure)
cpg_pos <- readRDS(F$cpg_pos_rds)[cpg %in% cpgs]
outcome_meta <- readRDS(F$mr_outcome_meta_rds)
stopifnot(!is.na(outcome_meta$ncase), !is.na(outcome_meta$ncontrol))
s_ra <- outcome_meta$ncase / (outcome_meta$ncase + outcome_meta$ncontrol)
log(sprintf("coloc will run for %d CpGs against outcome id=%s (%s, ncase=%d, ncontrol=%d, s=%.4f)",
            length(cpgs), outcome_meta$id, outcome_meta$trait, outcome_meta$ncase, outcome_meta$ncontrol, s_ra))

CIS_WINDOW_BP <- 1e6  # same window as instrument selection (02_mr_instrument_prep.R), for consistency

## ---- 2. GoDMC cis region reader, from pre-extracted files (no subprocess) ----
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
