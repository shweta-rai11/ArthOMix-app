#!/usr/bin/env Rscript
# 02_mr_instrument_prep.R -- cis-mQTL instruments for EVERY module x DMR
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(TwoSampleMR) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE); dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

CIS_PVAL <- 5e-8; CIS_WINDOW_BP <- 1e6; MIN_F_STAT <- 10
MHC_CHR <- "chr6"; MHC_START <- 25e6; MHC_END <- 34e6     # extended MHC, GRCh37

## ---- 1. candidate CpGs with sex membership ---------------------------------
conv_dir <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE")
find_cand_file <- function(sex_sfx) {
  f <- list.files(conv_dir, pattern = sprintf("^.+_module_x_dmr_common_probes_%s\\.csv$", sex_sfx), full.names = TRUE)
  if (length(f) != 1) stop(sprintf("expected exactly one %s candidate file in %s, found %d", sex_sfx, conv_dir, length(f)))
  f
}
cand_f <- fread(find_cand_file("female"))$cpg
cand_m <- fread(find_cand_file("male"))$cpg
cand <- data.table(cpg = union(cand_f, cand_m))
cand[, `:=`(in_female = cpg %in% cand_f, in_male = cpg %in% cand_m)]
log(sprintf("%d candidate CpGs: %d female, %d male, %d shared", nrow(cand), length(cand_f), length(cand_m), length(intersect(cand_f, cand_m))))

## ---- 2. CpG positions (ChAMPdata, hg19) --------------------------------------
if (!file.exists(F$cpg_pos_rds)) {
  suppressMessages(library(ChAMPdata)); data("probe.features", package = "ChAMPdata")
  pf <- as.data.table(probe.features, keep.rownames = "cpg")
  cpg_pos <- pf[, .(cpg, chr = as.character(CHR), pos = as.integer(MAPINFO), gene = as.character(gene))]
  cpg_pos[!grepl("^chr", chr), chr := paste0("chr", chr)]
  saveRDS(cpg_pos, F$cpg_pos_rds)
}
cpg_pos <- readRDS(F$cpg_pos_rds); cpg_pos[, gene := as.character(gene)]
cand <- merge(cand, cpg_pos[, .(cpg, chr, pos, gene)], by = "cpg", all.x = TRUE)
cand[, in_MHC := !is.na(chr) & chr == MHC_CHR & pos >= MHC_START & pos <= MHC_END]
log(sprintf("%d candidates in the extended MHC (chr6:25-34 Mb): female %d, male %d",
            sum(cand$in_MHC), sum(cand$in_MHC & cand$in_female), sum(cand$in_MHC & cand$in_male)))

## ---- 3. GoDMC cis associations (pre-extracted by 01_extract_godmc_subset.sh) --
rows_csv <- file.path(DIR$proc, "godmc_candidate_rows.csv"); rsid_csv <- file.path(DIR$proc, "godmc_snp_rsid_lookup.csv")
stopifnot("run 01_extract_godmc_subset.sh first" = file.exists(rows_csv) && file.exists(rsid_csv))
raw <- fread(rows_csv)[cpg %in% cand$cpg]
cand[, has_any_godmc_row := cpg %in% raw$cpg]
raw <- raw[cistrans == TRUE & pval < CIS_PVAL]
sp <- tstrsplit(raw$snp, ":", fixed = TRUE); raw[, `:=`(chr = sp[[1]], pos = as.integer(sp[[2]]))]
raw <- merge(raw, fread(rsid_csv)[, .(snp = name, rsid)], by = "snp", all.x = TRUE)
raw <- raw[!is.na(rsid) & grepl("^rs", rsid)]
raw <- merge(raw, cpg_pos[, .(cpg, cpg_chr = chr, cpg_pos = pos)], by = "cpg")
raw <- raw[chr == cpg_chr & abs(pos - cpg_pos) <= CIS_WINDOW_BP]
raw[, F_stat := (beta_a1 / se)^2]
raw <- raw[F_stat >= MIN_F_STAT]
cand[, has_cis_significant := cpg %in% raw$cpg]
log(sprintf("%d cis rows (p<%.0e, +/-%.0f kb verified, rsid, F>=%d) across %d CpGs", nrow(raw), CIS_PVAL, CIS_WINDOW_BP/1e3, MIN_F_STAT, uniqueN(raw$cpg)))

## ---- 4. independent instruments: GoDMC clumped flag, else lead SNP ------------
setorder(raw, cpg, pval)
inst <- rbindlist(lapply(split(raw, raw$cpg), function(d) {
  cl <- d[clumped == TRUE]
  if (nrow(cl) > 0) { cl[, instrument_source := "godmc_clumped"]; cl } else { d1 <- d[1]; d1[, instrument_source := "lead_snp"]; d1 }
}))
inst <- inst[!duplicated(inst[, .(cpg, rsid)])]
n_inst <- inst[, .(n_snp = .N, instrument_source = paste(sort(unique(instrument_source)), collapse = "+")), by = cpg]
log(sprintf("%d instruments across %d CpGs (median %.0f per CpG; %d CpGs from GoDMC clumped flag, %d from single lead SNP)",
            nrow(inst), nrow(n_inst), median(n_inst$n_snp), sum(n_inst$instrument_source == "godmc_clumped"), sum(n_inst$instrument_source == "lead_snp")))

exp_fmt <- format_data(as.data.frame(inst[, .(cpg, SNP = rsid, chr, pos, effect_allele = allele1, other_allele = allele2,
                                            eaf = freq_a1, beta = beta_a1, se, pval, samplesize)]),
                       type = "exposure", snp_col = "SNP", phenotype_col = "cpg", id_col = "cpg", chr_col = "chr", pos_col = "pos",
                       effect_allele_col = "effect_allele", other_allele_col = "other_allele", eaf_col = "eaf",
                       beta_col = "beta", se_col = "se", pval_col = "pval", samplesize_col = "samplesize")
exp_fmt$F_stat <- (exp_fmt$beta.exposure / exp_fmt$se.exposure)^2

## ---- 5. outcome: Ishigaki 2022 European RA GWAS (local file) -------------------
RA_ID <- "GCST90132223"; RA_TRAIT <- "Rheumatoid arthritis || Ishigaki et al. 2022 (European) || GCST90132223"
RA_NCASE <- 22350L; RA_NCONTROL <- 74823L
stopifnot("Ishigaki RA GWAS file missing (see config F$ra_gwas_tsv_gz)" = file.exists(F$ra_gwas_tsv_gz))
log(sprintf("reading outcome associations for %d instrument SNPs from %s", uniqueN(exp_fmt$SNP), basename(F$ra_gwas_tsv_gz)))
out_fmt <- read_outcome_data(snps = unique(exp_fmt$SNP), filename = F$ra_gwas_tsv_gz, sep = "\t",
                             snp_col = "variant_id", chr_col = "chromosome", pos_col = "base_pair_location",
                             effect_allele_col = "effect_allele", other_allele_col = "other_allele",
                             beta_col = "beta", se_col = "standard_error", pval_col = "p_value")
stopifnot(!is.null(out_fmt) && nrow(out_fmt) > 0)
out_fmt$outcome <- RA_TRAIT; out_fmt$id.outcome <- RA_ID
out_fmt$samplesize.outcome <- RA_NCASE + RA_NCONTROL; out_fmt$ncase.outcome <- RA_NCASE; out_fmt$ncontrol.outcome <- RA_NCONTROL
saveRDS(list(id = RA_ID, trait = RA_TRAIT, ncase = RA_NCASE, ncontrol = RA_NCONTROL), F$mr_outcome_meta_rds)
log(sprintf("%d/%d instrument SNPs found in the RA GWAS", uniqueN(out_fmt$SNP), uniqueN(exp_fmt$SNP)))

## ---- 6. harmonise + Steiger ----------------------------------------------------
dat <- harmonise_data(exp_fmt, out_fmt, action = 2)
dat <- dat[dat$mr_keep, ]
dat <- steiger_filtering(dat)
saveRDS(dat, F$mr_screen_harmonised_rds)
n_harm <- as.data.table(dat)[, .(n_snp = .N), by = .(cpg = exposure)]
cand <- merge(cand, n_harm, by = "cpg", all.x = TRUE); cand[is.na(n_snp), n_snp := 0L]
cand <- merge(cand, n_inst[, .(cpg, instrument_source)], by = "cpg", all.x = TRUE)
cand[, has_instrument := n_snp > 0]
fwrite(cand[order(-has_instrument, cpg)], file.path(DIR$tab, "mr_screen_candidate_coverage.csv"))
fwrite(n_harm[order(-n_snp)], file.path(DIR$tab, "mr_screen_instrument_counts.csv"))
log(sprintf("harmonised: %d SNP-CpG pairs, %d CpGs with >=1 instrument (female %d/%d, male %d/%d); tiers: 1 SNP=%d, 2=%d, >=3=%d",
            nrow(dat), sum(cand$has_instrument), sum(cand$has_instrument & cand$in_female), length(cand_f),
            sum(cand$has_instrument & cand$in_male), length(cand_m), sum(n_harm$n_snp == 1), sum(n_harm$n_snp == 2), sum(n_harm$n_snp >= 3)))
log(sprintf("saved %s", F$mr_screen_harmonised_rds))
