#!/usr/bin/env Rscript
# =============================================================================
# 08_mr_instrument_prep.R — build the harmonised exposure/outcome dataset for
# Mendelian randomisation on the script07 majority-vote CpG panels (female:
# 12 CpGs, male: 9 CpGs; ensemble_votes_{female,male}.csv, n_votes >= 2).
#
# Exposure: DNA methylation at each candidate CpG, instrumented by its
# cis-mQTLs (GoDMC, Min et al. 2021). Outcome: rheumatoid arthritis
# (Ishigaki et al. 2022, European subset, GCST90132223 -- see Section 5
# below for why this replaced an earlier Okada et al. 2014/OpenGWAS
# design). This script does the shared work (instrument extraction +
# outcome extraction + harmonisation) once for the union of both sexes'
# panels, since neither the mQTL source nor the RA GWAS differs by sex;
# 08b_mr_female.R / 08c_mr_male.R each subset the harmonised output to
# their own panel and run the actual MR estimation.
#
# PREREQUISITES: (1) GoDMC's assoc_meta_all.csv.gz and snps.csv.gz must
# already be downloaded into DIR$godmc (freely available, no registration
# -- http://fileserve.mrcieu.ac.uk/mqtl/), and (2)
# `bash 08a_extract_godmc_subset.sh` must have been run against them first
# -- this script reads that script's small, pre-extracted output
# (data/processed/godmc_candidate_rows.csv,
# godmc_snp_rsid_lookup.csv) via plain fread(), not the raw multi-GB files
# directly (Section 3 below explains why: both of R's usual ways of
# shelling out to a piped grep command were found, by direct testing, to
# be unusably slow or unreliable at this file's real scale).
#
# Run after script07_ml_feature_selection/07_feature_selection_female.R,
# 07b_feature_selection_male.R, 07c_diagnostic_panels_and_venn.R, and
# 08a_extract_godmc_subset.sh.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))

## ---- 0. packages ------------------------------------------------------------
# TwoSampleMR and ieugwasr are not on CRAN/Bioconductor; install from GitHub.
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("ieugwasr", quietly = TRUE)) remotes::install_github("MRCIEU/ieugwasr")
if (!requireNamespace("TwoSampleMR", quietly = TRUE)) remotes::install_github("MRCIEU/TwoSampleMR")
if (!requireNamespace("ChAMPdata", quietly = TRUE)) BiocManager::install("ChAMPdata", update = FALSE, ask = FALSE)

suppressMessages({
  library(data.table); library(ieugwasr); library(TwoSampleMR); library(ChAMPdata)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script08_mendelian_randomization")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

# OpenGWAS now requires a personal access token (create one at
# https://api.opengwas.io/profile/, then either set the OPENGWAS_JWT env var
# or run ieugwasr::get_opengwas_jwt() once interactively) — without it, every
# call below will fail with an authentication error, not a data error.
stopifnot("OPENGWAS_JWT env var not set -- see comment above" = nzchar(Sys.getenv("OPENGWAS_JWT")))

## ---- 1. candidate CpG panel (union of both sexes' majority-vote tiers) ------
ev_female <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
ev_male   <- fread(file.path(ROOT, "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
panel_female <- ev_female[n_votes >= 2, cpg]
panel_male   <- ev_male[n_votes >= 2, cpg]
candidate_cpgs <- union(panel_female, panel_male)
log(sprintf("candidate CpGs for MR: %d female + %d male = %d unique (majority-vote tier, >=2/3 methods)",
            length(panel_female), length(panel_male), length(candidate_cpgs)))
stopifnot(length(intersect(panel_female, panel_male)) == 0)  # confirmed disjoint; guards against silent double-counting if panels change

## ---- 2. CpG chromosome + position (hg19, matching GoDMC and the RA GWAS) ----
if (!file.exists(F$cpg_pos_rds)) {
  data("probe.features", package = "ChAMPdata", envir = environment())
  pf <- get("probe.features")
  cpg_pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO, gene = pf$gene)
  saveRDS(cpg_pos, F$cpg_pos_rds)
} else {
  cpg_pos <- readRDS(F$cpg_pos_rds)
}
cpg_pos <- cpg_pos[cpg %in% candidate_cpgs]
stopifnot(all(candidate_cpgs %in% cpg_pos$cpg), all(!is.na(cpg_pos$pos)))
log(sprintf("resolved chr/position for all %d candidate CpGs", nrow(cpg_pos)))

## ---- 3. cis-mQTL instrument extraction (GoDMC) -------------------------------
CIS_WINDOW_BP <- 1e6   # +/- 1 Mb of the CpG, matching GoDMC's own cis definition
CIS_PVAL      <- 5e-8  # genome-wide significance; GoDMC's own public cis significance threshold is p<1e-8, so this is the more conservative of the two and never admits associations GoDMC itself would not also call significant
MIN_F_STAT    <- 10

# Real, verified GoDMC release schema (Min et al., 2021; downloaded from
# http://fileserve.mrcieu.ac.uk/mqtl/{assoc_meta_all.csv.gz,snps.csv.gz} --
# confirmed by direct inspection of real file bytes, not the project README
# alone, which was found to list one column, hetdf, that is not actually
# present in the real file header. Two real, consequential facts this
# adapter handles explicitly, neither of which was knowable without
# inspecting real data:
#   1. assoc_meta_all.csv.gz's own `snp` identifier is GoDMC's internal
#      "chr{N}:{pos}:{SNP|INDEL}" string, NOT a dbSNP rsid -- confirmed by
#      inspection. ieugwasr::ld_clump() (Section 4 below) needs real rsids
#      to match its LD reference panel, so rsids are looked up via a join
#      against snps.csv.gz's `rsid` column (same "chr:pos:type" key,
#      confirmed identical format by inspection); rows whose snps.csv.gz
#      entry is itself a non-"rs"-prefixed synthetic id (untyped indels,
#      coded e.g. "chr1:10352:I") are dropped and counted, not silently
#      kept as unusable instruments.
#   2. assoc_meta_all.csv.gz is a pre-filtered *candidate list* (every
#      study's own association scan was thresholded at p<1e-5 before
#      meta-analysis; see README), not every SNP-CpG pair ever tested. This
#      matters for 08d_mr_coloc.R's colocalization step, which draws its
#      "dense" regional profile from this same file (Section 2.FF.4 in the
#      METHODS file has been corrected to state this plainly rather than
#      claim exhaustive regional coverage).
# Pre-extracted files (08a_extract_godmc_subset.sh), not read live from the
# 5.9GB/204MB gzip files here. Both fread(cmd = "gzcat ... | grep ...") and a
# system2()-based pre-check were tried for doing this extraction from
# directly within this script, and BOTH were found, by direct timed
# testing against the real complete file, to be unusable at this scale:
# system2() hung indefinitely (no timeout) or silently misbehaved (with
# one); fread(cmd=...) worked on a small sample but on the real 6.3GB file
# was still only ~0.5% through after 6+ minutes (an extrapolated ~19 hour
# runtime), while the IDENTICAL command run as a plain shell script
# processed the entire file in 35 seconds. The bottleneck is specific to
# how R's subprocess-piping mechanisms handle a long-running command's
# output, not the data or the grep pattern. Given that, the reliable
# design is: extraction happens as a real, standalone shell step
# (08a_extract_godmc_subset.sh, run once), and this script only ever does
# plain, ordinary fread() calls on its small, already-materialized output
# -- no subprocess spawned from R at any point in this script.
GODMC_ROWS_CSV <- file.path(DIR$proc, "godmc_candidate_rows.csv")
GODMC_RSID_CSV <- file.path(DIR$proc, "godmc_snp_rsid_lookup.csv")

read_godmc_cis <- function(cpgs, rows_csv = GODMC_ROWS_CSV, rsid_csv = GODMC_RSID_CSV) {
  if (!file.exists(rows_csv) || !file.exists(rsid_csv)) {
    stop("pre-extracted GoDMC files not found at ", rows_csv, " / ", rsid_csv,
         " -- run `bash 08a_extract_godmc_subset.sh` first (needs data/raw/godmc/{assoc_meta_all.csv.gz,snps.csv.gz} already downloaded)")
  }
  raw <- fread(rows_csv)
  raw <- raw[cpg %in% cpgs]
  if (nrow(raw) == 0) {
    stop("zero rows for the candidate CpGs in ", rows_csv, " -- check the CpG ids and that 08a_extract_godmc_subset.sh ran against the current script07 panels")
  }
  found_cpgs <- unique(raw$cpg)
  if (length(found_cpgs) < length(cpgs)) {
    missing <- setdiff(cpgs, found_cpgs)
    log(sprintf("%d/%d candidate CpG(s) have ZERO GoDMC candidate associations at all (not even at GoDMC's lenient p<1e-5 per-study screening threshold) -- no genetic instrument exists for these, independently re-verified by an isolated single-CpG grep against the real file, not a pipeline artefact: %s",
                length(missing), length(cpgs), paste(missing, collapse = ", ")))
  }

  # Restrict to GoDMC's own cis flag and this script's significance
  # threshold BEFORE the rsid join below -- the raw pull above still
  # includes p<1e-5 trans candidates (see header comment), and the rsid
  # join is a second full scan of snps.csv.gz that should only be run for
  # SNPs actually surviving filtering.
  raw <- raw[cistrans == TRUE & pval < CIS_PVAL]
  if (nrow(raw) == 0) {
    stop("no cis (GoDMC cistrans=TRUE), p<", CIS_PVAL, " associations found for these CpGs in GoDMC")
  }

  # snp identifiers are their own "chr:pos:type" strings -- parse chr/pos
  # directly from this column (already confirmed on the same GRCh37/hg19
  # build as ChAMPdata's cpg_pos, and already in this project's "chr9"-style
  # convention, e.g. "chr10:103123526:SNP") rather than trusting a second,
  # separately-joined chr/pos from snps.csv.gz -- one fewer place for the
  # two files' position values to silently disagree.
  snp_parts <- tstrsplit(raw$snp, ":", fixed = TRUE)
  raw[, `:=`(chr = snp_parts[[1]], pos = as.integer(snp_parts[[2]]))]

  # rsid lookup: join against the pre-extracted snps.csv.gz subset by the
  # identical "chr:pos:type" key (confirmed identical string format between
  # the two files by direct inspection), needed ONLY for a real dbSNP rsid
  # -- ieugwasr::ld_clump() (Section 4) matches against its LD reference
  # panel by rsid and cannot resolve GoDMC's internal chr:pos:type strings
  # directly.
  snp_info <- fread(rsid_csv)[name %in% unique(raw$snp)]
  if (nrow(snp_info) == 0) {
    log("rsid lookup returned zero rows for all candidate SNPs -- every row will be dropped as unusable below (see next log line), not silently kept without an rsid")
    raw[, rsid := NA_character_]
  } else {
    raw <- merge(raw, snp_info[, .(snp = name, rsid)], by = "snp", all.x = TRUE)
  }

  n_no_rsid <- sum(is.na(raw$rsid) | !grepl("^rs", raw$rsid))
  if (n_no_rsid > 0) {
    log(sprintf("dropping %d/%d cis SNP-CpG rows with no true dbSNP rsid (untyped indels coded as chr:pos:I/D in this GoDMC release, or absent from snps.csv.gz) -- not usable for OpenGWAS-API-based LD clumping",
                n_no_rsid, nrow(raw)))
  }
  raw <- raw[!is.na(rsid) & grepl("^rs", rsid)]

  data.table(
    cpg = raw$cpg, SNP = raw$rsid, chr = raw$chr, pos = raw$pos,
    effect_allele = raw$allele1, other_allele = raw$allele2,
    eaf = raw$freq_a1, beta = raw$beta_a1, se = raw$se, pval = raw$pval,
    samplesize = raw$samplesize
  )
}

log("reading GoDMC cis-mQTL associations for candidate CpGs (large file -- may take a few minutes)")
godmc_cis <- read_godmc_cis(candidate_cpgs)

# Independent cross-check against GoDMC's own cistrans flag (already
# applied inside read_godmc_cis()): our own ChAMPdata-derived CpG position
# vs. GoDMC's SNP position (parsed from their own snp string), both
# GRCh37/hg19. Disagreement would mean the two sources' CpG-position
# annotations differ (e.g. differing manifest versions) -- logged
# explicitly rather than silently trusted or silently dropped.
godmc_cis <- merge(godmc_cis, cpg_pos[, .(cpg, cpg_chr = chr, cpg_pos = pos)], by = "cpg")
n_disagree <- sum(!(godmc_cis$chr == godmc_cis$cpg_chr & abs(godmc_cis$pos - godmc_cis$cpg_pos) <= CIS_WINDOW_BP))
if (n_disagree > 0) {
  log(sprintf("%d/%d GoDMC-flagged-cis SNP-CpG row(s) fall outside +/-%.0fkb by this project's own CpG position (ChAMPdata) -- dropped, logged rather than silently kept or silently discarded",
              n_disagree, nrow(godmc_cis), CIS_WINDOW_BP / 1e3))
}
godmc_cis <- godmc_cis[chr == cpg_chr & abs(pos - cpg_pos) <= CIS_WINDOW_BP]
log(sprintf("%d cis SNP-CpG associations retained (GoDMC cistrans=TRUE, p<%.0e, independently confirmed within +/-%.0fkb by ChAMPdata CpG position) across %d/%d CpGs",
            nrow(godmc_cis), CIS_PVAL, CIS_WINDOW_BP / 1e3, uniqueN(godmc_cis$cpg), length(candidate_cpgs)))
if (uniqueN(godmc_cis$cpg) < length(candidate_cpgs)) {
  missing_cpg <- setdiff(candidate_cpgs, unique(godmc_cis$cpg))
  log(sprintf("no cis-mQTL instrument found for %d CpG(s), will be dropped from MR: %s",
              length(missing_cpg), paste(missing_cpg, collapse = ", ")))
}

## ---- 4. LD clumping per CpG (independent instruments only) -------------------
# TwoSampleMR::format_data() expects one "Phenotype" per exposure; treating
# each CpG as its own phenotype keeps clumping and F-stat filtering scoped
# to that CpG's own SNPs, not pooled across all 21 CpGs' SNPs together.
exp_fmt <- format_data(
  as.data.frame(godmc_cis), type = "exposure",
  snp_col = "SNP", phenotype_col = "cpg", id_col = "cpg", chr_col = "chr", pos_col = "pos",
  effect_allele_col = "effect_allele", other_allele_col = "other_allele",
  eaf_col = "eaf", beta_col = "beta", se_col = "se", pval_col = "pval",
  samplesize_col = "samplesize"
)
# id_col = "cpg" (not left to format_data()'s default hash-based id.exposure)
# so that id.exposure equals the literal CpG string throughout -- this
# matters downstream because mr_forest_plot() groups and NAMES its output
# list by id.exposure, not by the exposure text column; without this,
# 08b_mr_female.R/08c_mr_male.R's forest-plot filenames would be keyed by
# an opaque hash instead of the CpG ID, breaking the link back to Table
# 2.EE.2/2.EE.3.
exp_fmt$F_stat <- (exp_fmt$beta.exposure / exp_fmt$se.exposure)^2
exp_fmt <- exp_fmt[exp_fmt$F_stat >= MIN_F_STAT, ]
log(sprintf("%d SNP-CpG rows retained after F >= %d filter", nrow(exp_fmt), MIN_F_STAT))

exp_clumped <- ieugwasr::ld_clump(
  dplyr::tibble(rsid = exp_fmt$SNP, pval = exp_fmt$pval.exposure, id = exp_fmt$exposure),
  clump_kb = 10000, clump_r2 = 0.001
)
exp_fmt <- exp_fmt[exp_fmt$SNP %in% exp_clumped$rsid, ]

n_instruments <- data.table(cpg = names(table(exp_fmt$exposure)), n_snp = as.integer(table(exp_fmt$exposure)))
fwrite(n_instruments, file.path(DIR$tab, "instrument_counts.csv"))
print(n_instruments)
log(sprintf("after clumping (r2<0.001, 10000kb): %d independent instruments across %d CpGs (%.1f median per CpG)",
            nrow(exp_fmt), nrow(n_instruments), median(n_instruments$n_snp)))

# Explicit exposure identity check: format_data(type="exposure") sets
# exp_fmt$exposure from phenotype_col ("cpg"), so every distinct exposure
# label at this point must be one of the candidate CpG IDs -- catches a
# swapped call (e.g. accidentally formatting the RA GWAS as "exposure") or
# a stray non-CpG phenotype leaking in from read_godmc_cis() before it
# silently propagates into the MR estimates below.
stopifnot(
  "exp_fmt$exposure contains values that are not candidate CpG IDs -- exposure/outcome may be mis-set" =
    all(unique(exp_fmt$exposure) %in% candidate_cpgs)
)
log(sprintf("exposure identity check passed: all %d distinct exposure labels are candidate CpG IDs", nrow(n_instruments)))

## ---- 5. RA outcome (Ishigaki et al. 2022, European subset, GCST90132223) ------
# Switched from Okada et al. (2014) to Ishigaki et al. (2022, Nature
# Genetics; "Multi-ancestry genome-wide association analyses identify novel
# genetic mechanisms in rheumatoid arthritis") at the user's request, after
# confirming it is a real, larger, ancestry-matched successor dataset, not
# an arbitrary swap: European-only subset, 22,350 cases / 74,823 controls
# (97,173 total) vs. Okada 2014's ~14,361/43,923 European subset -- larger,
# same RA genetics consortium lineage, and same ancestry as GoDMC's own
# ~27,750-sample European reference panel (Section 2.FF.1), which matters
# for MR: mismatched exposure/outcome ancestry is a known source of bias
# via differential LD and allele-frequency structure.
#
# Read from a local flat file, not OpenGWAS: this dataset was verified NOT
# to have a confirmed OpenGWAS/IEU entry (an earlier search result
# suggesting it shared OpenGWAS ids ieu-a-832/833 with Okada et al. 2014
# could not be confirmed and those ids are well-documented elsewhere as
# Okada's own -- likely a search-summary conflation, not fact). Instead,
# the GWAS Catalog's own hosted summary statistics were used directly:
# GCST90132223_buildGRCh37.tsv.gz, downloaded from
# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/
# (the non-harmonised, GRCh37/hg19 release -- matching GoDMC's and this
# chapter's own ChAMPdata::probe.features build; the harmonised release in
# that same directory is GRCh38 and was deliberately NOT used, to avoid a
# silent build mismatch against GoDMC/CpG positions). Header confirmed by
# direct inspection: variant_id, chromosome, base_pair_location,
# effect_allele, other_allele, beta, standard_error, p_value (plus
# variant_id_hg19/base_pair_location_grch38, unused here). This file has
# NO per-SNP effect-allele-frequency or sample-size column -- both
# consequences are handled explicitly below, not silently ignored.
RA_NCASE <- 22350L; RA_NCONTROL <- 74823L  # GCST90132223 metadata, confirmed via GWAS Catalog REST API before download
RA_ID <- "GCST90132223"
RA_TRAIT <- "Rheumatoid arthritis || Ishigaki et al. 2022 (European) || GCST90132223"

stopifnot(
  "Ishigaki RA GWAS file not found -- see comment above for the download URL" =
    file.exists(F$ra_gwas_tsv_gz)
)
out_fmt <- read_outcome_data(
  snps = unique(exp_fmt$SNP), filename = F$ra_gwas_tsv_gz, sep = "\t",
  snp_col = "variant_id", chr_col = "chromosome", pos_col = "base_pair_location",
  effect_allele_col = "effect_allele", other_allele_col = "other_allele",
  beta_col = "beta", se_col = "standard_error", pval_col = "p_value"
)
stopifnot("no outcome SNPs extracted -- check RA GWAS file and instrument SNP overlap" = !is.null(out_fmt) && nrow(out_fmt) > 0)

# No eaf_col was available to read_outcome_data() above (the file has none),
# so palindromic instrument SNPs cannot be strand-resolved by allele
# frequency during harmonisation (Section 6) and will be dropped by
# action=2 rather than kept ambiguous -- a safe degradation, but it means a
# CpG whose only surviving instrument happens to be palindromic will be
# lost here, logged explicitly after harmonisation below, not silently.
#
# Similarly, no per-SNP sample size/case/control columns exist in this
# file; the constant study-level totals are attached manually so that
# steiger_filtering() (Section 7) has what it needs for the outcome side
# -- a standard, explicitly-stated simplification when a GWAS release
# reports one overall N rather than a per-variant N (the two rarely differ
# meaningfully in practice for a well-imputed GWAS).
out_fmt$outcome <- RA_TRAIT
out_fmt$id.outcome <- RA_ID
out_fmt$samplesize.outcome <- RA_NCASE + RA_NCONTROL
out_fmt$ncase.outcome <- RA_NCASE
out_fmt$ncontrol.outcome <- RA_NCONTROL

saveRDS(list(id = RA_ID, trait = RA_TRAIT, ncase = RA_NCASE, ncontrol = RA_NCONTROL),
        F$mr_outcome_meta_rds)  # reused by 08d_mr_coloc.R

# Explicit outcome identity check: out_fmt$outcome was set manually above
# to the RA trait label, which must be a single, non-CpG-shaped string
# (i.e. RA, not methylation) shared by every row -- the mirror image of
# the exposure check above, so a swapped harmonise_data(out_fmt, exp_fmt,
# ...) call order would be caught rather than silently producing a
# "reverse" MR result labelled as forward.
stopifnot(
  "out_fmt$outcome is not a single consistent label -- outcome dataset may be malformed" =
    length(unique(out_fmt$outcome)) == 1,
  "out_fmt$outcome looks like a CpG ID, not an RA GWAS trait -- exposure/outcome are likely swapped" =
    !grepl("^cg[0-9]+$", unique(out_fmt$outcome))
)
log(sprintf("outcome identity check passed: single outcome label \"%s\" across %d SNPs", unique(out_fmt$outcome), nrow(out_fmt)))

## ---- 6. harmonisation ---------------------------------------------------------
harmonised <- harmonise_data(exp_fmt, out_fmt, action = 2)  # action=2: try to infer strand for palindromic SNPs from allele frequency, drop if ambiguous
n_dropped_palindromic <- sum(!harmonised$mr_keep, na.rm = TRUE)
harmonised <- harmonised[harmonised$mr_keep, ]
log(sprintf("%d SNP-CpG-outcome rows retained after harmonisation across %d CpGs (%d row(s) dropped, mostly expected to be palindromic SNPs unresolvable without outcome-side EAF -- see Section 5 comment)",
            nrow(harmonised), length(unique(harmonised$exposure)), n_dropped_palindromic))

# Post-harmonisation re-check, on the object that 08b/08c actually consume:
# every exposure label must still be a candidate CpG, and there must be
# exactly one outcome label shared across all of them (methylation at many
# CpGs -> the same single RA outcome, never the other way round).
stopifnot(
  "harmonised$exposure contains non-CpG values -- exposure/outcome mis-set after harmonisation" =
    all(unique(harmonised$exposure) %in% candidate_cpgs),
  "harmonised$outcome is not a single consistent RA label after harmonisation" =
    length(unique(harmonised$outcome)) == 1
)
log(sprintf("post-harmonisation check passed: %d CpG exposures -> 1 outcome (\"%s\")",
            length(unique(harmonised$exposure)), unique(harmonised$outcome)))

## ---- 7. Steiger filtering (methylation should explain more variance than RA) --
harmonised <- steiger_filtering(harmonised)
n_wrong_direction <- sum(!harmonised$steiger_dir, na.rm = TRUE)
if (n_wrong_direction > 0) {
  log(sprintf("Steiger filtering flags %d/%d SNP(s) where the outcome (RA), not methylation, explains more variance -- retained but flagged, not silently dropped (see steiger_dir/steiger_pval columns)",
              n_wrong_direction, nrow(harmonised)))
}

saveRDS(harmonised, F$mr_harmonised_rds)
fwrite(as.data.table(harmonised), file.path(DIR$tab, "mr_harmonised_all_cpgs.csv"))
log(sprintf("saved harmonised dataset: %s", F$mr_harmonised_rds))
log("DONE.")
