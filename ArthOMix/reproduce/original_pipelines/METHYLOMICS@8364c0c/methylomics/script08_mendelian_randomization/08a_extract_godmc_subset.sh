#!/usr/bin/env bash
# =============================================================================
# 08a_extract_godmc_subset.sh -- pre-extract the 21 candidate CpGs' rows from
# GoDMC's assoc_meta_all.csv.gz (5.9GB) and their SNPs' rsids from
# snps.csv.gz (204MB), as plain (small) CSV files that 08_mr_instrument_prep.R
# and 08d_mr_coloc.R can read with a normal fread() -- no subprocess call
# from within R.
#
# WHY THIS EXISTS AS A SEPARATE SHELL STEP, not done inside the R script via
# fread(cmd=...) or system2(): both were tried and both failed at the scale
# of the real file, for different reasons, confirmed by direct, timed
# testing, not assumed:
#   - system2("bash", c("-c", cmd)) was found to hang indefinitely on this
#     exact piped command when called without an explicit timeout, and to
#     silently misbehave (reading from the wrong stream, returning zero
#     rows with no error) when called with one.
#   - data.table::fread(cmd = "gzcat file | grep -f pattern") worked
#     correctly on a small (3MB) sample file, but on the real 6.3GB file it
#     was still only 0.5% through after 6+ minutes (an extrapolated ~19
#     hour runtime) -- while the IDENTICAL command run directly in a shell
#     (bypassing R's subprocess handling entirely) processed the entire
#     file in 35 seconds. The bottleneck is specific to how fread(cmd=...)
#     pipes a long-running command's output, not the data, the grep
#     pattern, or gzcat's decompression speed (independently benchmarked at
#     500MB in under 1 second).
# This script is the reliable, proven-fast alternative: real shell
# execution, R only ever reads its small, already-materialized output.
#
# Usage: bash 08a_extract_godmc_subset.sh
# Reads:  data/raw/godmc/{assoc_meta_all.csv.gz,snps.csv.gz}
#         script07_ml_feature_selection/tables/ensemble_votes_{female,male}.csv
# Writes: data/processed/godmc_candidate_rows.csv   (all candidate cis+trans
#           rows, unfiltered by p-value -- 08_mr_instrument_prep.R applies
#           its own significance filter in R; 08d_mr_coloc.R uses this file
#           as-is, since coloc wants the denser, unfiltered candidate set)
#         data/processed/godmc_snp_rsid_lookup.csv  (rsid for every SNP
#           identifier appearing in godmc_candidate_rows.csv)
# =============================================================================
set -euo pipefail

ROOT="${METH_ROOT:-/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics}"
GODMC_DIR="$ROOT/data/raw/godmc"
PROC_DIR="$ROOT/data/processed"
mkdir -p "$PROC_DIR"

ASSOC_GZ="$GODMC_DIR/assoc_meta_all.csv.gz"
SNPS_GZ="$GODMC_DIR/snps.csv.gz"
[ -f "$ASSOC_GZ" ] || { echo "ERROR: $ASSOC_GZ not found -- download from http://fileserve.mrcieu.ac.uk/mqtl/assoc_meta_all.csv.gz" >&2; exit 1; }
[ -f "$SNPS_GZ" ]  || { echo "ERROR: $SNPS_GZ not found -- download from http://fileserve.mrcieu.ac.uk/mqtl/snps.csv.gz" >&2; exit 1; }

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

echo "[$(date +%H:%M:%S)] resolving candidate CpG list (majority-vote panels, script07)"
METH_ROOT="$ROOT" WORKDIR_ENV="$WORKDIR" Rscript -e '
suppressMessages(library(data.table))
ev_f <- fread(file.path(Sys.getenv("METH_ROOT"), "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
ev_m <- fread(file.path(Sys.getenv("METH_ROOT"), "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
cpgs <- union(ev_f[n_votes >= 2, cpg], ev_m[n_votes >= 2, cpg])
writeLines(sprintf("^\"%s\",", cpgs), file.path(Sys.getenv("WORKDIR_ENV"), "cpg_pattern.txt"))
cat(length(cpgs), "candidate CpGs\n")
'

echo "[$(date +%H:%M:%S)] pass 1/2: scanning assoc_meta_all.csv.gz for candidate CpGs (~35s expected)"
ASSOC_HEADER="cpg,snp,beta_a1,se,pval,samplesize,allele1,allele2,freq_a1,freq_se,cistrans,num_studies,direction,hetisq,hetchisq,hetpval,tausq,beta_are_a1,se_are,pval_are,se_mre,pval_mre,chunk,clumped"
echo "$ASSOC_HEADER" > "$PROC_DIR/godmc_candidate_rows.csv"
gzcat "$ASSOC_GZ" | grep -f "$WORKDIR/cpg_pattern.txt" >> "$PROC_DIR/godmc_candidate_rows.csv"
N_ROWS=$(($(wc -l < "$PROC_DIR/godmc_candidate_rows.csv") - 1))
echo "[$(date +%H:%M:%S)] pass 1/2 done: $N_ROWS candidate rows written to godmc_candidate_rows.csv"

echo "[$(date +%H:%M:%S)] pass 2/2: resolving rsids for $N_ROWS candidate rows' unique SNPs"
cut -d',' -f2 "$PROC_DIR/godmc_candidate_rows.csv" | tail -n +2 | sort -u | sed 's/.*/^&,/' > "$WORKDIR/snp_pattern.txt"
SNPS_HEADER="name,rsid,chr,pos,allele1,allele2,freq1_1000G,nchrs_1000G,type,snp_tested,assoc_class,min_pval,max_abs_Effect,mqtl_clumped,snp_qc"
echo "$SNPS_HEADER" > "$PROC_DIR/godmc_snp_rsid_lookup.csv"
gzcat "$SNPS_GZ" | grep -f "$WORKDIR/snp_pattern.txt" >> "$PROC_DIR/godmc_snp_rsid_lookup.csv"
N_RSID=$(($(wc -l < "$PROC_DIR/godmc_snp_rsid_lookup.csv") - 1))
echo "[$(date +%H:%M:%S)] pass 2/2 done: $N_RSID SNPs resolved (of $(sort -u "$WORKDIR/snp_pattern.txt" | wc -l | tr -d ' ') unique SNPs requested)"

echo "[$(date +%H:%M:%S)] DONE. Outputs: $PROC_DIR/godmc_candidate_rows.csv, $PROC_DIR/godmc_snp_rsid_lookup.csv"
