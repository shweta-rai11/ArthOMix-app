#!/usr/bin/env bash
# 05_download_GSE137634.sh -- Newcastle Early Arthritis Clinic (Clark et al.), treatment-naive, RA vs disease controls.
# Paired within patient: CD4+ T cells (methylation GSE137593 + expression GSE141934) and CD19+ B cells (GSE137594 + GSE142049).
set -euo pipefail
cd "$(dirname "$0")/../data/raw/GSE137634"
get(){ [ -s "$(basename "$1")" ] || curl -sS -L --retry 3 -o "$(basename "$1")" "https://ftp.ncbi.nlm.nih.gov/geo/series/$1"; echo "$(basename "$1"): $(ls -lh "$(basename "$1")" | awk '{print $5}')"; }
get GSE141nnn/GSE141934/matrix/GSE141934_series_matrix.txt.gz
get GSE142nnn/GSE142049/matrix/GSE142049_series_matrix.txt.gz
get GSE137nnn/GSE137593/matrix/GSE137593_series_matrix.txt.gz
get GSE137nnn/GSE137594/matrix/GSE137594_series_matrix.txt.gz
get GSE137nnn/GSE137593/suppl/GSE137593_norm_avg_beta_pval.txt.gz
get GSE137nnn/GSE137594/suppl/GSE137594_norm_avg_beta_pval.txt.gz
