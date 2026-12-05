#!/usr/bin/env bash
# 01_download_GSE138747.sh -- paired PBMC RNA-seq (GSE138746) + EPIC methylation (GSE138653) from the same 80 RA
# patients (Tao et al. 2021, PMID 32909363), plus the series matrices (sample annotation).
set -euo pipefail
cd "$(dirname "$0")/../data/raw"
B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn
for f in GSE138746/suppl/GSE138746_Counts_Normalization_PBMC.csv.gz GSE138746/suppl/GSE138746_rawReadsData.csv.gz \
         GSE138746/matrix/GSE138746_series_matrix.txt.gz GSE138653/matrix/GSE138653_series_matrix.txt.gz \
         GSE138653/suppl/GSE138653_MatrixProcessed_Raw.csv.gz; do
  [ -s "$(basename $f)" ] || curl -sS -L --retry 3 -o "$(basename $f)" "$B/$f"
  echo "$(basename $f): $(ls -lh "$(basename $f)" | awk '{print $5}')"
done
