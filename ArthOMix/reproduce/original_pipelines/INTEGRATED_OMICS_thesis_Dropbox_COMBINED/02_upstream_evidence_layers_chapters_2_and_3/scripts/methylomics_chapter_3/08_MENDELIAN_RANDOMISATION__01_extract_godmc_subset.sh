#!/usr/bin/env bash
# 01_extract_godmc_subset.sh -- extract the GoDMC mQTL rows of the module x DMR candidate CpGs
set -euo pipefail
export LC_ALL=C
ROOT="${METH_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}"
GODMC_DIR="$ROOT/data/raw/godmc"; PROC_DIR="$ROOT/data/processed"; mkdir -p "$PROC_DIR"
ASSOC="$GODMC_DIR/assoc_meta_all.csv.gz"; SNPS="$GODMC_DIR/snps.csv.gz"
for f in "$ASSOC" "$SNPS"; do
  [ -f "$f" ] || { echo "ERROR: $f not found -- download from http://fileserve.mrcieu.ac.uk/mqtl/" >&2; exit 1; }
done
WORK=$(mktemp -d); trap 'rm -rf "$WORK"' EXIT

# candidate ids, quoted as GoDMC writes its cpg field; one matching file per sex
CONV_DIR="$ROOT/07_MODULE_DMR_CONVERGENCE/TABLE"
CAND_F=$(ls "$CONV_DIR"/*_module_x_dmr_common_probes_female.csv)
CAND_M=$(ls "$CONV_DIR"/*_module_x_dmr_common_probes_male.csv)
cat "$CAND_F" "$CAND_M" \
  | grep '^cg' | sort -u | sed 's/.*/"&"/' > "$WORK/keys.txt"
N=$(wc -l < "$WORK/keys.txt" | tr -d ' ')
echo "[$(date +%H:%M:%S)] $N candidate CpGs (union of both sexes' module x DMR convergence sets)"

OUT_ROWS="$PROC_DIR/godmc_candidate_rows.csv"; OUT_SNPS="$PROC_DIR/godmc_snp_rsid_lookup.csv"
echo "[$(date +%H:%M:%S)] pass 1/2: single scan of assoc_meta_all.csv.gz (expect a few minutes)"
gzcat "$ASSOC" | awk -F',' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' "$WORK/keys.txt" - > "$OUT_ROWS"
N_ROWS=$(( $(wc -l < "$OUT_ROWS") - 1 ))
N_CPG=$(cut -d',' -f1 "$OUT_ROWS" | tail -n +2 | sort -u | wc -l | tr -d ' ')
echo "[$(date +%H:%M:%S)] $N_ROWS association rows for $N_CPG/$N candidate CpGs with any GoDMC row"

echo "[$(date +%H:%M:%S)] pass 2/2: rsid lookup for the matched SNPs"
cut -d',' -f2 "$OUT_ROWS" | tail -n +2 | sort -u > "$WORK/snp_keys.txt"
gzcat "$SNPS" | awk -F',' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' "$WORK/snp_keys.txt" - > "$OUT_SNPS"
N_SNP=$(( $(wc -l < "$OUT_SNPS") - 1 ))
echo "[$(date +%H:%M:%S)] DONE: $N_SNP rsid rows -> $OUT_SNPS ; $N_ROWS rows -> $OUT_ROWS"
