#!/usr/bin/env bash
# 52_run_all.sh -- run 52_panel_eval.R for every diagnostic model; usage: 52_run_all.sh [core | lbr | job ...]
set -u
export METH_ROOT="$PWD"
CORE=(p1:female p1:male p1:pooled p5:female p5:male p5:pooled p7:pooled p9:female p9:male p9:pooled p10:female p10:pooled)
LBR=(p11:female p11:male p11:pooled p12:female p12:pooled p13:female p14:female p14:male p15:female p15:male)
JOBS=()
for a in "${@:-core}"; do
  case "$a" in core) JOBS+=("${CORE[@]}");; lbr) JOBS+=("${LBR[@]}");; *) JOBS+=("$a");; esac
done
mkdir -p results/logs
printf '%s\n' "${JOBS[@]}" | xargs -P 2 -I{} bash -c '
  p=${1%%:*}; s=${1##*:}
  [ -f data/processed/diag_pred_${p}_${s}.rds ] && { echo "skip $p $s (done)"; exit 0; }
  Rscript 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/models/52_panel_eval.R $p $s > results/logs/10_52_${p}_${s}.log 2>&1
  echo "finished $p $s: $(tail -1 results/logs/10_52_${p}_${s}.log)"' _ {}
