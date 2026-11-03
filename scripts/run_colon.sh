#!/bin/bash
# Second tissue with H&E (record §3, "Colon"): Phase 0, Audit 5 question 1 and the method prototypes, with the
# breast settings unchanged. Phase 0 (CPU) runs alongside iStar training (GPU).
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=/data/datasets/10Xgenomics/xenium_colon_nondiseased
R0=$ROOT/results/phase0
R1=$ROOT/results/phase1
CPU=$ROOT/.venv/bin/python
GPU=$ROOT/.venv-gpu/bin/python
export OMP_NUM_THREADS=4
cd "$ROOT"

phase0() {
  $CPU -I scripts/phase0_formal.py --data $DATA --out $R0/formal_colon --markers CEACAM5,CLCA1,CD3E,MS4A1,C1QA
  $CPU -I scripts/phase0_stats.py --run colon=$R0/formal_colon --out $R0/stats_colon
  for a in core he; do
    $CPU -I scripts/phase0_audits.py --audit $a --data $DATA --formal $R0/formal_colon --out $R0/audit_${a}_colon
  done
}
mkdir -p $R0/formal_colon
phase0 > $R0/formal_colon/phase0.log 2>&1 &
P0=$!
scripts/run_istar_section.sh $DATA
wait $P0

echo "== evaluate"
$GPU scripts/istar_audit.py evaluate --data $DATA --prefix $DATA/istar --formal $R0/formal_colon --out $R0/audit_istar_colon
for pred in istar interp; do
  for cmd in conformal oracle adaptive; do
    $CPU -I scripts/phase1_prototypes.py $cmd --predictor $pred --cal-rois calibration \
      --cal-data $DATA --cal-formal $R0/formal_colon --test-data $DATA --test-formal $R0/formal_colon \
      --out $R1/colon_within_$pred/$cmd
  done
done
$GPU scripts/phase1_paper_metric.py --data $DATA --out $R1/paper_metric_colon
echo "== colon all done"
