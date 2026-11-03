#!/bin/bash
# iStar-centred conformal, oracle and adaptive resolution on Mouse Brain (after scripts/run_istar_mouse.sh).
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics
F=$ROOT/results/phase0
OUT=$ROOT/results/phase1/xtissue
cd "$ROOT"
for setting in "mouse_r1_within_istar 1 1 calibration" "mouse_r1_to_r2_istar 1 2 all"; do
  read -r name cal test rois <<< "$setting"
  for cmd in conformal oracle adaptive; do
    .venv/bin/python -I scripts/phase1_prototypes.py $cmd --predictor istar --cal-rois $rois \
      --cal-data $D/xenium_mouse_brain_rep$cal --cal-formal $F/formal_mouse_rep$cal \
      --test-data $D/xenium_mouse_brain_rep$test --test-formal $F/formal_mouse_rep$test \
      --out $OUT/$name/$cmd > $OUT/$name.$cmd.log 2>&1
  done
done
echo "== all done"
