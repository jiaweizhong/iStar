#!/bin/bash
# Original UTOPIA with moved calibration ROIs: demo placements (UNI features from the authors) and our three H&E
# sections (DINOv3 features). Rules in the report, "原版 UTOPIA：校准区位置对 FDR 的影响".
set -uo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
PY=$ROOT/.venv-gpu/bin/python
U="$PY -I $ROOT/scripts/utopia_placements.py"
D=/data/datasets/10Xgenomics
DEMO=/data/datasets/utopia_demo/runs
R=$ROOT/results/phase1/utopia_original
mkdir -p "$R"

demo() {  # demo placement indices; index 8 is the authors' own placement, kept apart from the random ones
  for i in "$@"; do
    w=$DEMO/d1; [ "$i" = 8 ] && w=$DEMO/d1_orig
    $U run --dir $DEMO/d0 --placements $R/placements_demo.json --index $i --work $w > $DEMO/log_p$i.txt 2>&1 \
      || echo "demo p$i failed"
  done
}

demo 0 1 2 3
for s in xenium_breast_sample1 xenium_breast_sample1_rep2 xenium_colon_nondiseased; do
  B=$D/$s/utopia
  [ -d $B/histology_clustering ] || $U base --dir $B --size 256 > $B/base.log 2>&1 || { echo "$s base failed"; continue; }
  $U check --dir $B > $R/check_$s.txt 2>&1
  # HistoSweep's mask leaves out fat and holes: no 256 x 256 window of our sections reaches 90% tissue,
  # and Rep2 has no non-overlapping pair at 70% (report)
  [ -s $R/placements_$s.json ] || $U sample --dir $B --size 256 --n 8 --seed 0 --min_tissue 0.6 --out $R/placements_$s.json
  for i in $(seq 0 7); do
    $U run --dir $B --placements $R/placements_$s.json --index $i --work $D/$s/utopia_runs > $B/log_p$i.txt 2>&1 \
      || echo "$s p$i failed"
  done
done
demo 4 5 6 7 8
echo "== all done"
