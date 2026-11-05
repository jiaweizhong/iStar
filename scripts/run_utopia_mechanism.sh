#!/bin/bash
# UTOPIA mechanism check (scripts/utopia_mechanism_check.py) on placements p0-p3 of each section and of the demo.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
B=/data/datasets/10Xgenomics
O=$ROOT/results/phase1/utopia_original/mechanism
mkdir -p "$O"
export OMP_NUM_THREADS=4
cd "$ROOT/utopia"
for spec in breast_r1=$B/xenium_breast_sample1/utopia_runs=256 breast_r2=$B/xenium_breast_sample1_rep2/utopia_runs=256 \
            colon=$B/xenium_colon_nondiseased/utopia_runs=256 demo=/data/datasets/utopia_demo/runs/d1=504; do
  IFS="=" read -r name dir roi <<< "$spec"
  for p in p0 p1 p2 p3; do
    out=$O/${name}_$p.csv
    [ -f "$out" ] || PYTHONPATH=. "$ROOT/.venv-gpu/bin/python" -W ignore "$ROOT/scripts/utopia_mechanism_check.py" \
      "$dir/$p" --roi "$roi" --draws 3 --out "$out" > "$O/${name}_$p.log" 2>&1 || echo "FAILED $name $p"
    echo "$name $p done"
  done
done
echo "== mechanism all done"
