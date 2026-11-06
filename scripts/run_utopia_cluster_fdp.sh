#!/bin/bash
# Per-cluster FDP of UTOPIA's released design on all 8 placements of each setting (scripts/utopia_cluster_fdp.py).
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
B=/data/datasets/10Xgenomics
O=$ROOT/results/phase1/utopia_original/cluster_fdp
mkdir -p "$O"
export OMP_NUM_THREADS=4
cd "$ROOT/utopia"
for spec in breast_r1=$B/xenium_breast_sample1/utopia_runs breast_r2=$B/xenium_breast_sample1_rep2/utopia_runs \
            colon=$B/xenium_colon_nondiseased/utopia_runs demo=/data/datasets/utopia_demo/runs/d1; do
  IFS="=" read -r name dir <<< "$spec"
  for p in p0 p1 p2 p3 p4 p5 p6 p7; do
    out=$O/${name}_$p.csv
    [ -f "$out" ] || PYTHONPATH=. "$ROOT/.venv-gpu/bin/python" -W ignore "$ROOT/scripts/utopia_cluster_fdp.py" \
      "$dir/$p" --out "$out" > "$O/${name}_$p.log" 2>&1 || echo "FAILED $name $p"
  done
  echo "$name done"
done
echo "== cluster fdp all done"
