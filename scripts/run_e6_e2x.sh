#!/bin/bash
# E6 (count split on Mouse Rep1 with gene-specific floor pairs) on the GPU, E2-X (XFuse visible share) on the CPU.
# Report: "补充实验 E6、E2-X 的预注册规则".
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics
PY=$ROOT/.venv-gpu/bin/python
R=$ROOT/results/phase1
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 OMP_NUM_THREADS=4
mkdir -p $R/countsplit_mouse $R/visible_error
M=$D/xenium_mouse_brain_rep1
PAIRS="test_low_density:Neurod6 test_low_density:Bhlhe22 test_low_density:Prdm8 test_boundary:Slc17a7 test_boundary:Neurod6 test_boundary:Prdm8 test_homogeneous:Slc17a7"

gpu() {
  $PY "$ROOT/scripts/countsplit_check.py" prepare --data $M || { echo "FAILED E6 prepare"; return; }
  cd "$ROOT/istar"
  for seed in 0 1 2; do for cell in mse_elu mse_exp poisson_elu poisson_exp; do
    loss=${cell%_*}; act=${cell#*_}
    echo "== E6 seed $seed $cell $(date +%T)"
    [ -d "$M/istar_cs${seed}_$cell/cnts-super" ] || $PY "$ROOT/scripts/istar_impute_ablation.py" "$M/istar_cs${seed}_$cell/" \
      --loss $loss --act $act --epochs 400 || echo "FAILED E6 $seed $cell"
  done; done
  cd "$ROOT"
  $PY scripts/countsplit_check.py evaluate --data $M --formal $ROOT/results/phase0/formal_mouse_rep1 \
    --out $R/countsplit_mouse --floor-pairs $PAIRS > $R/countsplit_mouse/eval.log 2>&1; echo "E6 evaluate rc=$?"
}

cpu() {
  cd "$ROOT"
  echo "== E2-X $(date +%T)"
  $PY scripts/e2_xfuse.py --out $R/visible_error \
    --section colon=$D/xenium_colon_nondiseased=$ROOT/results/phase0/formal_colon \
    --section breast_rep1=$D/xenium_breast_sample1=$ROOT/results/phase0/formal_breast_s1 \
    --section breast_rep2=$D/xenium_breast_sample1_rep2=$ROOT/results/phase0/formal_breast_s1_rep2 \
    > $R/visible_error/xfuse_run.log 2>&1; echo "E2-X rc=$?"
}

gpu > $R/countsplit_mouse/gpu.log 2>&1 &
G=$!
cpu
wait $G
echo "== all done $(date +%T)"
