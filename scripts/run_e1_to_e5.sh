#!/bin/bash
# Supplementary experiments E1-E5 (report, "补充实验 E1–E5 的预注册规则"). GPU branch: E4 (FineST seeds) then E3
# (count split on Breast Rep2); CPU branch: E2 then E1; afterwards the E4 evaluation and E5 on Colon.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics
PY=$ROOT/.venv-gpu/bin/python
R=$ROOT/results/phase1
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 OMP_NUM_THREADS=4
mkdir -p $R/e1_calib_models $R/visible_error $R/countsplit_rep2 $R/finest_seeds
SECS="colon=$D/xenium_colon_nondiseased=$ROOT/results/phase0/formal_colon breast_rep1=$D/xenium_breast_sample1=$ROOT/results/phase0/formal_breast_s1 breast_rep2=$D/xenium_breast_sample1_rep2=$ROOT/results/phase0/formal_breast_s1_rep2"

gpu() {
  for sd in 1 2; do for x in $SECS; do IFS== read name data formal <<< "$x"
    echo "== E4 finest seed $sd $name $(date +%T)"
    [ -d "$data/istar_finest_s$sd/cnts-super" ] && [ -f "$data/istar_finest_s$sd/training.json" ] \
      || $PY "$ROOT/scripts/finest_run.py" "$data" --formal "$formal" --name "$name" --seed $sd || echo "FAILED E4 $sd $name"
  done; done
  P=$D/xenium_breast_sample1_rep2
  $PY "$ROOT/scripts/countsplit_check.py" prepare --data $P || { echo "FAILED E3 prepare"; return; }
  cd "$ROOT/istar"
  for seed in 0 1 2; do for cell in mse_elu mse_exp poisson_elu poisson_exp; do
    loss=${cell%_*}; act=${cell#*_}
    echo "== E3 seed $seed $cell $(date +%T)"
    [ -d "$P/istar_cs${seed}_$cell/cnts-super" ] || $PY "$ROOT/scripts/istar_impute_ablation.py" "$P/istar_cs${seed}_$cell/" \
      --loss $loss --act $act --epochs 400 || echo "FAILED E3 $seed $cell"
  done; done
  cd "$ROOT"
  $PY scripts/countsplit_check.py evaluate --data $P --formal $ROOT/results/phase0/formal_breast_s1_rep2 \
    --out $R/countsplit_rep2 --floor-rois test_boundary; echo "E3 evaluate rc=$?"
}

cpu() {
  cd "$ROOT"
  echo "== E2 $(date +%T)"
  $PY scripts/phase1_visible_error.py --out $R/visible_error $(for x in $SECS; do echo --section $x; done) \
    > $R/visible_error/run.log 2>&1; echo "E2 rc=$?"
  echo "== E1 $(date +%T)"
  $PY scripts/e1_calib_models.py > $R/e1_calib_models/run.log 2>&1; echo "E1 rc=$?"
}

gpu > $R/finest_seeds/gpu_branch.log 2>&1 &
G=$!
cpu
wait $G
cd "$ROOT"
echo "== E4 eval $(date +%T)"
$PY scripts/crossmethod_eval.py --out $R/crossmethod $(for x in $SECS; do echo --section $x; done) \
  > $R/crossmethod/eval_e4.log 2>&1; echo "E4 eval rc=$?"
echo "== E5 colon $(date +%T)"
$PY scripts/countsplit_check.py evaluate > $R/countsplit/run_e5.log 2>&1; echo "E5 colon rc=$?"
echo "== all done $(date +%T)"
