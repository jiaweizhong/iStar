#!/bin/bash
# Cross-method check 3 (report, "跨方法检验三"): count splitting on Colon, then the four ablation cells trained on the
# training half (same code and settings as scripts/run_istar_ablation.sh), then the evaluation.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics/xenium_colon_nondiseased
PY=$ROOT/.venv-gpu/bin/python
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 OMP_NUM_THREADS=4
$PY "$ROOT/scripts/countsplit_check.py" prepare || exit 1
cd "$ROOT/istar"
for seed in 0 1 2; do for cell in mse_elu mse_exp poisson_elu poisson_exp; do
  loss=${cell%_*}; act=${cell#*_}
  P=$D/istar_cs${seed}_$cell
  echo "== seed $seed $cell $(date +%T)"
  [ -d "$P/cnts-super" ] || $PY "$ROOT/scripts/istar_impute_ablation.py" "$P/" --loss $loss --act $act --epochs 400 \
    || echo "FAILED $seed $cell"
done; done
$PY "$ROOT/scripts/countsplit_check.py" evaluate
echo "== countsplit all done $(date +%T)"
