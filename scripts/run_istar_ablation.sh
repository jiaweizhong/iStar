#!/bin/bash
# Loss x output-layer ablation of iStar on Colon (scripts/istar_impute_ablation.py), then evaluation of the four cells.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics/xenium_colon_nondiseased
PY=$ROOT/.venv-gpu/bin/python
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 OMP_NUM_THREADS=4
cd "$ROOT/istar"
for cell in mse_elu mse_exp poisson_elu poisson_exp; do
  loss=${cell%_*}; act=${cell#*_}
  P=$D/istar_abl_$cell
  mkdir -p "$P"
  for f in embeddings-hist.pickle he.jpg cnts.tsv locs.tsv radius.txt gene-names.txt pixel-size.txt spots.csv; do
    ln -sf "$D/istar/$f" "$P/$f"
  done
  echo "== $cell"
  [ -d "$P/cnts-super" ] || $PY "$ROOT/scripts/istar_impute_ablation.py" "$P/" --loss $loss --act $act --epochs 400
done
echo "== ablation all done"
