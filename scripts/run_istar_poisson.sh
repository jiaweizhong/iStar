#!/bin/bash
# Direction A2: iStar retrained with a Poisson likelihood on five sections (mouse and colon first), then evaluation.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics
F=$ROOT/results/phase0
PY=$ROOT/.venv-gpu/bin/python
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1
export OMP_NUM_THREADS=4

SECTIONS="mouse_r1=xenium_mouse_brain_rep1=formal_mouse_rep1 colon=xenium_colon_nondiseased=formal_colon
breast_r1=xenium_breast_sample1=formal_breast_s1 mouse_r2=xenium_mouse_brain_rep2=formal_mouse_rep2
breast_r2=xenium_breast_sample1_rep2=formal_breast_s1_rep2"

cd "$ROOT/istar"
ARGS=()
for s in $SECTIONS; do
  IFS="=" read -r name dir formal <<< "$s"
  P=$D/$dir/istar_poisson
  mkdir -p "$P"
  for f in embeddings-hist.pickle he.jpg cnts.tsv locs.tsv radius.txt gene-names.txt pixel-size.txt spots.csv; do
    ln -sf "$D/$dir/istar/$f" "$P/$f"
  done
  echo "== train $name"
  [ -d "$P/cnts-super" ] || $PY "$ROOT/scripts/istar_impute_poisson.py" "$P/" --epochs=400 --device=cuda
  ARGS+=(--section "$name=$D/$dir=$F/$formal")
done

echo "== evaluate"
cd "$ROOT"
$PY scripts/phase1_poisson_eval.py "${ARGS[@]}" --out results/phase1/poisson
echo "== poisson all done"
