#!/bin/bash
# XFuse (package defaults, 20000 epochs) on one section's pseudo-Visium spots, then superpixel maps of every gene
# in iStar's cnts-super layout under $DATA/xfuse. Usage: scripts/run_xfuse_section.sh /data/datasets/10Xgenomics/<dir>
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=$1
OUT=$DATA/xfuse
PY=$ROOT/.venv-gpu/bin/python
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export OMP_NUM_THREADS=4 TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1  # XFuse sessions are pickled Python objects
mkdir -p "$OUT"
[ -s "$OUT/data.h5" ] || $PY -I "$ROOT/scripts/xfuse_prepare.py" --prefix "$DATA/istar" --scale 0.125 --out "$OUT"
SHAPE=$($PY -c "import pickle,glob; a=pickle.load(open(sorted(glob.glob('$DATA/istar/cnts-super/*.pickle'))[0],'rb')); print(f'[{a.shape[0]}, {a.shape[1]}]')")
cat > "$OUT/config.toml" <<EOF
[analyses]
[analyses.spx]
type = "superpixel_maps"
[analyses.spx.options]
data = "$OUT/data.h5"
out = "$OUT"
shape = $SHAPE
num_samples = 10
genes_per_batch = 10
max_genes = 30

[slides]
[slides.section]
data = "data.h5"
EOF
sed -n '/^\[slides\]/,$p' "$OUT/config.toml" > "$OUT/config_train.toml"  # training holds GPU memory the maps need
cd "$OUT"
echo "== train"
[ -s run/final.session ] || $PY "$ROOT/scripts/xfuse_cli.py" run config_train.toml --save-path run --no-tensorboard > train.log 2>&1
echo "== predict"
n_genes=$(wc -l < "$DATA/istar/gene-names.txt")
for _ in $(seq 1 $((n_genes / 30 + 3))); do
  [ "$(ls cnts-super 2>/dev/null | wc -l)" -ge "$n_genes" ] && break
  rm -rf predict_run
  $PY "$ROOT/scripts/xfuse_cli.py" run config.toml --save-path predict_run --session run/final.session \
    --no-tensorboard > predict.log 2>&1
done
cp "$DATA/istar/locs.tsv" "$DATA/istar/radius.txt" .
echo "== all done: $(ls cnts-super | wc -l) / $n_genes genes"
