#!/bin/bash
# iStar (official code, HIPT features, 5 seeds) on one Xenium section with H&E, trained on that section's spots only.
# Usage: scripts/run_istar_section.sh /data/datasets/10Xgenomics/<section_dir>
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=$1
PY=$ROOT/.venv-gpu/bin/python
P=$DATA/istar/
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1  # HIPT and Lightning checkpoints store non-tensor objects
export OMP_NUM_THREADS=4  # with 20 threads, batch collation thrashes

cd "$ROOT/istar"
echo "== prepare inputs"
[ -s "${P}he-raw.jpg" ] || $PY -I "$ROOT/scripts/istar_prepare.py" --data "$DATA" --prefix "$P"
[ -s "${P}he.jpg" ] || { $PY rescale.py "$P" --image --locs --radius && $PY preprocess.py "$P" --image; }
echo "== extract HIPT features"
[ -s "${P}embeddings-hist.pickle" ] || $PY extract_features.py "$P" --device=cuda
echo "== impute"
[ -d "${P}cnts-super" ] || $PY "$ROOT/scripts/istar_impute_resume.py" "$P" --epochs=400 --device=cuda
echo "== all done"
