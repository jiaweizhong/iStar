#!/bin/bash
# Cross-method check 1 (report, "跨方法检验一：scstGCN"): prepare and train scstGCN (released code, 500 epochs,
# 5 states) on the three H&E sections with HIPT, DINOv3 and Phikon-v2 histological features.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
PY=$ROOT/.venv-gpu/bin/python
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 OMP_NUM_THREADS=4
cd "$ROOT/scstGCN"
for feat in ${FEATS:-hipt dinov3 phikon}; do
  for s in xenium_colon_nondiseased xenium_breast_sample1 xenium_breast_sample1_rep2; do
    D=/data/datasets/10Xgenomics/$s
    P=$D/istar_scstgcn_$feat
    echo "== $s $feat $(date +%T)"
    if [ ! -f "$P/cnts-super/.done" ]; then
      $PY "$ROOT/scripts/scstgcn_prepare.py" "$D" --features $feat || { echo "FAILED prepare $s $feat"; continue; }
      $PY "$ROOT/scripts/scstgcn_train.py" "$P" --epochs 500 --states 5 2>&1 | grep -v "it/s" ; rc=${PIPESTATUS[0]}
      [ $rc -eq 0 ] && touch "$P/cnts-super/.done" || echo "FAILED train $s $feat (rc=$rc)"
      rm -f "$P/Multimodal_feature_map.pickle"   # 2-4 GB each, rebuilt by the prepare step
    fi
  done
done
echo "== scstGCN all done $(date +%T)"
