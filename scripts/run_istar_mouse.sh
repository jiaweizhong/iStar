#!/bin/bash
# iStar on Mouse Brain Rep1 and Rep2 with the inverted DAPI MIP as the image (record §3, "Mouse 上的 iStar"),
# then Audit 5's evaluation on Rep1.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics
PY=$ROOT/.venv-gpu/bin/python

for rep in 1 2; do
  DATA=$D/xenium_mouse_brain_rep$rep
  [ -s "$DATA/outs/morphology_mip.ome.tif" ] || \
    unzip -o -j "$DATA"/Xenium_V1_FF_Mouse_Brain_MultiSection_${rep}_outs.zip morphology_mip.ome.tif -d "$DATA/outs/"
  echo "== rep$rep: DAPI image"
  [ -s "$DATA/istar/he-raw.jpg" ] || $PY -I "$ROOT/scripts/istar_prepare.py" --data "$DATA" --prefix "$DATA/istar/" --dapi
  "$ROOT/scripts/run_istar_section.sh" "$DATA"
done

echo "== evaluate rep1"
export OMP_NUM_THREADS=4
$PY "$ROOT/scripts/istar_audit.py" evaluate --data "$D/xenium_mouse_brain_rep1" --prefix "$D/xenium_mouse_brain_rep1/istar" \
  --formal "$ROOT/results/phase0/formal_mouse_rep1" --out "$ROOT/results/phase0/audit_istar_mouse_rep1"
echo "== all done"
