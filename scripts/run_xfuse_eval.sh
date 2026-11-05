#!/bin/bash
# Score XFuse next to iStar with the iStar audit code (test ROIs) and the paper-metric code (whole slide), then V1-V3.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
GPU="$ROOT/.venv-gpu/bin/python -I"
D=/data/datasets/10Xgenomics
R=$ROOT/results/phase1/xfuse
export OMP_NUM_THREADS=4 TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1
mkdir -p $R
cd "$ROOT"
audits=()
for spec in breast_r1=xenium_breast_sample1=formal_breast_s1 breast_r2=xenium_breast_sample1_rep2=formal_breast_s1_rep2 \
            colon=xenium_colon_nondiseased=formal_colon; do
  IFS== read -r name dir formal <<< "$spec"
  $GPU scripts/xfuse_rescale.py --data $D/$dir
  $GPU scripts/istar_audit.py evaluate --data $D/$dir --prefix $D/$dir/istar --variant xfuse=$D/$dir/xfuse \
    --variant xfuse_scaled=$D/$dir/xfuse_scaled \
    --formal results/phase0/$formal --out $R/audit_$name > $R/audit_$name.log 2>&1
  $GPU scripts/phase1_paper_metric.py --data $D/$dir --model xfuse=$D/$dir/xfuse --model xfuse_scaled=$D/$dir/xfuse_scaled --out $R/paper_metric_$name \
    > $R/paper_metric_$name.log 2>&1
  audits+=(--audit $name=$R/audit_$name:$D/$dir:results/phase0/$formal)
done
$GPU scripts/phase1_xfuse_eval.py "${audits[@]}" --out $R
