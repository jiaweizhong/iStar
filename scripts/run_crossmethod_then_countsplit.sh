#!/bin/bash
# Cross-method evaluation (CPU), then the count-split check (GPU); sequential to stay within host memory.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
D=/data/datasets/10Xgenomics
cd "$ROOT"
mkdir -p results/phase1/crossmethod results/phase1/countsplit
OMP_NUM_THREADS=4 .venv-gpu/bin/python scripts/crossmethod_eval.py --out results/phase1/crossmethod \
  --section colon=$D/xenium_colon_nondiseased=results/phase0/formal_colon \
  --section breast_rep1=$D/xenium_breast_sample1=results/phase0/formal_breast_s1 \
  --section breast_rep2=$D/xenium_breast_sample1_rep2=results/phase0/formal_breast_s1_rep2 \
  > results/phase1/crossmethod/eval.log 2>&1
echo "crossmethod eval rc=$?"
./scripts/run_countsplit.sh > results/phase1/countsplit/run.log 2>&1
echo "countsplit rc=$?"
