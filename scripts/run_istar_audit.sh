#!/bin/bash
# Audit 5 pipeline (breast): iStar with HIPT, shuffled HIPT and DINOv3 features, then evaluation.
# Waits for the DINOv3 embeddings and the HIPT checkpoints, so it can be started before either exists.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=/data/datasets/10Xgenomics/xenium_breast_sample1
PY=$ROOT/.venv-gpu/bin/python
CKPT=$ROOT/istar/checkpoints
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1  # HIPT and Lightning checkpoints store non-tensor objects
export OMP_NUM_THREADS=4  # with 20 threads, batch collation thrashes (1.5 s vs 0.03 s per batch)

wait_for() { until [ -s "$1" ]; do sleep 30; done; }
# iStar's impute.py keeps all seeds in memory (OOM with DINOv3 features); this driver uses iStar's own
# functions, trains each seed in its own process and resumes from saved seeds.
impute() { [ -d "$1/cnts-super" ] || $PY "$ROOT/scripts/istar_impute_resume.py" "$1/" --epochs=400 --device=cuda; }

cd "$ROOT/istar"

wait_for "$DATA/istar_dinov3/embeddings-hist.pickle"
echo "== impute: DINOv3"; impute "$DATA/istar_dinov3"

wait_for "$CKPT/vit256_small_dino.pth"; wait_for "$CKPT/vit4k_xs_dino.pth"; sleep 30
echo "== verify HIPT weights load"
$PY - <<'EOF'
import torch
import vision_transformer as vits, vision_transformer4k as vits4k
for path, model in (("checkpoints/vit256_small_dino.pth", vits.vit_small(patch_size=16, num_classes=0)),
                    ("checkpoints/vit4k_xs_dino.pth", vits4k.vit4k_xs(num_classes=0))):
    sd = torch.load(path, map_location="cpu", weights_only=False)
    sd = sd.get("teacher", sd)
    sd = {k.replace("module.", "").replace("backbone.", ""): v for k, v in sd.items()}
    res = model.load_state_dict(sd, strict=False)
    n = len(model.state_dict())
    print(path, "missing", len(res.missing_keys), "of", n)
    assert len(res.missing_keys) == 0, "HIPT weights did not load"
EOF

echo "== extract HIPT features"
[ -s "$DATA/istar/embeddings-hist.pickle" ] || $PY extract_features.py "$DATA/istar/" --device=cuda
echo "== shuffled-feature copy"
[ -s "$DATA/istar_shuffled/embeddings-hist.pickle" ] || \
  $PY "$ROOT/scripts/istar_audit.py" shuffle --data "$DATA" --prefix "$DATA/istar" --out "$DATA/istar_shuffled"
echo "== impute: HIPT"; impute "$DATA/istar"
echo "== impute: shuffled"; impute "$DATA/istar_shuffled"

echo "== evaluate"
$PY "$ROOT/scripts/istar_audit.py" evaluate --data "$DATA" --prefix "$DATA/istar" \
  --variant "shuffled=$DATA/istar_shuffled" --variant "dinov3=$DATA/istar_dinov3" \
  --formal "$ROOT/results/phase0/formal_breast_s1" --out "$ROOT/results/phase0/audit_istar_breast_s1"
echo "== all done"
