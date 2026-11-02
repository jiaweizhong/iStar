#!/usr/bin/env python
"""Memory-safe, resumable equivalent of iStar's `impute.py` built from its own functions.

impute.py keeps every seed's dataset and model in memory and was OOM-killed with 1539-d DINOv3 features.
Here each seed trains in its own process (`--state i`, skipped if states/i/model.pt exists) and
`--predict` loads the saved seeds and runs iStar's `predict` exactly as impute.impute does.
Run from the istar/ directory.
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ISTAR = Path(__file__).resolve().parents[1] / "istar"
sys.path.insert(0, str(ISTAR))
from image import get_disk_mask  # noqa: E402
from impute import ForwardSumModel, get_data, get_model, normalize, predict  # noqa: E402
from utils import read_string  # noqa: E402

FACTOR = 16


def load_inputs(prefix):
    embs, cnts, locs = get_data(prefix)
    radius = int(read_string(f"{prefix}radius.txt")) / FACTOR
    names = cnts.columns
    cnts = cnts.to_numpy().astype(np.float32)
    __, cnts_norm, __, (cnts_min, cnts_max) = normalize(embs, cnts)
    return embs, cnts_norm, locs, radius, names, cnts_min, cnts_max


def train_state(prefix, i, epochs, device):
    embs, cnts, locs, radius, *_ = load_inputs(prefix)
    get_model(x=embs, y=cnts, locs=locs, radius=radius, prefix=f"{prefix}states/{i:02d}/",
              batch_size=min(128, cnts.shape[0] // 16), epochs=epochs, lr=1e-4, load_saved=False, device=device)


def predict_all(prefix, n_states, device):
    embs, _, _, radius, names, cnts_min, cnts_max = load_inputs(prefix)
    models = [ForwardSumModel.load_from_checkpoint(f"{prefix}states/{i:02d}/model.pt").eval() for i in range(n_states)]
    cnts_range = np.stack([cnts_min, cnts_max], -1) / get_disk_mask(radius).sum()
    batches = np.array_split(embs, embs.shape[0] // 50 + 1)
    del embs
    predict(model_states=models, x_batches=batches, name_list=names, y_range=cnts_range, prefix=prefix, device=device)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("prefix")
    ap.add_argument("--epochs", type=int, default=400)
    ap.add_argument("--n-states", type=int, default=5)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--state", type=int, help="train only this seed (internal)")
    args = ap.parse_args()
    if args.state is not None:
        train_state(args.prefix, args.state, args.epochs, args.device)
        return
    for i in range(args.n_states):
        if not os.path.exists(f"{args.prefix}states/{i:02d}/model.pt"):
            subprocess.run([sys.executable, __file__, args.prefix, "--state", str(i), "--epochs", str(args.epochs),
                            "--device", args.device], check=True)
    predict_all(args.prefix, args.n_states, args.device)


if __name__ == "__main__":
    main()
