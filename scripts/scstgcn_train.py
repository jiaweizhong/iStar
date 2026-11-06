#!/usr/bin/env python
"""Train and predict scstGCN on one prepared section (report, "跨方法检验一：scstGCN"). Training is the released
impute.get_model for each state; states whose model.pt already exists are loaded, not retrained. Prediction is the
released predict() computed one 7-row block at a time: per block the median over states of the hidden layer
(saved as embeddings-gene.pickle, as released) and the median over states of each state's own gene output, which
is the same estimator without holding every state's hidden layer for the whole slide in memory."""
import argparse
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scstGCN"))
import impute  # noqa: E402
from utils import read_string  # noqa: E402

G = 7  # released gra_size


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("prefix", type=Path)
    ap.add_argument("--epochs", type=int, default=500)
    ap.add_argument("--states", type=int, default=5)
    args = ap.parse_args()
    prefix = str(args.prefix) + "/"
    embs, cnts, locs = impute.get_data(prefix)
    ori_radius = int(read_string(f"{prefix}radius.txt"))
    radius = ori_radius / 16
    batch_size = min(128, cnts.shape[0] // 16)
    names = cnts.columns
    y = cnts.to_numpy().astype(np.float32)
    _, y, _, (cmin, cmax) = impute.normalize(embs[:1, :1], y)  # only the count scaling is used, as released
    models = []
    for i in range(args.states):
        sp = f"{prefix}states/{i:02d}/"
        done = os.path.exists(sp + "model.pt")
        model, dataset = impute.get_model(x=embs, y=y, locs=locs, radius=radius, ori_radius=ori_radius, prefix=sp,
                                          batch_size=batch_size, epochs=0 if done else args.epochs, lr=1e-4,
                                          load_saved=done, device="cuda")
        models.append(model.to("cuda"))
        print(f"state {i}: {'loaded' if done else 'trained'}", flush=True)
    rng_ = np.stack([cmin, cmax], -1) / dataset.mask.sum()
    h, w = embs.shape[:2]
    embs = impute.pad(embs, G)
    nr, nc = embs.shape[0] // G, embs.shape[1] // G
    hid = np.zeros((nr * G, nc * G, 512), np.float32)
    out = np.zeros((nr * G, nc * G, len(names)), np.float32)
    with torch.no_grad():
        for r in range(nr):
            xb = torch.from_numpy(np.stack(np.array_split(embs[r * G:(r + 1) * G], nc, axis=1))).cuda()
            zs = [m.get_hidden(xb) for m in models]
            hid[r * G:(r + 1) * G] = np.median([z.cpu().numpy() for z in zs], 0).transpose(1, 0, 2, 3).reshape(G, nc * G, -1)
            ys = []
            for m, z in zip(models, zs):
                yy = m.get_gene(z).cpu().numpy()
                ys.append(yy * (rng_[:, 1] - rng_[:, 0]) + rng_[:, 0])
            out[r * G:(r + 1) * G] = np.median(ys, 0).transpose(1, 0, 2, 3).reshape(G, nc * G, -1)
    with open(prefix + "embeddings-gene.pickle", "wb") as f:
        pickle.dump(dict(cls=hid[:h, :w].transpose(2, 0, 1)), f, protocol=4)
    del hid
    os.makedirs(prefix + "cnts-super", exist_ok=True)
    for k, g in enumerate(names):
        with open(f"{prefix}cnts-super/{g}.pickle", "wb") as f:
            pickle.dump(out[:h, :w, k].copy(), f)
    print(f"saved {len(names)} genes to {prefix}cnts-super", flush=True)


if __name__ == "__main__":
    main()
