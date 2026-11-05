#!/usr/bin/env python
"""Direction A2 (pre-registered in the report): iStar retrained with a Poisson likelihood on raw spot counts.

Same features, network, optimiser, epochs, batch size and seed median as iStar (via its own functions); only the
output layer (exp of a linear layer, bias at the gene's mean rate) and the loss (per-gene-scaled Poisson NLL of the
spot sum) change. Each seed trains in its own process, as in istar_impute_resume.py. Run from the istar/ directory.
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import torch
from torch import nn

ISTAR = Path(__file__).resolve().parents[1] / "istar"
sys.path.insert(0, str(ISTAR))
from image import get_disk_mask  # noqa: E402
from impute import FeedForward, ForwardSumModel, SpotDataset, get_data  # noqa: E402
from train import get_model as train_load_model  # noqa: E402
from utils import read_string, save_pickle  # noqa: E402

FACTOR = 16


class PoissonSumModel(ForwardSumModel):

    def __init__(self, lr, n_inp, n_out, log_rate0=None, gene_scale=None):
        super().__init__(lr=lr, n_inp=n_inp, n_out=n_out)
        self.net_out = FeedForward(256, n_out, activation=nn.Identity())
        if log_rate0 is not None:
            with torch.no_grad():
                self.net_out.linear.bias.copy_(torch.as_tensor(log_rate0, dtype=torch.float32))
        self.register_buffer("gene_scale", torch.as_tensor(
            np.ones(n_out) if gene_scale is None else gene_scale, dtype=torch.float32))
        self.save_hyperparameters()

    def lat_to_out(self, x, indices=None):
        return torch.exp(torch.clamp(self.net_out.forward(x, indices), max=20.0))

    def training_step(self, batch, batch_idx):
        x, y = batch
        lam = self.forward(x).sum(-2)
        nll = (lam - y * torch.log(lam + 1e-8)) / self.gene_scale
        loss = nll.mean()
        self.log("poisson_nll", loss, prog_bar=True)
        return loss


def load_inputs(prefix):
    embs, cnts, locs = get_data(prefix)
    radius = int(read_string(f"{prefix}radius.txt")) / FACTOR
    return embs, cnts.columns, cnts.to_numpy().astype(np.float32), locs, radius


def train_state(prefix, i, epochs, device):
    embs, _, y, locs, radius = load_inputs(prefix)
    mask_size = get_disk_mask(radius).sum()
    mean = np.maximum(y.mean(0), 1e-3)
    dataset = SpotDataset(embs, y, locs, radius)
    model = train_load_model(
        model_class=PoissonSumModel,
        model_kwargs=dict(n_inp=embs.shape[-1], n_out=y.shape[-1], lr=1e-4,
                          log_rate0=np.log(mean / mask_size), gene_scale=mean),
        dataset=dataset, prefix=f"{prefix}states/{i:02d}/",
        batch_size=min(128, y.shape[0] // 16), epochs=epochs, load_saved=False, device=device)
    return model


def predict_all(prefix, n_states, device):
    embs, names, *_ = load_inputs(prefix)
    models = [PoissonSumModel.load_from_checkpoint(f"{prefix}states/{i:02d}/model.pt").to(device).eval()
              for i in range(n_states)]
    out = np.full(embs.shape[:2] + (len(names),), np.nan, np.float32)
    with torch.no_grad():
        for rows in np.array_split(np.arange(embs.shape[0]), embs.shape[0] // 50 + 1):
            x = torch.tensor(embs[rows], device=device)
            out[rows] = np.median([m.lat_to_out(m.inp_to_lat(x)).cpu().numpy() for m in models], 0)
    out[~np.isfinite(embs).all(-1)] = np.nan
    Path(f"{prefix}cnts-super").mkdir(exist_ok=True)
    for k, name in enumerate(names):
        save_pickle(out[..., k], f"{prefix}cnts-super/{name}.pickle")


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
