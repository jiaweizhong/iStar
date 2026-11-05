#!/usr/bin/env python
"""Loss x output-layer ablation of iStar (reviewer request; report, "Poisson 重训练的 2x2 消融"): MSE or Poisson loss,
crossed with iStar's ELU(alpha=0.01)+0.01 output or an exponential output. Same features, network, optimiser, epochs,
batch size and seed median as iStar and istar_impute_poisson.py; only the two named parts change.
  mse     : iStar's objective, MSE between the spot-mean prediction and min-max-scaled spot counts
  poisson : Poisson NLL of the spot sum on raw counts, scaled per gene by its mean count (as in istar_impute_poisson.py)
  elu     : ELU(alpha=0.01)+0.01, iStar's output
  exp     : exp of a linear layer, bias initialised at the gene's mean
Run from the istar/ directory; writes <prefix>cnts-super/<gene>.pickle in counts per superpixel."""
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
from impute import ELU, FeedForward, ForwardSumModel, SpotDataset, get_data, normalize  # noqa: E402
from train import get_model as train_load_model  # noqa: E402
from utils import read_string, save_pickle  # noqa: E402

FACTOR = 16


class AblationModel(ForwardSumModel):

    def __init__(self, lr, n_inp, n_out, loss="mse", act="elu", bias0=None, gene_scale=None):
        super().__init__(lr=lr, n_inp=n_inp, n_out=n_out)
        self.loss_kind, self.act = loss, act
        self.net_out = FeedForward(256, n_out, activation=nn.Identity() if act == "exp" else ELU(alpha=0.01, beta=0.01))
        if bias0 is not None:
            with torch.no_grad():
                self.net_out.linear.bias.copy_(torch.as_tensor(bias0, dtype=torch.float32))
        self.register_buffer("gene_scale", torch.as_tensor(
            np.ones(n_out) if gene_scale is None else gene_scale, dtype=torch.float32))
        self.save_hyperparameters()

    def lat_to_out(self, x, indices=None):
        z = self.net_out.forward(x, indices)
        return torch.exp(torch.clamp(z, max=20.0)) if self.act == "exp" else z

    def training_step(self, batch, batch_idx):
        x, y = batch
        pred = self.forward(x)
        if self.loss_kind == "mse":
            loss = ((pred.mean(-2) - y) ** 2).mean()
        else:
            lam = pred.sum(-2).clamp_min(1e-8)
            loss = ((lam - y * torch.log(lam)) / self.gene_scale).mean()
        self.log("loss", loss, prog_bar=True)
        return loss


def load_inputs(prefix):
    embs, cnts, locs = get_data(prefix)
    radius = int(read_string(f"{prefix}radius.txt")) / FACTOR
    return embs, cnts.columns, cnts.to_numpy().astype(np.float32), locs, radius


def targets(y, loss, mask_size):
    """Training targets, initial output bias and the map from model output to counts per superpixel."""
    if loss == "mse":
        _, yn, _, (lo, hi) = normalize(np.zeros((1, 1, 1), np.float32), y)
        mean = np.maximum(yn.mean(0), 1e-3)
        return yn, mean, None, (lo / mask_size, hi / mask_size)  # iStar: y * (max - min) / mask + min / mask
    mean = np.maximum(y.mean(0), 1e-3)
    return y, mean / mask_size, mean, None


def train_state(prefix, i, epochs, device, loss, act):
    embs, _, y, locs, radius = load_inputs(prefix)
    mask_size = get_disk_mask(radius).sum()
    yt, level, scale, _ = targets(y, loss, mask_size)
    bias0 = np.log(level) if act == "exp" else level
    model = train_load_model(
        model_class=AblationModel,
        model_kwargs=dict(n_inp=embs.shape[-1], n_out=y.shape[-1], lr=1e-4, loss=loss, act=act, bias0=bias0,
                          gene_scale=scale),
        dataset=SpotDataset(embs, yt, locs, radius), prefix=f"{prefix}states/{i:02d}/",
        batch_size=min(128, y.shape[0] // 16), epochs=epochs, load_saved=False, device=device)
    return model


def predict_all(prefix, n_states, device, loss):
    embs, names, y, _, radius = load_inputs(prefix)
    _, _, _, rng = targets(y, loss, get_disk_mask(radius).sum())
    models = [AblationModel.load_from_checkpoint(f"{prefix}states/{i:02d}/model.pt").to(device).eval()
              for i in range(n_states)]
    out = np.full(embs.shape[:2] + (len(names),), np.nan, np.float32)
    with torch.no_grad():
        for rows in np.array_split(np.arange(embs.shape[0]), embs.shape[0] // 50 + 1):
            x = torch.tensor(np.nan_to_num(embs[rows]), device=device)
            out[rows] = np.median([m.lat_to_out(m.inp_to_lat(x)).cpu().numpy() for m in models], 0)
    if rng is not None:
        out = out * (rng[1] - rng[0]) + rng[0]
    out[~np.isfinite(embs).all(-1)] = np.nan
    Path(f"{prefix}cnts-super").mkdir(exist_ok=True)
    for k, name in enumerate(names):
        save_pickle(out[..., k], f"{prefix}cnts-super/{name}.pickle")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("prefix")
    ap.add_argument("--loss", choices=("mse", "poisson"), required=True)
    ap.add_argument("--act", choices=("elu", "exp"), required=True)
    ap.add_argument("--epochs", type=int, default=400)
    ap.add_argument("--n-states", type=int, default=5)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--state", type=int, help="train only this seed (internal)")
    args = ap.parse_args()
    if args.state is not None:
        train_state(args.prefix, args.state, args.epochs, args.device, args.loss, args.act)
        return
    for i in range(args.n_states):
        if not os.path.exists(f"{args.prefix}states/{i:02d}/model.pt"):
            subprocess.run([sys.executable, __file__, args.prefix, "--loss", args.loss, "--act", args.act,
                            "--state", str(i), "--epochs", str(args.epochs), "--device", args.device], check=True)
    predict_all(args.prefix, args.n_states, args.device, args.loss)


if __name__ == "__main__":
    main()
