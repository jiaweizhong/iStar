#!/usr/bin/env python
"""Direction 5: an H&E->expression prior trained with Xenium superpixel truth on one section, tested on another.

Variants evaluated on the test section's formal test ROIs (dense genes, 8/16/32 um):
  (a) transfer   MLP trained on the source section's 8 um Xenium truth (Poisson loss), applied as is
  (b) finetune   (a) fine-tuned on the test section's spots with iStar's objective (MSE of normalised spot sums)
  (c) istar      official iStar trained on the test section's spots only
  (d) interp     Gaussian interpolation of spot densities (sigma 50 um), no H&E
"""
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "istar"))
import istar_audit as ia  # noqa: E402
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402
from image import get_disk_mask  # noqa: E402

SUPER_UM, NB8, RES = 8.0, 128, (8, 16, 32)
N_SEEDS, EPOCHS, FT_EPOCHS, BATCH, LR = 5, 20, 100, 4096, 1e-4


def load_embeddings(prefix):
    with open(prefix / "embeddings-hist.pickle", "rb") as f:
        e = pickle.load(f)
    return np.concatenate([e["cls"], e["sub"], e["rgb"]]).transpose(1, 2, 0).astype(np.float32)  # (H, W, C)


def slide_truth(data, shape):
    genes, gene, x, y, _ = ps.load_transcripts(data / "outs")
    r, c = (y // SUPER_UM).astype(int), (x // SUPER_UM).astype(int)
    ok = (r >= 0) & (c >= 0) & (r < shape[0]) & (c < shape[1])
    flat = r[ok] * shape[1] + c[ok]
    truth = np.zeros((shape[0] * shape[1], len(genes)), np.float32)
    np.add.at(truth, (flat, gene[ok]), 1)
    return genes, truth


class MLP(nn.Module):
    """iStar's network shape (4 x 256 LeakyReLU) with a softplus count output."""

    def __init__(self, n_in, n_out):
        super().__init__()
        layers, d = [], n_in
        for _ in range(4):
            layers += [nn.Linear(d, 256), nn.LeakyReLU(0.1)]
            d = 256
        self.net = nn.Sequential(*layers, nn.Linear(256, n_out), nn.Softplus())

    def forward(self, x):
        return self.net(x)


def train_supervised(x, y, seed, device):
    torch.manual_seed(seed)
    model = MLP(x.shape[1], y.shape[1]).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=LR * 10)
    xt, yt = torch.tensor(x, device=device), torch.tensor(y, device=device)
    loss_fn = nn.PoissonNLLLoss(log_input=False)
    for _ in range(EPOCHS):
        perm = torch.randperm(len(xt), device=device)
        for b in range(0, len(xt), BATCH):
            i = perm[b:b + BATCH]
            loss = loss_fn(model(xt[i]) + 1e-6, yt[i])
            opt.zero_grad()
            loss.backward()
            opt.step()
    return model


def finetune_spots(model, emb, prefix, gene_idx, device):
    """iStar's objective on the target section: MSE of min-max normalised spot sums."""
    cnts = pd.read_csv(prefix / "cnts.tsv", sep="\t", index_col=0)
    locs = pd.read_csv(prefix / "locs.tsv", sep="\t", index_col=0)
    disk = get_disk_mask(int(open(prefix / "radius.txt").read().split()[0]) / 16)
    off = np.argwhere(disk) - np.array(disk.shape) // 2
    ij = np.round(locs[["y", "x"]].to_numpy() / 16).astype(int)
    rr = np.clip(ij[:, None, 0] + off[None, :, 0], 0, emb.shape[0] - 1)
    cc = np.clip(ij[:, None, 1] + off[None, :, 1], 0, emb.shape[1] - 1)
    xs = torch.tensor(emb[rr, cc], device=device)  # (n_spots, n_disk, C)
    y = cnts.to_numpy(np.float32)
    lo, span = y.min(0), np.maximum(y.max(0) - y.min(0), 1e-12)
    yt = torch.tensor((y - lo) / span, device=device)
    lo_t, span_t = torch.tensor(lo, device=device), torch.tensor(span, device=device)
    opt = torch.optim.Adam(model.parameters(), lr=LR)
    for _ in range(FT_EPOCHS):
        perm = torch.randperm(len(xs), device=device)
        for b in range(0, len(xs), 128):
            i = perm[b:b + 128]
            pred = model(xs[i]).sum(1)[:, gene_idx]
            loss = (((pred - lo_t) / span_t - yt[i]) ** 2).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
    return model


@torch.no_grad()
def predict_slide(model, emb, device):
    flat = torch.tensor(emb.reshape(-1, emb.shape[-1]), device=device)
    return torch.cat([model(flat[b:b + 65536]) for b in range(0, len(flat), 65536)]).cpu().numpy().reshape(emb.shape[0], emb.shape[1], -1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--src-data", type=Path, required=True)
    ap.add_argument("--tgt-data", type=Path, required=True)
    ap.add_argument("--tgt-formal", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--device", default="cuda")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    src_emb = load_embeddings(args.src_data / "istar")
    genes, src_truth = slide_truth(args.src_data, src_emb.shape[:2])
    tissue = ia.tissue_mask_superpixels(args.src_data, src_emb.shape[:2]).ravel()
    x = src_emb.reshape(-1, src_emb.shape[-1])[tissue]
    y = src_truth[tissue]
    del src_emb, src_truth
    print(f"training on {len(x)} tissue superpixels x {y.shape[1]} genes", flush=True)

    tgt_prefix = args.tgt_data / "istar"
    tgt_emb = load_embeddings(tgt_prefix)
    tgt_genes = pd.read_csv(tgt_prefix / "cnts.tsv", sep="\t", index_col=0, nrows=1).columns
    gene_idx = torch.tensor([list(genes).index(g) for g in tgt_genes], device=args.device)
    preds = {"transfer": [], "finetune": []}
    for seed in range(N_SEEDS):
        model = train_supervised(x, y, seed, args.device)
        preds["transfer"].append(predict_slide(model, tgt_emb, args.device))
        model = finetune_spots(model, tgt_emb, tgt_prefix, gene_idx, args.device)
        preds["finetune"].append(predict_slide(model, tgt_emb, args.device))
        print(f"seed {seed} done", flush=True)
    preds = {k: np.median(v, 0) for k, v in preds.items()}
    np.savez_compressed(args.out / "predictions.npz", genes=np.asarray(genes), **preds)

    # evaluation on the target section's formal test ROIs
    rois = pd.read_csv(args.tgt_formal / "rois.csv")
    rois = rois[rois.role == "test"]
    panel = pd.read_csv(args.tgt_formal / "genes.csv")
    panel = panel[panel.stratum.isin(pa.DENSE)]
    tg, tgene, tx, ty, _ = ps.load_transcripts(args.tgt_data / "outs")
    spots = pd.read_csv(tgt_prefix / "spots.csv")[["x_um", "y_um"]].to_numpy()
    cnts = pd.read_csv(tgt_prefix / "cnts.tsv", sep="\t", index_col=0)
    rows = []
    for r in rois.itertuples():
        r0, c0 = int(r.y0 / SUPER_UM), int(r.x0 / SUPER_UM)
        crop = ps.crop(tgene, tx, ty, (r.x0, r.y0))
        truth = ps.superpixel_maps(*crop, 8, len(tg))
        half = np.random.default_rng(ps.SEED).random(crop[0].size) < 0.5
        h1 = ps.superpixel_maps(*(a[half] for a in crop), 8, len(tg))
        h2 = ps.superpixel_maps(*(a[~half] for a in crop), 8, len(tg))
        rr, cc = np.meshgrid(np.arange(NB8), np.arange(NB8), indexing="ij")
        centers = np.c_[r.x0 + (cc.ravel() + 0.5) * SUPER_UM, r.y0 + (rr.ravel() + 0.5) * SUPER_UM]
        interp = ia.interp_prediction(spots, cnts, centers, panel.gene.to_list())
        for gi, row in enumerate(panel.itertuples()):
            k = list(genes).index(row.gene)  # model outputs follow the source section's gene order, not the target's
            with open(tgt_prefix / "cnts-super" / f"{row.gene}.pickle", "rb") as f:
                istar = np.nan_to_num(pickle.load(f)[r0:r0 + NB8, c0:c0 + NB8])
            variants = {"transfer": preds["transfer"][r0:r0 + NB8, c0:c0 + NB8, k], "finetune": preds["finetune"][r0:r0 + NB8, c0:c0 + NB8, k],
                        "istar": istar, "interp": interp[:, gi].reshape(NB8, NB8)}
            for res in RES:
                f = res // 8
                g_ = ia.block(truth[row.code].reshape(NB8, NB8), f)
                floor = np.abs(ia.block(h1[row.code].reshape(NB8, NB8), f) - ia.block(h2[row.code].reshape(NB8, NB8), f)).sum() / max(ia.block(h2[row.code].reshape(NB8, NB8), f).sum(), 1e-12)
                rec = {"roi": r.roi, "res_um": res, "gene": row.gene, "stratum": row.stratum, "floor_full_depth": floor / np.sqrt(2)}
                for name, v in variants.items():
                    rec[name] = np.abs(ia.block(v, f) - g_).sum() / max(g_.sum(), 1e-12)
                rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "xenium_prior_eval.csv", index=False)
    rng = np.random.default_rng(st.SEED)
    out["transfer_minus_istar"] = out.transfer - out.istar
    out["finetune_minus_istar"] = out.finetune - out.istar
    summ = [{"quantity": col, "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(out, col, rng, res)))}
            for res in RES for col in ("transfer", "finetune", "istar", "interp", "floor_full_depth",
                                       "transfer_minus_istar", "finetune_minus_istar")]
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "xenium_prior_summary.csv", index=False)
    s8 = summ[summ.res_um == 8].set_index("quantity")
    verdict = {"transfer_beats_istar_8um": bool(s8.loc["transfer_minus_istar", "ci_hi"] < 0),
               "finetune_beats_istar_8um": bool(s8.loc["finetune_minus_istar", "ci_hi"] < 0)}
    (args.out / "verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
