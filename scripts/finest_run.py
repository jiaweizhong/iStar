#!/usr/bin/env python
"""Cross-method check 2 (report, "跨方法检验二：FineST"): train FineST with its released iStar-feature path and
HIPT parameters on one section, decode every tissue superpixel, clip at 0 and rescale each gene so its predicted
total over the training spot discs equals the observed total; save in iStar's cnts-super format."""
import argparse
import importlib
import json
import logging
import pickle
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "FineST" / ".deps"))  # anndata 0.11.4 + natsort, installed here, not in the shared venv
PKG = ROOT / "FineST" / "FineST"
PARAMS = ROOT / "FineST" / "parameter" / "parameters_CRC16_HIPT.json"


def load_finest():
    """Import the training/inference modules without the package __init__; scanpy / squidpy are only used by
    preprocessing and plotting functions that are never called here."""
    for name in ("scanpy", "squidpy"):
        if name not in sys.modules:
            m = types.ModuleType(name)
            m.AnnData = type("AnnData", (), {})
            m.read, m.logging = None, types.SimpleNamespace()
            sys.modules[name] = m
    pkg = types.ModuleType("FineST")
    pkg.__path__ = [str(PKG)]
    sys.modules["FineST"] = pkg
    mods = {n: importlib.import_module(f"FineST.{n}") for n in ("utils", "loadData", "model", "traintest")}
    src = (PKG / "processData.py").read_text()  # only istar_embeds_convert, which needs numpy/torch/cKDTree/pickle
    start = src.index("def istar_embeds_convert")
    end = src.index("\ndef ", start + 10)
    ns = {"np": np, "torch": torch, "pickle": pickle}
    exec("from scipy.spatial import cKDTree\n" + src[start:end], ns)
    mods["istar_embeds_convert"] = ns["istar_embeds_convert"]
    return mods


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("data", type=Path)
    ap.add_argument("--formal", type=Path, required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--seed", type=int, default=666, help="FineST fixes 666 in prepare_training; other values for E4")
    args = ap.parse_args()
    F = load_finest()
    if args.seed != 666:  # model.py calls setup_seed(666) by global name; redirect it to the requested seed
        orig = F["model"].setup_seed
        F["model"].setup_seed = lambda _s: orig(args.seed)
    src = args.data / "istar"
    out = args.data / ("istar_finest" if args.seed == 666 else f"istar_finest_s{args.seed}")
    work = out / "work"
    (out / "cnts-super").mkdir(parents=True, exist_ok=True)
    work.mkdir(exist_ok=True)

    cnts = pd.read_csv(src / "cnts.tsv", sep="\t", index_col=0)
    genes = [g for g in (src / "gene-names.txt").read_text().split() if g in cnts.columns]
    cnts = cnts[genes]
    locs = pd.read_csv(src / "locs.tsv", sep="\t", index_col=0).loc[cnts.index]
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    with Image.open(src / "he.jpg") as im:
        current_shape = np.array([im.size[1], im.size[0]])
    locs_order, _, imgs_2d = F["istar_embeds_convert"](src / "embeddings-hist.pickle", locs, current_shape, "sub", 16)
    torch.save(imgs_2d.float(), work / "img.pth")
    pd.DataFrame(np.c_[locs[["y", "x"]].to_numpy(), np.round(locs[["y", "x"]].to_numpy() / 200)]).to_csv(
        work / "spatial_pos.csv", header=False, index=False)
    np.save(work / "reduced_mtx.npy", cnts.to_numpy(np.float32).T)

    params = json.loads(PARAMS.read_text())
    params["n_input_matrix"] = len(genes)
    (work / "weights").mkdir(exist_ok=True)
    logging.basicConfig(filename=work / "train.log", level=logging.INFO)
    logger = logging.getLogger("finest")
    model, tr, te, opt, crit = F["model"].prepare_training(
        params, str(work / "img.pth"), hist_model="istar", dataset_class="Visium16",
        spatial_pos_path=str(work / "spatial_pos.csv"), reduced_mtx_path=str(work / "reduced_mtx.npy"))
    dir_name, trl, tel, best_epoch, best_loss = F["traintest"].train_model_fst(
        params, model, tr, te, opt, crit, str(work / "weights"), logger, dataset_class="Visium16")
    ck = torch.load(Path(dir_name) / f"epoch_{best_epoch}.pt", map_location="cuda", weights_only=False)
    model.load_state_dict(ck["model_state_dict"])
    model.eval()
    json.dump({"best_epoch": int(best_epoch), "best_loss": float(best_loss), "train": list(map(float, trl)),
               "test": list(map(float, tel))}, open(out / "training.json", "w"))

    # decode every superpixel (FineST step 2 decodes each sub-spot the same way)
    with open(src / "embeddings-hist.pickle", "rb") as f:
        sub = np.asarray(pickle.load(f)["sub"], np.float32)  # 384 x H x W
    H, W = sub.shape[1:]
    X = torch.from_numpy(sub.reshape(sub.shape[0], -1).T.copy())
    del sub
    pred = np.zeros((H * W, len(genes)), np.float32)
    with torch.no_grad():
        for i in range(0, len(X), 65536):
            pred[i:i + 65536] = model.matrix_decoder(model.image_encoder(X[i:i + 65536].cuda())).cpu().numpy()
    np.nan_to_num(pred, copy=False)
    raw_neg = float((pred < 0).mean())
    pred = np.maximum(pred, 0)

    # scale rule: predicted total over training spot discs = observed total, per gene (spot counts only)
    import phase1_rescale as pr
    s = pr.Section(args.name, args.data, args.formal)  # same disc mask and tissue mask as the evaluation
    idx = [genes.index(g) for g in s.genes]
    pred = pred[:, idx]
    pred[~s.tissue] = 0
    disc = np.asarray(s.S @ pred).sum(0)
    obs = s.Y.sum(0)
    c = obs / np.maximum(disc, 1e-12)
    pred *= c[None, :].astype(np.float32)
    for k, g in enumerate(s.genes):
        with open(out / "cnts-super" / f"{g}.pickle", "wb") as f:
            pickle.dump(pred[:, k].reshape(H, W), f)
    pd.DataFrame({"gene": s.genes, "scale": c}).to_csv(out / "scale_factors.csv", index=False)
    print(f"{args.name}: best epoch {best_epoch}, negative fraction before clipping {raw_neg:.3f}, "
          f"scale median {np.median(c):.3g} [{np.min(c):.3g}, {np.max(c):.3g}]", flush=True)


if __name__ == "__main__":
    main()
