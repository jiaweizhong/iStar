#!/usr/bin/env python
"""DINOv3 ViT-B/16 histology embeddings in iStar's format (encoder-sensitivity arm of Audit 5).

Mirrors iStar's extract_features.py: 256-px tiles at 0.5 um/px, 16 shifted passes averaged, tile CLS
token as context ('cls'), 16x16 patch tokens as superpixel features ('sub'), mean RGB, then iStar's
smoothing. Writes embeddings-hist.pickle into --out and links the other iStar inputs from --prefix.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import timm
import torch
from einops import reduce

ISTAR = Path(__file__).resolve().parents[1] / "istar"
sys.path.insert(0, str(ISTAR))
from extract_features import save_embeddings, smoothen_embeddings  # noqa: E402
from utils import load_image  # noqa: E402

TILE, SUB, MARGIN, STRIDE, BATCH = 256, 16, 256, 64, 64
MEAN, STD = np.array([0.485, 0.456, 0.406]), np.array([0.229, 0.224, 0.225])
LINKED = ("he.jpg", "cnts.tsv", "locs.tsv", "radius.txt", "gene-names.txt", "pixel-size.txt", "spots.csv")


@torch.no_grad()
def embed_tiles(model, im, device):
    """Patch tokens (h/16, w/16, d) and per-tile CLS broadcast to the same grid for an image divisible by 256."""
    nh, nw = im.shape[0] // TILE, im.shape[1] // TILE
    tiles = im[:nh * TILE, :nw * TILE].reshape(nh, TILE, nw, TILE, 3).transpose(0, 2, 1, 3, 4).reshape(-1, TILE, TILE, 3)
    k = TILE // SUB
    sub, cls = [], []
    for b in range(0, len(tiles), BATCH):
        x = torch.from_numpy(((tiles[b:b + BATCH] / 255.0 - MEAN) / STD).transpose(0, 3, 1, 2)).float().to(device)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            tok = model.forward_features(x).float()
        cls.append(tok[:, 0].cpu().numpy())
        sub.append(tok[:, model.num_prefix_tokens:].reshape(len(x), k, k, -1).cpu().numpy())
    sub, cls = np.concatenate(sub), np.concatenate(cls)
    d = sub.shape[-1]
    sub = sub.reshape(nh, nw, k, k, d).transpose(0, 2, 1, 3, 4).reshape(nh * k, nw * k, d)
    cls = np.repeat(np.repeat(cls.reshape(nh, nw, d), k, 0), k, 1)
    return cls, sub


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--prefix", type=Path, required=True, help="iStar data dir with he.jpg")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--weights", type=Path, required=True)
    ap.add_argument("--device", default="cuda")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(0)

    model = timm.create_model("vit_base_patch16_dinov3.lvd1689m", pretrained=True, num_classes=0,
                              pretrained_cfg_overlay=dict(file=str(args.weights))).to(args.device).eval()
    img = load_image(str(args.prefix / "he.jpg"))
    H, W = img.shape[0] // SUB, img.shape[1] // SUB
    d = model.num_features
    acc_cls, acc_sub, n = np.zeros((H, W, d), np.float32), np.zeros((H, W, d), np.float32), 0
    for s0 in range(0, MARGIN, STRIDE):
        for s1 in range(0, MARGIN, STRIDE):
            im = img[s0:img.shape[0] - MARGIN + s0, s1:img.shape[1] - MARGIN + s1]
            cls, sub = embed_tiles(model, im, args.device)
            r0, c0 = s0 // SUB, s1 // SUB
            acc_cls[r0:r0 + cls.shape[0], c0:c0 + cls.shape[1]] += cls
            acc_sub[r0:r0 + sub.shape[0], c0:c0 + sub.shape[1]] += sub
            n += 1
            print(f"shift {s0},{s1} done", flush=True)
    mar = MARGIN // SUB
    for acc in (acc_cls, acc_sub):
        acc /= n
        acc[-mar:] = 0.0
        acc[:, -mar:] = 0.0

    embs = {"cls": [acc_cls[..., i] for i in range(d)], "sub": [acc_sub[..., i] for i in range(d)],
            "rgb": np.stack([reduce(img[..., i].astype(np.float16) / 255.0, "(h1 h) (w1 w) -> h1 w1", "mean",
                                    h=SUB, w=SUB).astype(np.float32) for i in range(3)])}
    del acc_cls, acc_sub
    embs = smoothen_embeddings(embs, size=16, kernel="uniform", groups=["cls"], method="cv", device=args.device)
    embs = smoothen_embeddings(embs, size=4, kernel="uniform", groups=["sub"], method="cv", device=args.device)
    save_embeddings(embs, str(args.out / "embeddings-hist.pickle"))
    for name in LINKED:
        link = args.out / name
        if not link.exists():
            link.symlink_to(args.prefix / name)


if __name__ == "__main__":
    main()
