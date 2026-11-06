#!/usr/bin/env python
"""Prepare one section for scstGCN (report, "跨方法检验一：scstGCN"): link iStar's inputs under scstGCN's file
names and write Multimodal_feature_map.pickle with histological features from iStar's HIPT embeddings ('hipt') or
from ViT-L/16 patch tokens in place of the gated UNI: DINOv3 ('dinov3') or the ungated pathology model Phikon-v2
('phikon', owkin/phikon-v2, transformers installed in scstGCN/.deps); RGB and position features are computed with
scstGCN's own code. Histological features are cropped to iStar's 8 um grid."""
import argparse
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scstGCN"))
sys.path.append(str(ROOT / "scstGCN" / ".deps"))  # transformers for Phikon-v2; appended so the venv's packages win
import pos_feature_map  # noqa: E402
import RGB_feature_map  # noqa: E402

LINKS = {"he.jpg": "he.jpg", "radius.txt": "radius.txt",
         "gene-names.txt": "gene-names.txt", "pixel-size.txt": "pixel-size.txt", "spots.csv": "spots.csv"}
DINO = "vit_large_patch16_dinov3.lvd1689m"
PHIKON = "owkin/phikon-v2"
MEAN, STD = np.array([0.485, 0.456, 0.406], np.float32), np.array([0.229, 0.224, 0.225], np.float32)


@torch.inference_mode()
def vit_features(img, shape, encoder):
    """scstGCN's UNI step (histological_feature_map.py) with another ViT-L/16: 224 px tiles, ImageNet
    normalization, the 14 x 14 final-layer-normed patch tokens of each tile (prefix tokens dropped)."""
    if encoder in ("dinov3", "uni"):
        import timm
        if encoder == "uni":  # the released encoder; weights must already be in the local HF cache (gated)
            model = timm.create_model("hf-hub:MahmoodLab/uni", pretrained=True, init_values=1e-5,
                                      dynamic_img_size=True).cuda().eval()
        else:
            model = timm.create_model(DINO, pretrained=True, num_classes=0, global_pool="").cuda().eval()
        npre, dim = model.num_prefix_tokens, model.num_features
        run = model.forward_features
        cfg = model.pretrained_cfg
        mean, std = np.array(cfg["mean"], np.float32), np.array(cfg["std"], np.float32)
    else:
        from transformers import AutoModel
        model = AutoModel.from_pretrained(PHIKON).cuda().eval()
        npre, dim = 1, model.config.hidden_size
        run = lambda x: model(pixel_values=x).last_hidden_state  # noqa: E731
        mean, std = MEAN, STD
    H, W = img.shape[:2]
    img = np.pad(img, ((0, (-H) % 224), (0, (-W) % 224), (0, 0)))
    nr, nc = img.shape[0] // 224, img.shape[1] // 224
    out = np.zeros((nr * 14, nc * 14, dim), np.float32)
    for r in range(nr):
        row = (img[r * 224:(r + 1) * 224].astype(np.float32) / 255 - mean) / std  # 224 x (nc*224) x 3
        batch = torch.from_numpy(row.reshape(224, nc, 224, 3).transpose(1, 3, 0, 2).copy()).cuda()
        with torch.autocast("cuda", dtype=torch.bfloat16):
            tok = run(batch)[:, npre:].float()
        assert tok.shape[1] == 196, tok.shape
        out[r * 14:(r + 1) * 14] = tok.reshape(nc, 14, 14, -1).permute(1, 0, 2, 3).reshape(14, nc * 14, -1).cpu().numpy()
    out = out[:shape[0], :shape[1]]
    return [np.ascontiguousarray(out[..., i]) for i in range(out.shape[-1])]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("data", type=Path, help="section dir with istar/")
    ap.add_argument("--features", choices=("hipt", "dinov3", "phikon", "uni"), required=True)
    args = ap.parse_args()
    src = args.data / "istar"
    dst = args.data / f"istar_scstgcn_{args.features}"
    dst.mkdir(exist_ok=True)
    for a, b in LINKS.items():
        if not (dst / b).exists():
            os.symlink(src / a, dst / b)
    for a, b in (("cnts.tsv", "cnts.csv"), ("locs.tsv", "locs.csv")):  # scstGCN reads comma-separated files
        if (dst / b).is_symlink():
            (dst / b).unlink()
        pd.read_csv(src / a, sep="\t", index_col=0).to_csv(dst / b)
    with open(src / "embeddings-hist.pickle", "rb") as f:
        hipt = pickle.load(f)
    shape = hipt["cls"][0].shape
    if args.features == "hipt":
        his = [np.asarray(c, np.float32) for c in hipt["cls"] + hipt["sub"]]
    else:
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        his = vit_features(np.array(Image.open(src / "he.jpg").convert("RGB")), shape, args.features)
    del hipt
    rgb = RGB_feature_map.main(str(dst) + "/")
    assert rgb.shape[1:] == shape, (rgb.shape, shape)
    pos = pos_feature_map.main(str(dst) + "/", his)
    with open(dst / "Multimodal_feature_map.pickle", "wb") as f:
        pickle.dump(dict(his=his, rgb=rgb, pos=pos), f, protocol=4)
    print(dst, shape, len(his), "his +", len(rgb), "rgb +", len(pos), "pos", flush=True)


if __name__ == "__main__":
    main()
