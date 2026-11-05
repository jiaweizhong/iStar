#!/usr/bin/env python
"""Drop-in replacement for UTOPIA's UNI feature step (UTOPIA/img_process/feature_extraction_uni.py), whose weights
are gated: the same 224 px context around each 16 px superpixel, the same [CLS | centre patch token] 2048-d
feature and the same embeddings_part_*.npy output, with DINOv3 ViT-L/16 (also 1024-d, patch 16) as the encoder."""
import argparse
import os

import numpy as np
import timm
import torch
import tqdm
from torch.utils.data import DataLoader

from UTOPIA.img_process.feature_extraction_uni import PatchDataset
from UTOPIA.utils.io import load_image

MODEL = "vit_large_patch16_dinov3.lvd1689m"
PART = 200_000  # part files are read back in order, any size; small parts keep host RAM low


@torch.inference_mode()
def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data_path", required=True)
    ap.add_argument("--batch_size", type=int, default=512)
    ap.add_argument("--num_workers", type=int, default=4)
    args = ap.parse_args()
    model = timm.create_model(MODEL, pretrained=True, num_classes=0, global_pool="").cuda().eval()
    n_prefix = model.num_prefix_tokens  # cls + register tokens
    he = load_image(os.path.join(args.data_path, "HE", "he.png"))
    os.makedirs(os.path.join(args.data_path, "embeddings"), exist_ok=True)
    loader = DataLoader(PatchDataset(he), batch_size=args.batch_size, num_workers=args.num_workers, pin_memory=True)
    buf, part, done = [], 0, 0
    for patches, _ in tqdm.tqdm(loader):
        with torch.autocast("cuda", dtype=torch.bfloat16):
            tok = model.forward_features(patches.cuda(non_blocking=True))
        tok = tok.float()
        centre = tok[:, n_prefix:].reshape(len(tok), 14, 14, -1)[:, 7, 7]
        buf.append(torch.cat([tok[:, 0], centre], 1).cpu().numpy())
        done += len(tok)
        if done // PART > part or done == len(loader.dataset):
            np.save(os.path.join(args.data_path, "embeddings", f"embeddings_part_{part}.npy"), np.concatenate(buf))
            buf, part = [], part + 1


if __name__ == "__main__":
    main()
