#!/usr/bin/env python
"""Descriptive XFuse variant (report, XFuse "运行中的修正" item 6): one factor per gene so XFuse's summed prediction
over the training spots it predicts equals their observed counts. Uses only the spot counts XFuse trained on."""
import argparse
import pickle
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "istar"))
from image import get_disk_mask  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True)
    args = ap.parse_args()
    src, dst = args.data / "xfuse", args.data / "xfuse_scaled"
    (dst / "cnts-super").mkdir(parents=True, exist_ok=True)
    for f in ("locs.tsv", "radius.txt"):  # XFuse's own copy is written only after all genes are predicted
        shutil.copy(args.data / "istar" / f, dst / f)
    locs = pd.read_csv(dst / "locs.tsv", sep="\t", index_col=0)
    cnts = pd.read_csv(args.data / "istar" / "cnts.tsv", sep="\t", index_col=0).loc[locs.index]
    r = np.round(locs[["y", "x"]].to_numpy() / 16).astype(int)  # same spot disks as istar_audit.py's spot fit
    disk = get_disk_mask(int(open(dst / "radius.txt").read().split()[0]) / 16)
    off = np.argwhere(disk) - np.array(disk.shape) // 2
    factors = {}
    for p in sorted((src / "cnts-super").glob("*.pickle")):
        with open(p, "rb") as f:
            pred = pickle.load(f)
        rr = np.clip(r[:, None, 0] + off[None, :, 0], 0, pred.shape[0] - 1)
        cc = np.clip(r[:, None, 1] + off[None, :, 1], 0, pred.shape[1] - 1)
        spot = pred[rr, cc]
        ok = np.isfinite(spot).all(1)  # spots XFuse dropped (blank H&E) have no prediction
        factors[p.stem] = cnts[p.stem].to_numpy(float)[ok].sum() / max(spot[ok].sum(), 1e-12)
        with open(dst / "cnts-super" / p.name, "wb") as f:
            pickle.dump(pred * factors[p.stem], f)
    pd.Series(factors, name="factor").to_csv(dst / "factors.csv")
    print(f"{dst}: {len(factors)} genes, factor median {np.median(list(factors.values())):.2f}, "
          f"range {min(factors.values()):.2f}-{max(factors.values()):.2f}")


if __name__ == "__main__":
    main()
