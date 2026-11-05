#!/usr/bin/env python
"""Paper figure: 8 um maps of one epithelial gene in a colon epithelial ROI and a muscle ROI — truth, image-free
interpolation, iStar, iStar retrained with a Poisson loss, and XFuse. Shared log colour scale; reads saved predictions."""
import argparse
import pickle
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "istar"))
import phase0_smoke as ps  # noqa: E402
from istar_audit import SUPER_UM, interp_prediction  # noqa: E402
from make_figures import INK, MUTED, OUT, save  # noqa: E402  (also applies the shared rcParams)

ROWS = (("test_high_density", "Epithelium"), ("test_homogeneous", "Muscle"))
COLS = (("truth", "Truth"), ("interp", "Interpolation"), ("istar", "iStar"), ("istar_poisson", "iStar, Poisson"),
        ("xfuse", "XFuse"))


def load(p):
    with open(p, "rb") as f:
        return pickle.load(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=Path("/data/datasets/10Xgenomics/xenium_colon_nondiseased"))
    ap.add_argument("--formal", type=Path, default=HERE.parent / "results/phase0/formal_colon")
    ap.add_argument("--gene", default="CEACAM5")
    args = ap.parse_args()
    rois = pd.read_csv(args.formal / "rois.csv").set_index("roi")
    genes_all, gene_all, x, y, _ = ps.load_transcripts(args.data / "outs")
    code = list(genes_all).index(args.gene)
    spots = pd.read_csv(args.data / "istar" / "spots.csv")[["x_um", "y_um"]].to_numpy()
    cnts = pd.read_csv(args.data / "istar" / "cnts.tsv", sep="\t", index_col=0)
    full = {k: load(args.data / k / "cnts-super" / f"{args.gene}.pickle") for k, _ in COLS[2:]}
    nb = int(ps.ROI_SIZE / SUPER_UM)

    maps = {}
    for roi, _ in ROWS:
        r0, c0 = int(rois.loc[roi, "y0"] / SUPER_UM), int(rois.loc[roi, "x0"] / SUPER_UM)
        rr, cc = np.meshgrid(np.arange(r0, r0 + nb), np.arange(c0, c0 + nb), indexing="ij")
        centers = np.c_[(cc.ravel() + 0.5) * SUPER_UM, (rr.ravel() + 0.5) * SUPER_UM]
        data = ps.crop(gene_all, x, y, (rois.loc[roi, "x0"], rois.loc[roi, "y0"]))
        maps[roi] = {"truth": ps.superpixel_maps(*data, 8, len(genes_all))[code].reshape(nb, nb),
                     "interp": interp_prediction(spots, cnts, centers, [args.gene])[:, 0].reshape(nb, nb),
                     **{k: np.nan_to_num(v[rr, cc]) for k, v in full.items()}}

    vmax = np.percentile(maps[ROWS[0][0]]["truth"], 99.5)
    norm = LogNorm(vmin=0.01, vmax=vmax)
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_under("white")
    fig, axes = plt.subplots(len(ROWS), len(COLS), figsize=(7.2, 3.15), layout="constrained")
    for i, (roi, rname) in enumerate(ROWS):
        tot = maps[roi]["truth"].sum()
        for j, (k, cname) in enumerate(COLS):
            ax = axes[i, j]
            im = ax.imshow(np.maximum(maps[roi][k], 1e-6), cmap=cmap, norm=norm, interpolation="nearest")
            ax.set(xticks=[], yticks=[])
            ax.grid(False)
            for s in ax.spines.values():
                s.set_visible(True)
                s.set_color(MUTED)
            if i == 0:
                ax.set_title(cname, fontsize=8, loc="center")
            if j == 0:
                ax.set_ylabel(rname, color=INK)
            ratio = maps[roi][k].sum() / max(tot, 1e-12)
            ax.text(0.03, 0.03, f"{ratio:.1f}× total" if k != "truth" else f"{tot:.0f} counts", transform=ax.transAxes,
                    fontsize=6.5, color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=1, alpha=0.8))
    cb = fig.colorbar(im, ax=axes, shrink=0.8, pad=0.01, extend="min")
    cb.set_label(f"{args.gene} counts per 8 µm superpixel", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    save(fig, "fig_maps")
    for roi, m in maps.items():  # total relative to truth, and absolute error per superpixel (counts)
        t = m["truth"]
        print(roi, {k: (round(float(v.sum() / max(t.sum(), 1e-12)), 2), round(float(np.abs(v - t).mean()), 4))
                    for k, v in m.items()})


if __name__ == "__main__":
    main()
