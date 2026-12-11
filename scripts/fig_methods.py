#!/usr/bin/env python
"""Paper figure: one input, four methods. For a breast tumour ROI (ERBB2) and a colon epithelial and a colon muscle ROI
(CEACAM5): the H&E input, the Xenium reference at 8 um, image-free interpolation (sigma = 50 um) and the predictions of
iStar, scstGCN (Phikon-v2 features, the substitute closest to its default UNI), FineST (first seed, rescaled to the spot
totals) and XFuse. One log colour scale per row; each panel is labelled with its total relative to the reference.
Reads saved predictions only."""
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
from make_figures import INK, MUTED, save  # noqa: E402  (also applies the shared rcParams)

D, R0 = Path("/data/datasets/10Xgenomics"), HERE.parent / "results/phase0"
ROWS = (("xenium_breast_sample1", "formal_breast_s1", "test_high_density", "ERBB2", "Breast, tumour"),
        ("xenium_colon_nondiseased", "formal_colon", "test_high_density", "CEACAM5", "Colon, epithelium"),
        ("xenium_colon_nondiseased", "formal_colon", "test_homogeneous", "CEACAM5", "Colon, muscle"))
MODELS = (("istar", "iStar"), ("istar_scstgcn_phikon", "scstGCN"), ("istar_finest", "FineST"), ("xfuse", "XFuse"))
COLS = (("he", "H&E input"), ("truth", "Xenium"), ("interp", "Interpolation")) + MODELS


def load(p):
    with open(p, "rb") as f:
        return pickle.load(f)


def he_crop(data, x0, y0):
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    px = float((data / "istar" / "pixel-size.txt").read_text().split()[0])
    im = Image.open(data / "istar" / "he.jpg")
    box = tuple(int(round(v / px)) for v in (x0, y0, x0 + ps.ROI_SIZE, y0 + ps.ROI_SIZE))
    return np.asarray(im.crop(box).resize((512, 512), Image.LANCZOS))


def main():
    nb = int(ps.ROI_SIZE / SUPER_UM)
    panels, cache = [], {}
    for data, formal, roi, gene, label in ROWS:
        data = D / data
        if data not in cache:
            genes_all, gene_all, x, y, _ = ps.load_transcripts(data / "outs")
            cache = {data: (genes_all, gene_all, x, y)}
        genes_all, gene_all, x, y = cache[data]
        code = list(genes_all).index(gene)
        r = pd.read_csv(R0 / formal / "rois.csv").set_index("roi").loc[roi]
        r0, c0 = int(r.y0 / SUPER_UM), int(r.x0 / SUPER_UM)
        rr, cc = np.meshgrid(np.arange(r0, r0 + nb), np.arange(c0, c0 + nb), indexing="ij")
        centers = np.c_[(cc.ravel() + 0.5) * SUPER_UM, (rr.ravel() + 0.5) * SUPER_UM]
        spots = pd.read_csv(data / "istar" / "spots.csv")[["x_um", "y_um"]].to_numpy()
        cnts = pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0)
        m = {"he": he_crop(data, r.x0, r.y0),
             "truth": ps.superpixel_maps(*ps.crop(gene_all, x, y, (r.x0, r.y0)), 8, len(genes_all))[code].reshape(nb, nb),
             "interp": interp_prediction(spots, cnts, centers, [gene])[:, 0].reshape(nb, nb)}
        for k, _ in MODELS:
            m[k] = np.nan_to_num(load(data / k / "cnts-super" / f"{gene}.pickle")[rr, cc])
        panels.append((label, gene, m))

    fig, axes = plt.subplots(len(ROWS), len(COLS), figsize=(7.2, 3.35), layout="constrained")
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_under("white")
    for i, (label, gene, m) in enumerate(panels):
        tot = m["truth"].sum()
        vmax = np.percentile(panels[0 if gene == "ERBB2" else 1][2]["truth"], 99.5) if i < 2 else \
            np.percentile(panels[1][2]["truth"], 99.5)
        norm = LogNorm(vmin=0.01, vmax=vmax)
        for j, (k, cname) in enumerate(COLS):
            ax = axes[i, j]
            if k == "he":
                ax.imshow(m[k])
            else:
                im = ax.imshow(np.maximum(m[k], 1e-6), cmap=cmap, norm=norm, interpolation="nearest")
                txt = f"{tot:.0f} counts" if k == "truth" else f"{m[k].sum() / max(tot, 1e-12):.1f}× total"
                ax.text(0.03, 0.03, txt, transform=ax.transAxes, fontsize=5.5, color=INK,
                        bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.8))
            ax.set(xticks=[], yticks=[])
            ax.grid(False)
            for s in ax.spines.values():
                s.set_visible(True)
                s.set_color(MUTED)
            if i == 0:
                ax.set_title(cname, fontsize=7, loc="center")
            if j == 0:
                ax.set_ylabel(f"{label}\n$\\mathit{{{gene}}}$", color=INK, fontsize=6.5)
        if i in (0, 2):
            cb = fig.colorbar(im, ax=axes[i if i == 0 else slice(1, 3)], shrink=0.85, pad=0.01, extend="min",
                              aspect=12 if i == 0 else 25)
            cb.set_label(f"$\\mathit{{{gene}}}$ per 8 µm", fontsize=6)
            cb.ax.tick_params(labelsize=5.5)
    save(fig, "fig_methods")
    for label, gene, m in panels:
        t = m["truth"]
        print(label, gene, {k: (round(float(v.sum() / max(t.sum(), 1e-12)), 2), round(float(np.abs(v - t).mean()), 4))
                            for k, v in m.items() if k != "he"})


if __name__ == "__main__":
    main()
