"""Audit (post-hoc, descriptive): (1) count-split scale check and truth-free restrictions of the deviance;
(2) scstGCN / FineST muscle ratio after per-gene mass matching to spot totals."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

ROOT = Path("/home/jiawei/projects/iStar")
sys.path.insert(0, str(ROOT / "scripts"))
import phase1_aggregate as pg  # noqa: E402
import phase1_rescale as pr  # noqa: E402
from countsplit_check import CELLS, MUSCLE, SEEDS, deviance  # noqa: E402
from crossmethod_eval import MODELS  # noqa: E402

D = Path("/data/datasets/10Xgenomics/xenium_colon_nondiseased")
s = pr.Section("colon", D, ROOT / "results/phase0/formal_colon")
idx = pd.read_csv(D / "istar" / "cnts.tsv", sep="\t", index_col=0).index
pd.set_option("display.width", 240)

# (1) count split
rows = []
for seed in SEEDS:
    tr = pd.read_csv(D / f"countsplit{seed}_train.tsv", sep="\t", index_col=0).loc[idx, s.genes].to_numpy(np.float64)
    va = pd.read_csv(D / f"countsplit{seed}_val.tsv", sep="\t", index_col=0).loc[idx, s.genes].to_numpy(np.float64)
    # spot x gene entries where the training half is zero, and where the gene is low in the spot's neighbourhood
    z0 = tr == 0
    for c in CELLS:
        m = pg.istar_maps(D / f"istar_cs{seed}_{c}", s.genes, s.shape)
        mu = np.asarray(s.S @ m, dtype=np.float64)
        mu_c = np.maximum(mu, 1e-8)
        dev_e = 2 * (np.where(va > 0, va * np.log(np.maximum(va, 1e-300) / mu_c), 0) - (va - mu_c))
        rows.append({"seed": seed, "cell": c,
                     "disc_ratio_vs_train": float(np.median(mu.sum(0) / np.maximum(tr.sum(0), 1))),
                     "dev_all": dev_e.sum(), "dev_trzero": dev_e[z0].sum(),
                     "pred_mass_on_trzero": mu[z0].sum(), "val_mass_on_trzero": va[z0].sum()})
        del m
R = pd.DataFrame(rows)
cs = pd.read_csv(ROOT / "results/phase1/countsplit/countsplit_cells.csv")
R = R.merge(cs[["seed", "cell", "muscle_ratio_mean", "whole_rel_l1"]], on=["seed", "cell"])
print(R.round(4).to_string(index=False))
for seed, g in R.groupby("seed"):
    print("seed", seed, "tau(dev_trzero, muscle)", round(kendalltau(g.dev_trzero, g.muscle_ratio_mean).statistic, 2),
          "selected", g.loc[g.dev_trzero.idxmin(), "cell"], "worst", g.loc[g.dev_trzero.idxmax(), "cell"])

# (2) mass-matched muscle ratio
obs = s.Y.sum(0)
maps = {"istar": s.istar} | {m: pg.istar_maps(D / p, s.genes, s.shape) for m, p in MODELS.items() if (D / p / "cnts-super").exists()}
scaled = {}
for m, v in maps.items():
    c = obs / np.maximum(np.asarray(s.S @ v).sum(0), 1e-12)
    scaled[m] = v * c[None, :].astype(np.float32)
t = pd.DataFrame(s.roi_rows({**{m: v for m, v in maps.items()}, **{m + "_matched": v for m, v in scaled.items()},
                             "interp_50": s.interp}, "test"))
t = t[(t.res_um == 8) & t.roi.isin(MUSCLE)]
out = {}
for roi in MUSCLE:
    g = t[t.roi == roi]
    out[roi] = {m: float((g[m] / g.interp_50).median()) for m in list(maps) + [m + "_matched" for m in maps]}
print(pd.DataFrame(out).round(2).to_string())
