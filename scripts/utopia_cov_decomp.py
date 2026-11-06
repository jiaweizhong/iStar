#!/usr/bin/env python
"""Covariance term of UTOPIA's pooled FDP (reviewer request; report, "UTOPIA 协方差分解"). For each setting, target and
resolution, over the P = 8 random placements: w_c = R_c / sum_j R_j (0 if no discoveries), FDP_c = V_c / R_c (0 if
R_c = 0), pooled FDP = sum_c w_c FDP_c. With population moments over placements the identity
    mean(FDP) = sum_c mean(w_c) mean(FDP_c) + sum_c cov(w_c, FDP_c)
holds exactly; we report both terms, the share C / mean(FDP), and corr(w_c, FDP_c) next to corr(R_c, FDP_c)
(clusters with discoveries in >= 3 placements). Averaged over targets; 95% CIs from a bootstrap over placements.
Input: results/phase1/utopia_original/cluster_fdp/<setting>_p<k>.csv (scripts/utopia_cluster_fdp.py)."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
IN = ROOT / "results/phase1/utopia_original/cluster_fdp"
OUT = ROOT / "results/phase1/utopia_original/cov_decomp.csv"
B = 2000


def terms(R, V):
    """R, V: placements x clusters. Returns (mean pooled FDP, first term, covariance term)."""
    tot = R.sum(1, keepdims=True)
    w = np.where(tot > 0, R / np.maximum(tot, 1), 0.0)
    f = np.where(R > 0, V / np.maximum(R, 1), 0.0)
    pooled = (w * f).sum(1)
    first = (w.mean(0) * f.mean(0)).sum()
    cov = ((w - w.mean(0)) * (f - f.mean(0))).mean(0).sum()
    return pooled.mean(), first, cov


def main():
    d = pd.concat([pd.read_csv(f).assign(setting=f.stem.rsplit("_", 1)[0], placement=f.stem.rsplit("_", 1)[1])
                   for f in sorted(IN.glob("*.csv"))])
    rng = np.random.default_rng(0)
    rows, corr_rows = [], []
    for (setting, res), g in d.groupby(["setting", "res_um"]):
        cubes = {}
        for t, gt in g.groupby("target"):
            R = gt.pivot_table(index="placement", columns="cluster", values="R", aggfunc="sum").fillna(0).to_numpy(float)
            V = gt.pivot_table(index="placement", columns="cluster", values="V", aggfunc="sum").fillna(0).to_numpy(float)
            cubes[t] = (R, V)
            tot = R.sum(1, keepdims=True)
            w, f = np.where(tot > 0, R / np.maximum(tot, 1), 0), np.where(R > 0, V / np.maximum(R, 1), np.nan)
            for c in range(R.shape[1]):
                ok = R[:, c] > 0
                if ok.sum() >= 3 and np.std(f[ok, c]) > 0 and np.std(R[ok, c]) > 0:
                    corr_rows.append({"setting": setting, "res_um": res, "target": t, "cluster": c,
                                      "corr_R_fdp": np.corrcoef(R[ok, c], f[ok, c])[0, 1],
                                      "corr_w_fdp": np.corrcoef(w[ok, c], f[ok, c])[0, 1]})
        P = next(iter(cubes.values()))[0].shape[0]
        est = np.array([terms(R, V) for R, V in cubes.values()]).mean(0)
        boot = []
        for _ in range(B):
            idx = rng.integers(0, P, P)
            boot.append(np.array([terms(R[idx], V[idx]) for R, V in cubes.values()]).mean(0))
        boot = np.array(boot)
        share = boot[:, 2] / boot[:, 0]
        rows.append({"setting": setting, "res_um": res, "n_targets": len(cubes), "placements": P,
                     "mean_fdp": est[0], "first_term": est[1], "cov_term": est[2], "cov_share": est[2] / est[0],
                     "cov_lo": np.quantile(boot[:, 2], 0.025), "cov_hi": np.quantile(boot[:, 2], 0.975),
                     "share_lo": np.quantile(share, 0.025), "share_hi": np.quantile(share, 0.975),
                     "first_lo": np.quantile(boot[:, 1], 0.025), "first_hi": np.quantile(boot[:, 1], 0.975)})
    R = pd.DataFrame(rows)
    C = pd.DataFrame(corr_rows).groupby(["setting", "res_um"])[["corr_R_fdp", "corr_w_fdp"]].median().reset_index()
    R = R.merge(C, on=["setting", "res_um"], how="left")
    R.to_csv(OUT, index=False)
    pd.set_option("display.width", 250)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
