#!/usr/bin/env python
"""Phase 0 statistics and formal Go rules (§4.1 of the experiment record) for one or more formal runs.

Two-way bootstrap over test ROIs and genes (2000 draws, seed 0, 95% percentile CI) of
- the fraction of (ROI, gene) pairs with a substantial difference vs the noise floor, per resolution;
- H2 contrasts: rel_L1(8 um) - rel_L1(32 um) and rel_L1(16 um) - rel_L1(32 um), plus the same for rel_L1 / floor.
All on the +upper+TV alternatives.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

N_BOOT = 2000
SEED = 0
MAIN_RES = (32, 16, 8)
DENSE = ("high", "spatially_variable")
STRATA = ("marker", "high", "medium", "sparse", "spatially_variable")


def two_way_bootstrap(M, rng):
    """Point estimate and 95% CI of nanmean(M), resampling rows (ROIs) and columns (genes) independently."""
    M = np.asarray(M, float)
    est = np.nanmean(M)
    r, c = M.shape
    draws = np.array([np.nanmean(M[rng.integers(0, r, r)][:, rng.integers(0, c, c)]) for _ in range(N_BOOT)])
    lo, hi = np.nanpercentile(draws, [2.5, 97.5])
    return est, lo, hi


def summarize(run_dir, label, rng):
    v = pd.read_csv(run_dir / "verdict.csv")
    v = v[v.constraints == "+upper+TV"]
    rows = []

    def add(quantity, group, contrast, M):
        est, lo, hi = two_way_bootstrap(M, rng)
        rows.append({"run": label, "quantity": quantity, "group": group, "contrast": contrast, "estimate": est,
                     "ci_lo": lo, "ci_hi": hi, "n_roi": M.shape[0], "n_gene": M.shape[1]})

    groups = {s: (s,) for s in STRATA} | {"dense": DENSE}
    for group, strata in groups.items():
        sub = v[v.stratum.isin(strata)]
        for res in MAIN_RES:
            M = sub[sub.res_um == res].pivot_table(index="roi", columns="gene", values="substantial_vs_floor",
                                                   aggfunc="first").astype(float)
            add("frac_substantial", group, f"{res}um", M)
        for col, quantity in (("rel_l1", "delta_rel_l1"), ("l1_over_floor", "delta_l1_over_floor")):
            p = {res: sub[sub.res_um == res].pivot_table(index="roi", columns="gene", values=col) for res in MAIN_RES}
            for fine in (8, 16):
                add(quantity, group, f"{fine}-32um", (p[fine] - p[32]).to_numpy())
    stats = pd.DataFrame(rows)

    def get(quantity, group, contrast):
        return stats[(stats.quantity == quantity) & (stats.group == group) & (stats.contrast == contrast)].iloc[0]

    go = {
        "run": label,
        "c1_all_spots_within_eps": bool((v.spot_within_eps >= 1 - 1e-9).all()),
        "c3_dense_substantial_lo_ge_0.5": all(get("frac_substantial", "dense", f"{r}um").ci_lo >= 0.5 for r in MAIN_RES),
        "c5_high_delta_8_32_lo_gt_0": bool(get("delta_rel_l1", "high", "8-32um").ci_lo > 0),
        "lp_rows": len(v),
    }
    return stats, go


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", action="append", required=True, help="label=results_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    all_stats, gos = [], []
    for spec in args.run:
        label, path = spec.split("=", 1)
        stats, go = summarize(Path(path), label, rng)
        all_stats.append(stats)
        gos.append(go)
    stats, go = pd.concat(all_stats), pd.DataFrame(gos)
    stats.to_csv(args.out / "bootstrap.csv", index=False)
    go.to_csv(args.out / "go_criteria.csv", index=False)

    pd.set_option("display.width", 220)
    fmt = stats.assign(ci=stats.apply(lambda r: f"{r.estimate:.2f} [{r.ci_lo:.2f}, {r.ci_hi:.2f}]", axis=1))
    for quantity in ("frac_substantial", "delta_rel_l1", "delta_l1_over_floor"):
        print(f"\n== {quantity}")
        print(fmt[fmt.quantity == quantity].pivot_table(index=["run", "group"], columns="contrast", values="ci",
                                                        aggfunc="first").to_string())
    print("\n== formal Go criteria")
    print(go.to_string(index=False))


if __name__ == "__main__":
    main()
