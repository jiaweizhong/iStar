#!/usr/bin/env python
"""Separate the two explanations of UTOPIA's FDP inflation (report, "UTOPIA 机制核查"), on one run directory.

Calibration designs, all scored with UTOPIA's own p-values (per histology cluster, batch tolerance) and per-cluster BH,
FDP pooled over clusters as in UTOPIA's diagnostic:
  roi_cv      the released design: cross-validated surrogate predictions inside the two calibration ROIs
  blocks_oos  two random contiguous windows of ROI size inside the test region, with the surrogate's ordinary
              (out-of-sample) predictions there; the rest of the test region is tested
  random_oos  the same number of calibration units drawn at random from the test region (same predictions)
blocks_oos vs random_oos isolates spatial contiguity with the prediction mechanism held fixed; roi_cv vs blocks_oos
adds the cross-validated predictions and the ROI tissue. Also reports the null p-value check: the fraction of test
units that are null (truth <= null) with unadjusted p <= t, which is <= t for valid conformal selection p-values, and
the false discoveries V against the bound sum_k m_k t_k at each cluster's own BH threshold.
Run from utopia/ with PYTHONPATH=.  Writes <out>.csv."""
import argparse
import json

import numpy as np
import pandas as pd
from UTOPIA.inference import read_data as rd
from UTOPIA.inference.conformal import bh_adjust, compute_pvals, compute_tolerance, nonconformity_score_clip

SCALES, ROIS, K, Q, TS = [1, 2, 4], [0, 1], 15, 0.1, (0.01, 0.05, 0.1)


def pvals(cy, cyh, ccl, tyh, tcl, null):
    """UTOPIA's get_adj_pvals, returning raw and per-cluster BH-adjusted p-values."""
    raw, adj = np.ones_like(tyh), np.ones_like(tyh)
    for c in range(K):
        ci, ti = ccl == c, tcl == c
        if not ti.any() or not ci.any():
            continue
        tol = compute_tolerance(cyh[ci], cy[ci], tyh[ti], null, "medium")
        p = compute_pvals(nonconformity_score_clip(null * np.ones(ti.sum()), tyh[ti], null),
                          nonconformity_score_clip(cy[ci], cyh[ci], null), tolerance=tol)
        raw[ti], adj[ti] = p, bh_adjust(p)
    return raw, adj


def evaluate(design, draw, cal, test, null):
    cy, cyh, ccl = cal
    ty, tyh, tcl = test
    raw, adj = pvals(cy, cyh, ccl, tyh, tcl, null)
    sel = adj <= Q
    R = int(sel.sum())
    nul = ty <= null
    row = {"design": design, "draw": draw, "n_cal": len(cy), "R": R,
           "FDP": float((sel & nul).sum() / max(R, 1))}
    # conformal selection p-values are valid jointly, P(p_j <= t and H0_j) <= t (Jin & Candes), so check the
    # fraction of all test units that are null with p <= t, and its conditional counterpart for reference
    for t in TS:
        row[f"null_and_p_le_{t}"] = float((nul & (raw <= t)).mean())
        row[f"p_le_{t}_given_null"] = float((raw[nul] <= t).mean()) if nul.any() else np.nan
    # local check: false discoveries vs the bound sum_k m_k t_k, with m_k the test units of cluster k and t_k its BH
    # threshold (largest raw p-value it selects); valid p-values give E[V_k] <= m_k t_k
    bound = 0.0
    for c in np.unique(tcl[sel]):
        k = tcl == c
        bound += k.sum() * raw[k & sel].max()
    row["V"], row["V_bound"] = int((sel & nul).sum()), float(bound)
    row["null_share"] = float(nul.mean())
    return row


def windows(mask, w, rng, n=2, fracs=(0.6, 0.5, 0.4, 0.3)):
    """Top-left corners of n non-overlapping w x w windows whose units are mostly in the test mask; the highest
    feasible fraction in `fracs` is used (the ROIs and background are excluded from the test mask)."""
    H, W = mask.shape
    cs = np.cumsum(np.cumsum(np.pad(mask, ((1, 0), (1, 0))), 0), 1).astype(float)
    step = max(w // 8, 1)
    r, c = np.meshgrid(np.arange(0, H - w + 1, step), np.arange(0, W - w + 1, step), indexing="ij")
    r, c = r.ravel(), c.ravel()
    frac = (cs[r + w, c + w] - cs[r, c + w] - cs[r + w, c] + cs[r, c]) / (w * w)
    for f in fracs:
        cand = np.flatnonzero(frac >= f)
        if cand.size < 2:
            continue
        for _ in range(200):
            first = rng.choice(cand)
            ok = cand[(np.abs(r[cand] - r[first]) >= w) | (np.abs(c[cand] - c[first]) >= w)]
            if ok.size:
                second = rng.choice(ok)
                return [(r[first], c[first]), (r[second], c[second])], f
    raise ValueError("no non-overlapping windows found")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    ap.add_argument("--roi", type=int, required=True, help="ROI side in scale-1 superpixels")
    ap.add_argument("--draws", type=int, default=3)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    main_d = rd.load_main_data(args.run + "/", K, SCALES, ROIS)
    gd = rd.load_gene_data(args.run + "/", ROIS, main_d)
    spec = json.load(open(args.run + "/targets_to_infer.json"))["gene_groups"][0]
    null = spec["null_number"]
    rows = []
    for grp in spec["groups"]:
        genes = grp["genes"]
        cal = rd.load_gene_calib_data(main_d, gd, genes, ROIS, SCALES)
        test = rd.load_gene_test_data(main_d, gd, cal, genes, SCALES)
        for s in SCALES:
            key = {"target": grp.get("name", genes[0]), "res_um": 8 * s}
            T = (test["test_y"][s], test["test_yhat"][s], test["he_clusters"][s])
            rows.append({**key, **evaluate("roi_cv", 0, (cal["calib_y"][s], cal["calib_yhat"][s],
                                                          cal["he_clusters"][s]), T, null)})
            mask = test["test_mask"][s]
            idx = -np.ones(mask.shape, int)
            idx[mask] = np.arange(mask.sum())
            w = args.roi // s
            for d in range(args.draws):
                rng = np.random.default_rng(1000 * d + s)
                inwin = np.zeros(mask.shape, bool)
                corners, f = windows(mask, w, rng)
                for r, c in corners:
                    inwin[r:r + w, c:c + w] = True
                ci = np.zeros(mask.sum(), bool)
                ci[idx[inwin & mask]] = True
                split = lambda m: tuple(a[m] for a in T)  # noqa: E731
                rows.append({**key, "window_frac": f, **evaluate("blocks_oos", d, split(ci), split(~ci), null)})
                ri = np.zeros_like(ci)
                ri[rng.choice(ci.size, ci.sum(), replace=False)] = True
                rows.append({**key, "window_frac": f, **evaluate("random_oos", d, split(ri), split(~ri), null)})
            print(key, flush=True)
    pd.DataFrame(rows).to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
