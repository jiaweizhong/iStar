#!/usr/bin/env python
"""UTOPIA-style comparison (pre-registered in the report, "UTOPIA 式对照"): conformal selection of positions above a
spot-derived threshold with BH per gene x resolution, calibrated per gene (U0), per gene x histology cluster (U1,
UTOPIA-style) or gene-agnostically (G), within section, across sections and across tissues."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import istar_audit as ia  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase1_prototypes as pp  # noqa: E402
import phase1_selection as psel  # noqa: E402

TOP = 0.90
LEVELS = (0.1, 0.2)
N_PCS, N_CLUSTERS, MIN_CLUSTER = 50, 15, 20


def section_frame(data, formal, residuals, roles):
    """Residual rows (p, g, inside) of the requested ROI roles with tau and the histology cluster of each block."""
    t = residuals[residuals.roi.str.startswith(roles)].copy()
    t["sp"] = t.groupby(["roi", "res_um", "gene"]).cumcount() if "sp" not in t else t.sp
    cnts = pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0)
    dens = cnts[sorted(t.gene.unique())] / (np.pi * ps.SPOT_RADIUS ** 2)
    tau = {(g, res): float(np.quantile(dens[g] * res ** 2, TOP)) for g in dens.columns for res in pp.RES}
    t["tau"] = [tau[k] for k in zip(t.gene, t.res_um)]
    # histology clusters on block-averaged HIPT features of all ROIs of the section
    embs = ia.load_pickle(data / "istar" / "embeddings-hist.pickle")
    feat = np.concatenate([np.stack(embs["cls"]), np.stack(embs["sub"])])  # (C, H, W)
    rois = pd.read_csv(formal / "rois.csv")
    labels = {}
    for res in pp.RES:
        f = res // 8
        blocks, keys = [], []
        for r in rois.itertuples():
            r0, c0 = int(r.y0 / pp.SUPER_UM), int(r.x0 / pp.SUPER_UM)
            x = np.nan_to_num(feat[:, r0:r0 + pp.NB8, c0:c0 + pp.NB8])
            x = x.reshape(len(x), pp.NB8 // f, f, pp.NB8 // f, f).mean((2, 4)).reshape(len(x), -1).T
            blocks.append(x)
            keys += [(r.roi, res, i) for i in range(len(x))]
        X = np.concatenate(blocks)
        z = PCA(N_PCS, random_state=0).fit_transform(X)
        lab = KMeans(N_CLUSTERS, n_init=10, random_state=0).fit_predict(z)
        labels |= dict(zip(keys, lab))
    t["cluster"] = [labels[k] for k in zip(t.roi, t.res_um, t.sp)]
    return t.reset_index(drop=True)


def pvalues(cal, test, mode):
    """Conformal p-values for H0: g <= tau, scored by prediction (U0, U1) or prediction / tau (G)."""
    out = np.full(len(test), np.nan)
    if mode == "G":
        cs, ts = cal.p / cal.tau, test.p / test.tau
        for (res, inside), c in cal.groupby(["res_um", "inside"]):
            idx = np.flatnonzero(((test.res_um == res) & (test.inside == inside)).to_numpy())
            null = np.sort(cs[c.index][c.g <= c.tau].to_numpy())
            out[idx] = (1 + null.size - np.searchsorted(null, ts.to_numpy()[idx], side="left")) / (len(c) + 1)
        return out
    keys = ["gene", "res_um"] + (["cluster"] if mode == "U1" else [])
    base = {k: c for k, c in cal.groupby(["gene", "res_um"])}
    groups = {k: c for k, c in cal.groupby(keys)}
    for k, tt in test.groupby(keys):
        c = groups.get(k)
        if c is None or len(c) < MIN_CLUSTER:
            c = base.get(k[:2])
        if c is None:
            continue
        null = np.sort(c.p[c.g <= c.tau].to_numpy())
        out[tt.index] = (1 + null.size - np.searchsorted(null, tt.p.to_numpy(), side="left")) / (len(c) + 1)
    return out


def evaluate(cal, test, modes, scenario, rows):
    test = test.copy()
    pos = (test.g > test.tau).to_numpy()
    for mode in modes:
        pv = pvalues(cal, test, mode)
        for q in LEVELS:
            sel = np.zeros(len(test), bool)
            for _, idx in test.groupby(["gene", "res_um"]).indices.items():
                ok = np.isfinite(pv[idx])
                sel[idx[ok]] = psel.bh(pv[idx][ok], q)
            for res in pp.RES:
                m = (test.res_um == res).to_numpy()
                n = int(sel[m].sum())
                rows.append({"scenario": scenario, "method": mode, "q": q, "res_um": res, "n_calls": n,
                             "fdr": float((sel[m] & ~pos[m]).sum() / max(n, 1)),
                             "recall": float((sel[m] & pos[m]).sum() / max(pos[m].sum(), 1)),
                             "pos_frac": float(pos[m].mean())})
        print(f"{scenario} {mode} done", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True,
                    help="name=data_dir=formal_dir=residual_parquet (all ROIs of the section)")
    ap.add_argument("--cross", action="append", default=[],
                    help="name=rep1_name=data_dir=formal_dir=conformal_dir (test section, calibrated on rep1 all ROIs)")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sec, rows = {}, []
    for s in args.section:
        name, data, formal, res_path = s.split("=")
        resid = pd.read_parquet(res_path)
        sec[name] = {"cal": section_frame(Path(data), Path(formal), resid, "calibration"),
                     "all": section_frame(Path(data), Path(formal), resid, ("calibration", "test")),
                     "test": section_frame(Path(data), Path(formal), resid, "test")}
        evaluate(sec[name]["cal"], sec[name]["test"], ("U0", "U1", "G"), f"within_{name}", rows)
    for s in args.cross:
        name, src, data, formal, conf = s.split("=")
        resid = pd.read_parquet(Path(conf) / "conformal.parquet", columns=["roi", "res_um", "gene", "inside", "p", "g"])
        test = section_frame(Path(data), Path(formal), resid, "test")
        cal = sec[src]["all"][sec[src]["all"].gene.isin(test.gene.unique())].reset_index(drop=True)
        test = test[test.gene.isin(cal.gene.unique())].reset_index(drop=True)
        evaluate(cal, test, ("U0", "U1", "G"), f"cross_{name}", rows)
    for tgt in sec:
        cal = pd.concat([sec[n]["cal"] for n in sec if n != tgt], ignore_index=True)
        evaluate(cal, sec[tgt]["test"], ("G",), f"loto_{tgt}", rows)
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "utopia_summary.csv", index=False)
    verdict = {}
    for (sc, mode, q, res), r in out.set_index(["scenario", "method", "q", "res_um"]).iterrows():
        if (sc.startswith("within") and mode == "U1") or (sc.startswith("loto") and mode == "G"):
            verdict[f"{sc}_{mode}_q{q}_{res}um"] = bool(r.n_calls > 0 and r.fdr <= q)
    (args.out / "utopia_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(out[out.q == 0.1].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
