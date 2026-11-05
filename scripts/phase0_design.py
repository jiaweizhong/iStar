#!/usr/bin/env python
"""Design audit (pre-registered in the report, "多测一次"): how much a second spot grid, offset to the centroid of
the first grid's triangular gaps, shrinks the feasible set (bounds width and the farthest feasible solution)."""
import argparse
import json
import multiprocessing as mp
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402

OFFSET = (ps.SPOT_PITCH / 2, ps.SPOT_PITCH / 2 / np.sqrt(3))


def run_roi(job):
    roi, roi_idx, data, ctx = job
    G, panel = ctx["G"], ctx["panel"]
    grids = {"single": [(ctx["lab"], ctx["m"], ctx["ops"])], "dual": [(ctx["lab"], ctx["m"], ctx["ops"]),
                                                                     (ctx["lab2"], ctx["m2"], ctx["ops2"])]}
    Ys = {id(lab): ps.spot_counts(*data, lab, m, G) for lab, m, _ in grids["dual"]}
    rng = np.random.default_rng([ps.SEED, roi_idx])
    rows = []
    for res in pa.MAIN_RES:
        nb = ps.ROI_SIZE // res
        n = nb * nb
        pairs, D = ps.grid_edges(nb)
        maps = ps.superpixel_maps(*data, res, G)
        kappa, upper, rho = ctx["calib"][res]
        A1 = ctx["ops"][res]
        measured1 = np.asarray(A1.sum(axis=0)).ravel() > 0
        for row in panel.itertuples():
            c = row.code
            g, u = maps[c], upper[c]
            tau = rho[c] * Ys[id(ctx["lab"])][c].sum() / ctx["spot_frac"]
            pts = np.r_[rng.choice(np.flatnonzero(measured1), pa.N_BOUND_INSIDE, replace=False),
                        rng.choice(np.flatnonzero(~measured1), pa.N_BOUND_GAP, replace=False)]
            s = ps.push_signs(A1, g, measured1)
            s_gap = np.where(g <= g[~measured1].mean(), 1.0, -1.0) * ~measured1
            for design, parts in grids.items():
                A = sp.vstack([ops[res] for _, _, ops in parts], format="csr")
                yv = np.concatenate([Ys[id(lab)][c] for lab, _, _ in parts])
                eps = kappa[c] * np.sqrt(yv + 1)
                cover = np.asarray(A.sum(axis=0)).ravel()
                fs = pa.feasible_set(A, yv, eps, D, g, cover > 0, u, tau, gaps_fixed=False)
                key = {"roi": roi, "res_um": res, "gene": row.gene, "stratum": row.stratum, "design": design}
                r = pa.solve(fs, -(s * np.asarray(A1.sum(axis=0)).ravel() + s_gap))
                far = np.abs(r.x[:n] - g).sum() / max(g.sum(), 1e-12) if r.status == 0 else np.nan
                rows.append({**key, "kind": "farthest", "rel_l1": far, "status": r.status,
                             "measured_frac": float((cover > 0).mean())})
                for j in pts:
                    e = np.zeros(n)
                    e[j] = 1.0
                    lo, hi = pa.solve(fs, e), pa.solve(fs, -e)
                    ok = lo.status == 0 and hi.status == 0
                    rows.append({**key, "kind": "bound", "superpixel": int(j),
                                 "support": "inside" if measured1[j] else "gap", "gt": g[j], "upper": u,
                                 "width": (hi.x[j] - lo.x[j]) if ok else np.nan})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(st.SEED)
    summ, verdict, all_rows = [], {}, []
    for name, data, formal in (s.split("=") for s in args.section):
        ctx = pa.setup(Path(data), Path(formal))
        centers2 = ps.spot_centers(ps.ROI_SIZE, OFFSET)
        ctx["lab2"] = ps.spot_raster(centers2, ps.ROI_SIZE)
        ctx["m2"] = len(centers2)
        ctx["ops2"] = {res: ps.aggregation_operator(ctx["lab2"], res, ctx["m2"]) for res in pa.MAIN_RES}
        shared = {k: v for k, v in ctx.items() if k != "crops"}
        jobs = [(r, i, ctx["crops"][r], shared) for i, r in enumerate(ctx["test_ids"])]
        with ProcessPoolExecutor(max_workers=len(jobs), mp_context=mp.get_context("fork")) as pool:
            df = pd.DataFrame([row for res in pool.map(run_roi, jobs) for row in res]).assign(section=name)
        all_rows.append(df)
        b = df[df.kind == "bound"].pivot_table(index=["roi", "gene", "res_um", "superpixel", "support"],
                                               columns="design", values="width").reset_index()
        b["ratio_m1"] = b.dual / b.single - 1
        f = df[df.kind == "farthest"].pivot_table(index=["roi", "gene", "res_um"], columns="design",
                                                  values="rel_l1").reset_index()
        f["ratio_m1"] = f.dual / f.single - 1
        for res in pa.MAIN_RES:
            rec = {"section": name, "res_um": res}
            for label, t in (("width", b), ("width_inside", b[b.support == "inside"]), ("width_gap", b[b.support == "gap"]),
                             ("farthest", f)):
                rec |= dict(zip((f"{label}_ratio_m1", f"{label}_lo", f"{label}_hi"),
                                pa.boot(t.replace([np.inf, -np.inf], np.nan), "ratio_m1", rng, res)))
            for d in ("single", "dual"):
                rec[f"measured_frac_{d}"] = df[(df.kind == "farthest") & (df.design == d) & (df.res_um == res)].measured_frac.mean()
                rec[f"farthest_rel_l1_{d}"] = f[f.res_um == res][d].median()
            summ.append(rec)
            verdict[f"{name}_{res}um"] = bool(rec["width_hi"] < -0.2)
        print(f"{name} done", flush=True)
    pd.concat(all_rows).to_csv(args.out / "design_rows.csv", index=False)
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "design_summary.csv", index=False)
    (args.out / "design_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
