#!/usr/bin/env python
"""Main figures of the audit paper, one per layer, drawn from saved results only:
fig1 measurement limits (theory + two-grid design), fig2 prediction bias (per-ROI error of every method),
fig3 calibration representativeness (number vs match, H&E occupancy diagnostic),
fig4 exchangeable calibration restores FDR (our iStar tile experiment; original UTOPIA ROI vs test-half calibration)."""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.special import i0e, i1e

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "figures"
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
TISSUE = {"breast": BLUE, "mouse": ORANGE, "colon": AQUA}
LABEL = {"breast": "Breast", "mouse": "Mouse brain", "colon": "Colon"}
Q = 0.1

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False, "lines.linewidth": 2,
    "pdf.fonttype": 42, "savefig.dpi": 300, "savefig.bbox": "tight"})


def tissue_of(name):
    return next(t for t in TISSUE if name.startswith(t))


def save(fig, stem):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{stem}.{ext}")
    plt.close(fig)


def fig1():
    th = pd.read_csv(ROOT / "results/phase0/theory/theory_rows.csv")
    th = th[(th.lam > 0) & (th.rel_l1 > 0) & (th.rel_l1_floor > 0)]
    design = pd.read_csv(ROOT / "results/phase0/design/design_summary.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.3, 1]},
                           layout="constrained")

    bins = np.logspace(np.log10(th.lam.quantile(0.01)), np.log10(th.lam.quantile(0.99)), 12)
    mid = np.sqrt(bins[1:] * bins[:-1])
    cut = pd.cut(th.lam, bins)
    for col, color, name in (("rel_l1", BLUE, "Constructed alternative D̃ (lower bound on D)"),
                             ("rel_l1_floor", ORANGE, "Split-half reference")):
        a.scatter(th.lam, th[col], s=4, color=color, alpha=0.15, linewidths=0)
        q = th.groupby(cut, observed=False)[col].quantile([0.25, 0.5, 0.75]).unstack()
        a.fill_between(mid, q[0.25], q[0.75], color=color, alpha=0.2, linewidth=0)
        a.plot(mid, q[0.5], color=color, label=name, marker="o", markersize=4)
    lam = np.logspace(np.log10(bins[0]), np.log10(bins[-1]), 200)
    a.plot(lam, 2 * (i0e(lam) + i1e(lam)), color=MUTED, linestyle="--", linewidth=1.2, label="Poisson thinning N(λ)")
    a.set(xscale="log", yscale="log", xlabel="Expected count per superpixel λ", ylabel="rel L1 vs truth",
          title="a  Depth")
    a.legend(loc="lower left", fontsize=7)

    res = [8, 16, 32]
    for k, (t, d) in enumerate(design.groupby("section", sort=False)):
        d = d.set_index("res_um").loc[res]
        x = np.arange(3) + (k - 1) * 0.22
        b.errorbar(x, d.width_ratio_m1, yerr=[d.width_ratio_m1 - d.width_lo, d.width_hi - d.width_ratio_m1],
                   fmt="o", color=TISSUE[t], markersize=5, capsize=0, elinewidth=2, label=LABEL[t])
    b.axhline(-0.2, color=MUTED, linestyle="--", linewidth=1)
    b.text(-0.4, -0.205, "pre-registered −20% threshold", color=MUTED, fontsize=6.5, va="top")
    b.axhline(0, color=MUTED, linewidth=0.8)
    b.set(xticks=range(3), xticklabels=[f"{r} μm" for r in res], ylabel="Bound width, two grids ÷ one − 1",
          title="b  Offset grid", ylim=(-0.3, 0.02))
    b.legend(loc="upper right", fontsize=7)
    save(fig, "fig1_measurement")


def fig2():
    """Per test ROI, gene-median 8 um error / interpolation (sigma = 50 um) for every method. iStar: all five sections
    (rescale run); scstGCN (median and range over its three encoders) and FineST (first seed): crossmethod audit;
    XFuse: scored on its own support (it does not predict under the blank Breast Rep2 image)."""
    ist = pd.read_csv(ROOT / "results/phase1/rescale/rescale_test_rois.csv")
    ist = ist[ist.res_um == 8].assign(r=lambda d: d.istar / d.interp).groupby(["section", "roi"]).r.median()
    cm = pd.read_csv(ROOT / "results/phase1/crossmethod/test_rois.csv")
    cm["section"] = cm.section.replace({"breast_rep1": "breast_r1", "breast_rep2": "breast_r2"})
    cm = cm.pivot_table(index=["section", "roi"], columns="model", values="ratio_to_interp50")
    xf = pd.read_csv(ROOT / "results/phase1/xfuse/xfuse_roi_ratio_8um.csv").set_index(["section", "roi"]).xfuse
    enc = ["scstgcn_hipt", "scstgcn_dinov3", "scstgcn_phikon"]
    m = pd.DataFrame({"istar": ist}).join(cm[enc + ["finest"]]).join(xf.rename("xfuse")).reset_index()
    m["sc_med"], m["sc_lo"], m["sc_hi"] = m[enc].median(1), m[enc].min(1), m[enc].max(1)
    order = ["breast_r1", "breast_r2", "colon", "mouse_r1", "mouse_r2"]
    m["section"] = pd.Categorical(m.section, order)
    m = m.sort_values(["section", "istar"]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(3.5, 2.5), layout="constrained")
    x = np.arange(len(m)) + m.section.cat.codes.to_numpy() * 0.8
    cols = ["istar", "sc_med", "finest", "xfuse"]
    ax.vlines(x, m[cols].min(axis=1), m[cols].max(axis=1), color=GRID, linewidth=2)
    ax.vlines(x + 0.12, m.sc_lo, m.sc_hi, color=ORANGE, linewidth=1, alpha=0.7)
    for col, color, marker, lab, dx in (("xfuse", YELLOW, "D", "XFuse", -0.12), ("finest", AQUA, "s", "FineST", -0.12),
                                        ("sc_med", ORANGE, "o", "scstGCN (3 encoders)", 0.12),
                                        ("istar", BLUE, "o", "iStar", 0)):
        ax.scatter(x + dx, m[col], s=13, color=color, marker=marker, zorder=3, label=lab, edgecolors="white",
                   linewidths=0.8)
    ax.axhline(1, color=MUTED, linewidth=1, linestyle="--", label="Interpolation")
    names = {"breast_r1": "Breast\nRep1", "breast_r2": "Breast\nRep2", "colon": "Colon", "mouse_r1": "Mouse\nRep1",
             "mouse_r2": "Mouse\nRep2"}
    for s_ in order:
        xs = x[(m.section == s_).to_numpy()]
        ax.text(xs.mean(), 0.66, names[s_], ha="center", va="top", color=MUTED, fontsize=6)
    ax.set(yscale="log", ylim=(0.68, 11), xticks=[], ylabel="Error ÷ interpolation")
    for (sec, roi), note in {("colon", "test_homogeneous"): "muscle", ("breast_r2", "test_boundary"): "blank H&E"}.items():
        i = m.index[(m.section == sec) & (m.roi == roi)][0]
        ax.annotate(note, (x[i], m.istar[i]), xytext=(-9, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=6, color=MUTED)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.set_yticks([0.7, 1, 2, 4, 8])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.grid(axis="x", visible=False)
    h, l = ax.get_legend_handles_labels()
    ax.legend(h[::-1], l[::-1], loc="upper left", fontsize=6, handletextpad=0.2, ncol=2, columnspacing=0.6)
    save(fig, "fig2_prediction")


def fig3():
    rows = pd.read_csv(ROOT / "results/phase1/calib_repr/calib_repr_rows.csv")
    summ = pd.read_csv(ROOT / "results/phase1/calib_repr/calib_repr_summary.csv")
    fig, (a, c) = plt.subplots(2, 1, figsize=(3.5, 4.4), layout="constrained")

    designs = [("random", 3), ("random", 12), ("random", 48), ("matched", 12), ("mismatched", 12), ("mismatched", 48)]
    s = summ[(summ.res_um == 16) & (summ.method == "U0")]
    for k, t in enumerate(TISSUE):
        d = s[s.section == t].set_index(["design", "n_cal"]).loc[designs]
        x = np.arange(len(designs)) + (k - 1) * 0.22
        a.errorbar(x, d.mean_FDP, yerr=[d.mean_FDP - d.ci_lo, d.ci_hi - d.mean_FDP], fmt="o", color=TISSUE[t],
                   markersize=4.5, elinewidth=2, capsize=0, label=LABEL[t])
    a.axhline(Q, color=MUTED, linestyle="--", linewidth=1)
    a.set(xticks=range(len(designs)), xticklabels=[f"{dict(random='rand', matched='match', mismatched='mism')[dz]}\n{n}" for dz, n in designs],
          ylabel="Mean FDP (50 splits)", title="a  Number vs. match", ylim=(0, 0.66))
    a.legend(loc="upper left", fontsize=6, ncol=3, handletextpad=0.1, columnspacing=0.6)

    r = rows[(rows.res_um == 16) & (rows.method == "U0")]
    for t in TISSUE:
        d = r[r.section == t]
        rho = d[["occ_dist", "FDP"]].corr("spearman").iloc[0, 1]
        c.scatter(d.occ_dist, d.FDP, s=6, color=TISSUE[t], alpha=0.5, linewidths=0, label=f"{LABEL[t]}, ρ = {rho:.2f}")
    c.axhline(Q, color=MUTED, linestyle="--", linewidth=1)
    c.set(xlabel="H&E cluster-composition distance\n(calibration vs test, L1)", ylabel="FDP (one split)",
          title="b  H&E-only warning")
    c.legend(loc="upper left", fontsize=6.5, markerscale=2)
    save(fig, "fig3_calibration")


def slope(ax, pairs, labels, title, ylabel=None):
    """pairs: list of (left, right, color, marker) drawn as a two-point slope chart."""
    for l, r, color, marker in pairs:
        ax.plot([0, 1], [l, r], color=color, linewidth=1, alpha=0.6)
        ax.scatter([0, 1], [l, r], s=20, color=color, marker=marker, edgecolors="white", linewidths=0.8, zorder=3)
    ax.axhline(Q, color=MUTED, linestyle="--", linewidth=1)
    ax.set(xticks=[0, 1], xticklabels=labels, xlim=(-0.35, 1.35), title=title, ylabel=ylabel)
    ax.grid(axis="x", visible=False)


def fig4():
    check = pd.read_csv(ROOT / "results/phase1/calib_repr/unit_vs_tile_check.csv")
    m = check[check.method == "U0"].groupby(["section", "res_um", "split"]).FDP.mean().unstack("split").reset_index()
    import glob
    mech = pd.concat([pd.read_csv(f).assign(setting=Path(f).stem.rsplit("_", 1)[0], placement=Path(f).stem.rsplit("_", 1)[1])
                      for f in glob.glob(str(ROOT / "results/phase1/utopia_original/mechanism/*.csv"))])
    mm = (mech.groupby(["setting", "res_um", "design", "placement", "target"]).FDP.mean()
          .groupby(["setting", "res_um", "design"]).mean().unstack("design").reset_index())
    style = {"breast_r1": (BLUE, "o"), "breast_r2": (BLUE, "s"), "colon": (AQUA, "o"), "demo": (YELLOW, "D")}
    fig, (a, b) = plt.subplots(1, 2, figsize=(3.5, 2.2), sharey=True, gridspec_kw={"width_ratios": [1, 1.4]},
                               layout="constrained")
    slope(a, [(r.unit, r.tile, TISSUE[r.section], "o") for r in m.itertuples()], ["Random\nlocations", "Random\ntiles"],
          "a  iStar", "Mean FDP")
    for r in mm.itertuples():
        color, marker = style[r.setting]
        v = [r.roi_cv, r.blocks_oos, r.random_oos]
        b.plot([0, 1, 2], v, color=color, linewidth=1, alpha=0.6)
        b.scatter([0, 1, 2], v, s=18, color=color, marker=marker, edgecolors="white", linewidths=0.8, zorder=3)
    b.axhline(Q, color=MUTED, linestyle="--", linewidth=1)
    b.set(xticks=[0, 1, 2], xticklabels=["ROIs,\ncross-fit", "Blocks,\nheld-out", "Random,\nheld-out"],
          xlim=(-0.35, 2.35), title="b  UTOPIA")
    b.grid(axis="x", visible=False)
    hs = [plt.Line2D([], [], color=c, marker=mk, linestyle="", markersize=4, label=lab) for c, mk, lab in
          ((YELLOW, "D", "Demo"), (BLUE, "o", "Breast Rep1"), (BLUE, "s", "Breast Rep2"), (ORANGE, "o", "Mouse"),
           (AQUA, "o", "Colon"))]
    fig.legend(handles=hs, loc="outside lower center", ncol=5, fontsize=5.8, handletextpad=0.1, columnspacing=0.5)
    save(fig, "fig4_exchangeability")

def fig5():
    d = pd.read_csv(ROOT / "results/phase1/utopia_original/utopia_original_rows.csv")
    d = d[d.scenario.isin(SETTINGS)]
    t = d.groupby(["scenario", "res_um", "target"]).FDP.mean().reset_index()
    fig, axes = plt.subplots(3, 1, figsize=(3.5, 4.0), sharex=True, sharey=True, layout="constrained")
    rng = np.random.default_rng(0)
    for ax, res in zip(axes, (8, 16, 32)):
        for k, (sc, (name, color, marker)) in enumerate(SETTINGS.items()):
            v = t[(t.scenario == sc) & (t.res_um == res)].FDP.to_numpy()
            ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=14, color=color, marker=marker, alpha=0.75,
                       edgecolors="white", linewidths=0.6)
            ax.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, color=INK, linewidth=1.5)
        ax.axhline(Q, color=MUTED, linestyle="--", linewidth=1)
        ax.set(xticks=range(len(SETTINGS)), xticklabels=[n.replace("\n", " ") for n, _, _ in SETTINGS.values()],
               ylabel="Mean FDP")
        ax.set_title(f"{res} µm", fontsize=8)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", labelsize=7)
    save(fig, "fig5_utopia_targets")


SETTINGS = {"D1": ("Demo", YELLOW, "D"), "S1_breast_r1": ("Breast\nRep1", BLUE, "o"),
            "S1_breast_r2": ("Breast\nRep2", BLUE, "s"), "S1_colon": ("Colon", AQUA, "o")}


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
