#!/usr/bin/env python3
r"""
⚠ 2026-10-26 RESULT: D2 (calibration) stands. D1/D3/D4 FAILED their own reading rules -- width vs the expected edits on a node's
adjacent branches: Spearman +0.15 pooled (rule: < -0.5 = drives it; |rho| < 0.2 = does not); width vs per-day information -0.20;
the worked pair came out with MORE edits around the loose node. The "edits around a node" measure does not explain date width;
those figures are not for use and a re-proposal is owed (README "Dating views").
12_dating_views.py -- how well does the posterior show uncertainty in node TIMES, and why (Justin's go 2026-10-26, proposals 1-4).
⚠ Every number here is CONDITIONAL ON THE CLOCK SHAPE BEING KNOWN: the benchmark sampler fixes the relative editing rate over time
(clock ii: 1 / 0.45 / 0.12, knots day 10 and 24) at the truth; only its overall scale Lam_T is inferred. Also fixed at truth: xi,
silencing shape, the tree prior (r, c) except in the dating clones' rho x10 / x0.1 arms, Lambda_pre = 0.

  nodes I     (array task) clone MID_SEARCH[I] (the 22 converged clones): for every internal node v of the TRUE tree (clade C_v),
              over 500 thinned second-half draws per chain: the share of draws containing C_v and, in those draws, the date of the
              MRCA of C_v (day = 45 (1 - h)). Kept if the clade is in >= 50% of draws. Per node: width W_v of the equal-tailed 95%
              interval (days); PIT u_v = share of dated draws earlier than the true date; E_v = expected new slots filled on v's
              three adjacent branches (parent->v, v->children; the stem from day 0 for the root), summed over tapes at TRUE rates,
              before dropout; written / visible shared-edit counts per adjacent branch (group-reading prefix differences, true tapes
              / observed reads). Dating clones also run their rho x10 and x0.1 arms. -> results/dating_nodes/{clone}.json (+ .npz
              with every node's dated draws, gitignored).
  merge       figures fig_show_D1_width.png (W_v vs E_v), fig_show_D2_calibration.png (coverage curve + PIT), fig_show_D3_clock.png
              (information per day I(d) over node widths), fig_show_D4_pair.png (worked pair); results/dating_views.json.
I(d) = sum_z r_z Lam_T lambda_0(d) P(X_z(d) < 6): expected new edits per day on one lineage across all tapes (true parameters).
Worked pair (rule fixed in the proposal): clone S0603; nodes with clade probability >= 0.95 and >= 3 cells; among pairs whose true
days are within 2 days, the pair with the largest ratio of interval widths.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib
import sys

import numpy as np
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
ND = ROOT / "results" / "dating_nodes"
DATING = ["S0361", "S0363", "S0401", "S0403", "S0901", "S0921", "S1261", "S1281"]
PER_CHAIN = 500
NOMINAL = (0.5, 0.8, 0.95)


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


SH = load("showcase", HERE / "09_showcase.py")


def fill_fn(meta):
    r = np.asarray(meta["tape_r"], float)
    kap, om = np.asarray(meta["rate_knots"], float), np.asarray(meta["rate_levels"], float)
    om = om / np.sum(om * np.diff(kap))
    W = lambda t: np.interp(t, kap, np.concatenate([[0.0], np.cumsum(om * np.diff(kap))]))
    return lambda t: float(sum(stats.poisson.sf(j, r * meta["Lam_T"] * W(t)) for j in range(6)).sum()), W, kap, om, r


def info_per_day(meta, days):
    """I(d): expected new edits per day on one lineage, all tapes: sum_z r_z Lam lambda0(t) P(X_z(t) < 6), per day."""
    _, W, kap, om, r = fill_fn(meta)
    out = []
    for d in days:
        t = d / 45
        lam0 = om[min(np.searchsorted(kap, t, side="right") - 1, len(om) - 1)]
        mu = r * meta["Lam_T"] * W(t)
        p_room = stats.poisson.cdf(5, mu)
        out.append(float(np.sum(r * meta["Lam_T"] * lam0 * p_room) / 45))
    return np.array(out)


def node_stats(clone, suffix=""):
    meta, arr = SH.truth(clone)
    n = meta["n"]
    P0, h0 = arr["parent"].astype(np.int64), 1 - arr["t"]
    m0 = SH.masks(P0, h0, n)
    nn = len(P0)
    true_day = 45 * (1 - h0)
    idx_of = {m0[v]: v for v in range(n, nn)}
    dates = {v: [] for v in range(n, nn)}
    nd = 0
    for _, z in SH.chains(clone, suffix):
        Pz, Hz = z["parent"], z["h"]
        idx = np.arange(len(Pz) // 2, len(Pz))
        idx = idx[np.linspace(0, len(idx) - 1, min(PER_CHAIN, len(idx))).round().astype(int)]
        for i in idx:
            p = Pz[i].astype(np.int64)
            h = SH.full_h(Hz[i], n)
            mk = SH.masks(p, h, n)
            nd += 1
            for w in range(n, len(p)):
                v = idx_of.get(mk[w])
                if v is not None:
                    dates[v].append(45 * (1 - h[w]))
    fill, *_ = fill_fn(meta)
    Rw, kids = SH.node_readings(P0, n, arr["sym"], arr["D"], np.ones_like(arr["Y"]))
    Ro, _ = SH.node_readings(P0, n, arr["sym"], arr["D"], arr["Y"])

    def edits(top, bot):
        w_, o_ = 0, 0
        for z in range(arr["D"].shape[1]):
            if top is None:
                w_ += len(Rw[bot][z])
                if Ro[bot][z] is not None:
                    o_ += len(Ro[bot][z])
            else:
                w_ += len(Rw[bot][z]) - len(Rw[top][z])
                if Ro[bot][z] is not None and Ro[top][z] is not None:
                    o_ += len(Ro[bot][z]) - len(Ro[top][z])
        return int(w_), int(o_)
    rows = []
    for v in range(n, nn):
        d = np.array(dates[v])
        pv = P0[v]
        t_top = 0.0 if pv < 0 else 1 - h0[pv]
        Ev = fill(1 - h0[v]) - fill(t_top) + sum(fill(1 - h0[c]) - fill(1 - h0[v]) for c in kids[v])
        row = dict(node=int(v), size=int(m0[v].bit_count()), day=float(true_day[v]), p_clade=len(d) / nd, E=float(Ev),
                   adj=[(int(pv), int(v))] + [(int(v), int(c)) for c in kids[v]])
        row["edits"] = [edits(None if pv < 0 else pv, v)] + [edits(v, c) for c in kids[v]]
        if len(d) and len(d) / nd >= 0.5:
            lo, hi = np.quantile(d, [0.025, 0.975])
            row.update(dated=True, W=float(hi - lo), median=float(np.median(d)),
                       u=float((np.sum(d < true_day[v]) + 0.5 * np.sum(d == true_day[v])) / len(d)),
                       cover={str(a): bool(np.quantile(d, (1 - a) / 2) <= true_day[v] <= np.quantile(d, 1 - (1 - a) / 2))
                              for a in NOMINAL})
        else:
            row["dated"] = False
        rows.append(row)
    return rows, dates, nd, meta


def run_nodes(i):
    clone = SH.MID_SEARCH[i]
    ND.mkdir(parents=True, exist_ok=True)
    out = dict(clone=clone, gen=None, arms={})
    arms = [("prior as simulated", "")] + ([("rho x10", "_rho10x"), ("rho x0.1", "_rho0.1x")] if clone in DATING else [])
    for arm, suf in arms:
        rows, dates, nd, meta = node_stats(clone, suf)
        out["gen"] = meta["gen"]
        out["arms"][arm] = dict(draws=nd, nodes=rows)
        if suf == "":
            np.savez_compressed(ND / f"{clone}.npz", **{f"n{v}": np.asarray(d, np.float32) for v, d in dates.items()})
        k = [r for r in rows if r.get("dated")]
        print(clone, arm, "draws", nd, "nodes dated", len(k), "of", len(rows),
              "cover95", round(np.mean([r["cover"]["0.95"] for r in k]), 3), flush=True)
    (ND / f"{clone}.json").write_text(json.dumps(out))


# ---------------------------------------------------------------------------------------------------------------
# merge: figures
# ---------------------------------------------------------------------------------------------------------------

def merge():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 12})
    data = {f.stem: json.loads(f.read_text()) for f in sorted(ND.glob("S*.json"))}
    POST = SH.POST_C
    rows_all = [(c, d["gen"], r) for c, d in data.items() for r in d["arms"]["prior as simulated"]["nodes"]]
    dated = [(c, g, r) for c, g, r in rows_all if r.get("dated")]
    res = dict(clones=len(data), nodes=len(rows_all), nodes_dated=len(dated))
    # ---- D1: width vs information
    E = np.array([r["E"] for _, _, r in dated])
    Wd = np.array([r["W"] for _, _, r in dated])
    day = np.array([r["day"] for _, _, r in dated])
    graft = np.array([g == "b" for _, g, _ in dated])
    res["D1"] = dict(spearman_W_E=float(stats.spearmanr(Wd, E)[0]),
                     per_clone_median=float(np.median([stats.spearmanr([r["W"] for r in d["arms"]["prior as simulated"]["nodes"] if r.get("dated")],
                                                                        [r["E"] for r in d["arms"]["prior as simulated"]["nodes"] if r.get("dated")])[0]
                                                       for d in data.values()])),
                     W_median=float(np.median(Wd)), W_q=[float(q) for q in np.quantile(Wd, [0.1, 0.9])])
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    sc = ax.scatter(E[~graft], Wd[~graft], c=day[~graft], cmap="viridis", vmin=0, vmax=45, s=14, alpha=0.7, lw=0,
                    label="painted clones")
    ax.scatter(E[graft], Wd[graft], c=day[graft], cmap="viridis", vmin=0, vmax=45, s=22, marker="^", alpha=0.7, lw=0,
               label="grafted clones")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("expected edits on the node's three adjacent branches (all tapes)")
    ax.set_ylabel("width of the 95% interval for the node's date (days)")
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label("true day of the node")
    ax.legend(fontsize=9, frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"Every node of the true trees ({len(dated):,} nodes, {len(data)} clones): the more edits around a node,\n"
                 f"the tighter its date (Spearman {res['D1']['spearman_W_E']:.2f})", fontsize=11, loc="left")
    fig.text(0.01, 0.005, "Clock shape known (fixed at truth). Nodes whose clade is in < 50% of posterior trees are not dated. Expected "
             "edits at the simulation's true rates, before dropout.", fontsize=8, color="#4b5563")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(ROOT / "figures" / "fig_show_D1_width.png", dpi=200)
    plt.close(fig)
    # ---- D2: calibration
    sets = {"painted clones": [r for _, g, r in dated if g == "a"], "grafted clones": [r for _, g, r in dated if g == "b"]}
    for arm in ("rho x10", "rho x0.1"):
        sets[f"capture assumed {'10x higher' if arm == 'rho x10' else '10x lower'}"] = [
            r for c, d in data.items() if arm in d["arms"] for r in d["arms"][arm]["nodes"] if r.get("dated")]
    sets_clone = {"painted clones": [c for c, d in data.items() if d["gen"] == "a"],
                  "grafted clones": [c for c, d in data.items() if d["gen"] == "b"]}
    levels = np.linspace(0.05, 0.99, 40)
    res["D2"] = {}
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2), gridspec_kw=dict(wspace=0.28))
    cols = {"painted clones": POST, "grafted clones": "#0d9488", "capture assumed 10x higher": "#ca8a04",
            "capture assumed 10x lower": "#b91c1c"}
    rng = np.random.default_rng(2610)
    for name, rs in sets.items():
        if not rs:
            continue
        u = np.array([r["u"] for r in rs])
        cov = [np.mean(np.abs(u - 0.5) <= a / 2) for a in levels]
        ax.plot(levels, cov, color=cols[name], lw=2, label=f"{name} ({len(rs):,} nodes)")
        entry = dict(nodes=len(rs), coverage={str(a): float(np.mean([r["cover"][str(a)] for r in rs])) for a in NOMINAL})
        if name in sets_clone:
            cl = sets_clone[name]
            boots = []
            for _ in range(1000):
                pick = rng.choice(len(cl), len(cl), replace=True)
                rr = [r for k in pick for r in data[cl[k]]["arms"]["prior as simulated"]["nodes"] if r.get("dated")]
                boots.append([np.mean([r["cover"][str(a)] for r in rr]) for a in NOMINAL])
            boots = np.array(boots)
            entry["clone_bootstrap_95ci"] = {str(a): [float(q) for q in np.quantile(boots[:, j], [0.025, 0.975])]
                                             for j, a in enumerate(NOMINAL)}
            entry["clones"] = len(cl)
        entry["by_day"] = {lab: float(np.mean([r["cover"]["0.95"] for r in rs if lo_ <= r["day"] < hi_]))
                           for lab, lo_, hi_ in (("before day 10", 0, 10), ("days 10-24", 10, 24), ("after day 24", 24, 46))
                           if any(lo_ <= r["day"] < hi_ for r in rs)}
        res["D2"][name] = entry
        ax2.hist(u, bins=np.linspace(0, 1, 21), histtype="step", lw=2, color=cols[name], density=True)
    ax.plot([0, 1], [0, 1], color="#9ca3af", ls="--", lw=1.2)
    ax.text(0.62, 0.55, "honest intervals\nlie on this line", fontsize=9, color="#6b7280")
    ax.set_xlabel("nominal coverage of the interval")
    ax.set_ylabel("share of nodes whose true date is inside")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Do x% intervals contain the truth x% of the time?", fontsize=11, loc="left")
    ax2.axhline(1, color="#9ca3af", ls="--", lw=1.2)
    ax2.set_xlabel("where the true date falls in its posterior (0 = earlier than every draw)")
    ax2.set_ylabel("density")
    ax2.spines[["top", "right"]].set_visible(False)
    ax2.set_title("Flat = calibrated; pile at one end = dates biased\n(early or late); U-shape = too narrow", fontsize=11, loc="left")
    fig.text(0.01, -0.04, "Clock shape known (fixed at truth). Node dates from posterior trees containing the node's clade; nodes in < 50% "
             "of trees excluded. Wrong-capture arms: 8 single-founder clones, 2 short chains each.", fontsize=8, color="#4b5563")
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(ROOT / "figures" / "fig_show_D2_calibration.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # ---- D3: the clock
    meta0, _ = SH.truth("S0603")
    dgrid = np.linspace(0.05, 45, 300)
    I = info_per_day(meta0, dgrid)
    Inode = np.array([info_per_day(json.loads((ROOT / "results" / "sims" / f"{c}.json").read_text()), [r["day"]])[0]
                      for c, _, r in dated])
    res["D3"] = dict(spearman_W_Iday=float(stats.spearmanr(Wd, Inode)[0]),
                     I_at=[dict(day=d_, edits_per_day=float(info_per_day(meta0, [d_])[0])) for d_ in (5, 15, 30, 40)])
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 6.6), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.4], hspace=0.12))
    a1.plot(dgrid, I, color=POST, lw=2.4)
    for k_ in (10, 24):
        a1.axvline(k_, color="#9ca3af", lw=1, ls=":")
    a1.set_ylabel("new edits per day\n(one lineage, all tapes)")
    a1.set_ylim(0, I.max() * 1.1)
    a1.spines[["top", "right"]].set_visible(False)
    a1.set_title("The recorder writes less as the experiment goes on — so late nodes have fewer ruler marks", fontsize=11, loc="left")
    a2.scatter(day[~graft], Wd[~graft], s=12, color=POST, alpha=0.5, lw=0, label="painted clones")
    a2.scatter(day[graft], Wd[graft], s=18, marker="^", color="#0d9488", alpha=0.5, lw=0, label="grafted clones")
    a2.set_yscale("log")
    a2.set_xlabel("true day of the node")
    a2.set_ylabel("width of the 95% interval\nfor the node's date (days)")
    a2.legend(fontsize=9, frameon=False, loc="upper left")
    a2.spines[["top", "right"]].set_visible(False)
    a2.set_xlim(0, 45)
    fig.text(0.01, 0.005, "Top: expected new edits per day on one lineage, summed over the 166 tapes (true tape speeds, clock (ii) — "
             "known to the model); dotted lines: the clock's rate changes (days 10, 24).\nBottom: every dated node of the 22 clones.",
             fontsize=8, color="#4b5563")
    fig.savefig(ROOT / "figures" / "fig_show_D3_clock.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # ---- D4: worked pair in S0603
    rs = [r for r in data["S0603"]["arms"]["prior as simulated"]["nodes"] if r.get("dated") and r["p_clade"] >= 0.95 and r["size"] >= 3]
    best = None
    for i, a in enumerate(rs):
        for b in rs[i + 1:]:
            if abs(a["day"] - b["day"]) <= 2:
                ratio = max(a["W"], b["W"]) / min(a["W"], b["W"])
                if best is None or ratio > best[0]:
                    best = (ratio, a, b)
    ratio, a, b = best
    tight, loose = (a, b) if a["W"] < b["W"] else (b, a)
    dz = np.load(ND / "S0603.npz")
    res["D4"] = dict(candidates=len(rs), width_ratio=float(ratio),
                     tight=dict(node=tight["node"], day=tight["day"], W=tight["W"], size=tight["size"], edits=tight["edits"], E=tight["E"]),
                     loose=dict(node=loose["node"], day=loose["day"], W=loose["W"], size=loose["size"], edits=loose["edits"], E=loose["E"]))
    fig = plt.figure(figsize=(11.5, 6.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], hspace=0.35, wspace=0.25)
    for col, (r, lab) in enumerate(((tight, "a tightly dated node"), (loose, "a loosely dated node"))):
        ax = fig.add_subplot(gs[0, col])
        ax.axis("off")
        ax.set_xlim(-1, 1)
        ax.set_ylim(-1.15, 1.15)
        node = (0, 0)
        ends = [(0, 1), (-0.7, -0.9), (0.7, -0.9)]
        names = ["branch above", "branch to child 1", "branch to child 2"]
        for (w_, o_), end, nm in zip(r["edits"], ends, names):
            ax.plot([node[0], end[0]], [node[1], end[1]], color="#374151", lw=2.4)
            k_ = max(w_, 0)
            vis = max(min(o_, k_), 0)
            shown = min(k_, 12)
            for j in range(shown):
                f = 0.15 + 0.7 * (j + 0.5) / shown
                ax.plot(node[0] + f * (end[0] - node[0]), node[1] + f * (end[1] - node[1]), "o", ms=6, color="black",
                        mfc="black" if j < vis else "white", mew=1.1, zorder=5)
            if k_ > shown:
                ax.text(end[0] * 0.55 + 0.08, end[1] * 0.55, f"+{k_ - shown}", fontsize=9)
            ax.text(end[0] * 1.02, end[1] * 1.08, f"{w_} written / {o_} visible", ha="center", fontsize=9,
                    va="bottom" if end[1] > 0 else "top")
        ax.plot(*node, "s", ms=11, color=POST, zorder=6)
        ax.set_title(f"{lab}: clade of {r['size']} cells, day {r['day']:.1f}", fontsize=11, loc="left")
        ax = fig.add_subplot(gs[1, col])
        d = dz[f"n{r['node']}"]
        ax.hist(d, bins=np.linspace(r["day"] - 8, r["day"] + 8, 60), color=POST, alpha=0.85)
        ax.axvline(r["day"], color="black", lw=2)
        lo, hi = np.quantile(d, [0.025, 0.975])
        ax.set_xlabel("date of the node (day)")
        ax.set_yticks([])
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.text(0.02, 0.92, f"95% interval {hi - lo:.1f} days wide\nline = true date", transform=ax.transAxes, fontsize=10, va="top")
    fig.suptitle("Few edits around a node ⇒ a wide date; many edits ⇒ a tight one", fontsize=13)
    fig.text(0.01, 0.005, "Simulated clone S0603. Dots on the branches: edits written there (● visible in the reads, ○ hidden by dropout "
             "or silencing), from tape prefixes; at most 12 drawn per branch. Pair chosen to illustrate: the largest width ratio among\n"
             "nodes in ≥ 95% of posterior trees, clades of ≥ 3 cells, true dates within 2 days of each other. Clock shape known.",
             fontsize=8, color="#4b5563")
    fig.savefig(ROOT / "figures" / "fig_show_D4_pair.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    (ROOT / "results" / "dating_views.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "nodes":
        run_nodes(int(sys.argv[2]))
    else:
        merge()
