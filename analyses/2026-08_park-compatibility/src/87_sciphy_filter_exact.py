#!/usr/bin/env python3
r"""
87_sciphy_filter_exact.py -- SciPhy's missing-data rule applied EXACTLY to a handful of Park clones (talk figure; re-proposal
approved by Justin 2026-10-24 after 86's greedy failed its own check: median 20% fewer cells than exact).

SciPhy's rule (validation): keep "the largest complete set of tapes without missing data that includes at least a third of all
cells". One tree per clone.
DATA  cached results/dropout_matrix_{arm}.npz, `recovered` = any of the 6 sites read (an unedited tape is all-None, so missing);
      Park's cell filter (>= 100 recovered tapes for Initial/Subclone, >= 20 for the mice).
CLONES (fixed before running): per arm, among clones of >= 20 cells, those nearest the 25th / 50th / 75th percentile of size.
EXACT  integer program. x_z = 1 keeps tape z, y_p = 1 keeps every cell with read pattern p (cells with identical patterns are
       interchangeable, so merging them is exact). For each missing entry of a pattern: x_z + y_p <= 1. sum_p n_p y_p >= ceil(s n_C).
       maximise sum_z x_z  ->  g_C(s) = most tapes that can be kept if a share s of the cells is kept (no dropout: 166 for all s).
       s in {0.1, 0.2, 1/3, 0.5, 0.67, 0.8, 0.9, 1.0}; SciPhy's operating point m* = g_C(1/3).
       u_C = m* |S(T*)| / (reads in the clone), |S(T*)| = all cells complete on the chosen tapes (>= the required count).
       HiGHS (scipy.optimize.milp), 600 s per solve; if the limit binds the result is the bracket [best found, proven bound].
CHECK  task 15: the MILP must equal exact enumeration over all cell subsets on 42 clones of 12-22 cells (same draw as 86).
usage: 87_sciphy_filter_exact.py TASK (0-14 one clone, 15 the check)  |  --plot
Writes results/sciphy_exact/task{NN}.json; --plot: figures/talk/sciphy_filter_{a_curves,b_used}.png,
results/sciphy_filter_exact_summary.json (aggregates and clone sizes only, no barcodes).
"""
from __future__ import annotations

import importlib.util
import json
import math
import pathlib
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
PART = RES / "sciphy_exact"
OUT = HERE.parent / "figures" / "talk"
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
THR = {"Initial": 100, "Subclone": 100, "Mouse1": 20, "Mouse2": 20, "Mouse3": 20}
MINCL, K, TLIM = 20, 166, 600.0
SGRID = [0.1, 0.2, 1 / 3, 0.5, 0.67, 0.8, 0.9, 1.0]
QS = [25, 50, 75]


def load(arm):
    z = np.load(RES / f"dropout_matrix_{arm}.npz")
    Y, clone = z["recovered"], z["clone"]
    sel = (Y.sum(1) >= THR[arm]) & (clone >= 0)
    return Y[sel], clone[sel]


def chosen_clones(arm, Y, clone):
    ids, cnt = np.unique(clone, return_counts=True)
    big = ids[cnt >= MINCL]
    sz = cnt[cnt >= MINCL]
    out = []
    for q in QS:
        target = np.percentile(sz, q)
        for j in np.argsort(np.abs(sz - target), kind="stable"):
            if int(big[j]) not in [c for c, _ in out]:
                out.append((int(big[j]), int(q)))
                break
    return out


def solve(R, s):
    """Exact g(s): most tapes keepable with >= ceil(s n) complete cells. Returns dict with value, bound, tapes, status."""
    n, k = R.shape
    need = math.ceil(s * n - 1e-9)
    pats, inv, cnt = np.unique(R, axis=0, return_inverse=True, return_counts=True)
    P = len(pats)
    rows, cols = np.nonzero(~pats)                                   # missing entries per pattern
    m = len(rows)
    # variables: x_0..x_{k-1}, y_0..y_{P-1}
    A1 = coo_matrix((np.ones(2 * m), (np.r_[np.arange(m), np.arange(m)], np.r_[cols, k + rows])), shape=(m, k + P))
    A2 = coo_matrix((cnt.astype(float), (np.zeros(P, int), k + np.arange(P))), shape=(1, k + P))
    cons = [LinearConstraint(A1, -np.inf, 1), LinearConstraint(A2, need, np.inf)] if m else [LinearConstraint(A2, need, np.inf)]
    c = np.r_[-np.ones(k), np.zeros(P)]
    t0 = time.time()
    r = milp(c, constraints=cons, integrality=np.ones(k + P), bounds=Bounds(0, 1),
             options=dict(time_limit=TLIM, disp=False, mip_rel_gap=0))
    if r.x is None:
        return dict(s=s, need=need, value=None, bound=None, status=r.status, seconds=time.time() - t0)
    tapes = np.flatnonzero(r.x[:k] > 0.5)
    complete = int(R[:, tapes].all(1).sum())
    bound = math.floor(-getattr(r, "mip_dual_bound", r.fun) + 1e-6) if r.status != 0 else len(tapes)
    return dict(s=s, need=need, value=int(len(tapes)), bound=int(bound), exact=bool(r.status == 0 and bound == len(tapes)),
                complete_cells=complete, status=int(r.status), seconds=time.time() - t0)


def exact_enum(R):
    """best[m-1] = max cells with >= m common tapes (copied from 86)."""
    n, k = R.shape
    pad = np.zeros((n, 192), bool)
    pad[:, :k] = R
    words = np.packbits(pad, axis=1, bitorder="little").view(np.uint64)
    common = np.empty((1 << n, 3), np.uint64)
    common[0] = np.packbits(np.r_[np.ones(k, bool), np.zeros(192 - k, bool)], bitorder="little").view(np.uint64)
    for i in range(n):
        common[1 << i:1 << (i + 1)] = common[:1 << i] & words[i]
    m = np.bitwise_count(common).sum(1).astype(int)
    size = np.bitwise_count(np.arange(1 << n, dtype=np.uint64)).astype(int)
    best_at = np.zeros(k + 1, int)
    np.maximum.at(best_at, m, size)
    return np.maximum.accumulate(best_at[::-1])[::-1][1:]


def task(i):
    PART.mkdir(parents=True, exist_ok=True)
    if i == 15:
        rng = np.random.default_rng(24102026)                         # same draw as 86 (it iterated arms in this order)
        rows = []
        for arm in ARMS:
            Y, clone = load(arm)
            ids, cnt = np.unique(clone, return_counts=True)
            for cid in rng.permutation(ids[(cnt >= 12) & (cnt <= 22)])[:10]:
                R = Y[clone == cid]
                n = len(R)
                e = exact_enum(R)
                need = math.ceil(n / 3 - 1e-9)
                m_enum = int(np.max(np.flatnonzero(e >= need)) + 1) if np.any(e >= need) else 0
                r = solve(R, 1 / 3)
                rows.append(dict(arm=arm, n=n, m_enum=m_enum, m_milp=r["value"], exact=r.get("exact")))
        bad = [r for r in rows if r["m_enum"] != r["m_milp"]]
        out = dict(task=15, clones=len(rows), mismatches=len(bad), rows=rows)
        (PART / "task15.json").write_text(json.dumps(out, indent=1))
        print(json.dumps({k: v for k, v in out.items() if k != "rows"}))
        if bad:
            raise SystemExit(f"HARD CHECK FAILED: {len(bad)} mismatches between MILP and enumeration")
        return
    arm = ARMS[i // 3]
    Y, clone = load(arm)
    cid, q = chosen_clones(arm, Y, clone)[i % 3]
    R = Y[clone == cid]
    res = [solve(R, s) for s in SGRID]
    out = dict(task=i, arm=arm, quantile=q, n=int(len(R)), reads=int(R.sum()), patterns=int(len(np.unique(R, axis=0))),
               tapes_complete_in_all=int(R.all(0).sum()), solves=res)
    (PART / f"task{i:02d}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "solves"}))
    for r in res:
        print(" ", r)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15, "xtick.labelsize": 13,
                         "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})
    chk = json.loads((PART / "task15.json").read_text())
    assert chk["mismatches"] == 0
    # Subclone left out of the figures (Justin, 2026-10-24): its clones hit the 600 s limit, so g(s) is only bracketed
    PLOT_ARMS = [a for a in ARMS if a != "Subclone"]
    parts = [json.loads(f.read_text()) for f in sorted(PART.glob("task0*.json")) + sorted(PART.glob("task1[0-4].json"))]
    sub_brackets = [dict(n=p["n"], quantile=p["quantile"], **{k_: r[k_] for k_ in ("value", "bound", "complete_cells")})
                    for p in parts if p["arm"] == "Subclone" for r in p["solves"] if abs(r["s"] - 1 / 3) < 1e-9]
    parts = [p for p in parts if p["arm"] in PLOT_ARMS]
    assert all(r["exact"] for p in parts for r in p["solves"]), "a plotted clone has a non-exact solve"
    LABEL = {"Initial": "Initial (day 10, in vitro)", "Subclone": "Subclone (day 24, in vitro)",
             "Mouse1": "Mouse 1 (day 45)", "Mouse2": "Mouse 2 (day 45)", "Mouse3": "Mouse 3 (day 45)"}
    SHADE = {25: "#93c5fd", 50: "#2563eb", 75: "#1e3a8a"}
    fig, axes = plt.subplots(1, len(PLOT_ARMS), figsize=(18, 6.6), sharey=True)
    summary = []
    for ax, arm in zip(axes, PLOT_ARMS):
        for p in [p for p in parts if p["arm"] == arm]:
            s = [r["s"] for r in p["solves"]]
            v = [r["value"] for r in p["solves"]]
            b = [r["bound"] for r in p["solves"]]
            ax.plot(s, v, "-o", color=SHADE[p["quantile"]], lw=2.5, ms=6, label=f"{p['n']:,} cells")
            if any(bb != vv for bb, vv in zip(b, v)):
                ax.fill_between(s, v, b, color=SHADE[p["quantile"]], alpha=0.2, lw=0)
            r3 = next(r for r in p["solves"] if abs(r["s"] - 1 / 3) < 1e-9)
            summary.append(dict(arm=arm, quantile=p["quantile"], n=p["n"], m_star=r3["value"], m_star_bound=r3["bound"],
                                exact=r3["exact"], kept_cells=r3["complete_cells"], kept_cell_share=r3["complete_cells"] / p["n"],
                                used=r3["value"] * r3["complete_cells"] / p["reads"], reads_share=p["reads"] / (p["n"] * K),
                                all_exact=all(r["exact"] for r in p["solves"])))
        ax.axvline(1 / 3, color="black", ls="--", lw=1.4)
        ax.set_xlim(0, 1.02)
        ax.set_ylim(0, K + 4)
        ax.set_title(LABEL[arm].replace(" (", "\n("), loc="left")
        ax.set_xlabel("share of the clone's cells kept")
        ax.legend(frameon=False, fontsize=12, loc="upper right", title="clone size", title_fontsize=12)
    axes[0].set_ylabel("most tapes that can be kept\nwith no missing data (of 166)")
    axes[0].axhline(K, color="#9ca3af", lw=1, ls=":")
    axes[0].text(0.02, K - 2, "no dropout", va="top", fontsize=12, color="#6b7280")
    axes[0].text(1 / 3 + 0.02, 8, "SciPhy's rule:\n≥ 1/3 of cells", fontsize=12)
    fig.suptitle("Requiring complete data: every cell you keep costs tapes   (3 clones per arm: 25th / 50th / 75th "
                 "percentile size)", x=0.01, ha="left", fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / "sciphy_filter_a_curves.png", dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(12, 7.5))
    y = np.arange(len(summary))[::-1]
    vals = [100 * r["used"] for r in summary]
    ax.barh(y, [100] * len(summary), color="#e5e7eb", height=0.7)
    ax.barh(y, vals, color=[SHADE[r["quantile"]] for r in summary], height=0.7)
    for yy, v, r in zip(y, vals, summary):
        ax.text(v + 1, yy, f"{v:.0f}%   ({r['m_star']} tapes × {r['kept_cells']} of {r['n']:,} cells)", va="center", fontsize=12)
    ax.set_yticks(y, [f"{LABEL[r['arm']].split(' (')[0]}, {r['n']:,} cells" for r in summary])
    ax.set_xlim(0, 100)
    ax.set_xlabel("share of the sequenced tape reads SciPhy could use (%)")
    ax.set_title("Most of what was sequenced is discarded before SciPhy sees it", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "sciphy_filter_b_used.png", dpi=200)
    plt.close(fig)
    (RES / "sciphy_filter_exact_summary.json").write_text(json.dumps(dict(check=dict(clones=chk["clones"],
                                                                                     mismatches=chk["mismatches"]),
                                                                          clones=summary,
                                                                          subclone_excluded_brackets_at_one_third=sub_brackets),
                                                                     indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    plot() if sys.argv[1] == "--plot" else task(int(sys.argv[1]))
