#!/usr/bin/env python3
r"""
86_sciphy_filter.py -- how much of Park's data survives SciPhy's missing-data rule (talk figure; approved by Justin 2026-10-24).

SciPhy's rule (validation, Seidel, Zwaans et al.): keep "the largest complete set of tapes without missing data that includes
at least a third of all cells". Applied per clone (one tree per clone), clones of >= 20 cells, all five arms.

DATA  cached results/dropout_matrix_{arm}.npz (cell x 166 tapes; `recovered` = at least one of the tape's 6 sites read, i.e.
      term != ABSENT -- Park's pipeline codes an unedited tape as all-None, so it is NOT recovered and SciPhy would see it
      as missing too; 0.3-0.5% of recovered reads have depth 0 because their first site is a sub-threshold symbol (term
      JUNK) -- they were read, and count as read here), Park's cell filter (>= 100 recovered tapes for Initial/Subclone,
      >= 20 for the mice).
  R_cz      1 if tape z was read in cell c
  S(T)      cells complete on every tape of the set T
  f_C(m)    max over |T| = m of |S(T)| / n_C -- share of the clone's cells that survive if m tapes are kept (1 = no loss)
  m*_C      largest m with f_C(m) >= 1/3  (SciPhy's operating point)
  u_C       m* |S(T*)| / (reads in the clone) -- share of the reads actually obtained that SciPhy would use (1 = all)
f is computed GREEDILY (add the tape that keeps most cells) -- a lower bound on the exact curve (exact = maximum biclique).
CHECK  exact enumeration over all cell subsets on clones of 12-22 cells (up to 10 per arm); abandon rule: greedy keeps > 10%
       fewer cells than exact at the exact operating point (median over the check clones).
Writes figures/talk/sciphy_filter_{a_curves,b_used}.png, results/sciphy_filter_summary.json (aggregates only, no barcodes).
"""
from __future__ import annotations

import json
import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
OUT = HERE.parent / "figures" / "talk"
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
LABEL = {"Initial": "Initial\n(day 10, in vitro)", "Subclone": "Subclone\n(day 24, in vitro)",
         "Mouse1": "Mouse 1\n(day 45)", "Mouse2": "Mouse 2\n(day 45)", "Mouse3": "Mouse 3\n(day 45)"}
THR = {"Initial": 100, "Subclone": 100, "Mouse1": 20, "Mouse2": 20, "Mouse3": 20}
MINCL = 20
K = 166
COL = "#1f4e8c"
plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})


def greedy_curve(R):
    """cells[m-1] = cells complete on the greedy best m tapes, m = 1..K."""
    n, k = R.shape
    alive = np.ones(n, bool)
    used = np.zeros(k, bool)
    cells = np.zeros(k, int)
    for m in range(k):
        score = (R & alive[:, None]).sum(0)
        score[used] = -1
        z = int(np.argmax(score))
        used[z] = True
        alive &= R[:, z]
        cells[m] = alive.sum()
    return cells


def exact_curve(R):
    """Exact: for every subset of cells, the tapes common to all of them; best[m-1] = max cells with >= m common tapes."""
    n, k = R.shape
    pad = np.zeros((n, 192), bool)
    pad[:, :k] = R
    words = np.packbits(pad, axis=1, bitorder="little").view(np.uint64)            # n x 3
    common = np.empty((1 << n, 3), np.uint64)
    common[0] = np.packbits(np.r_[np.ones(k, bool), np.zeros(192 - k, bool)], bitorder="little").view(np.uint64)
    for i in range(n):
        common[1 << i:1 << (i + 1)] = common[:1 << i] & words[i]
    m = np.bitwise_count(common).sum(1).astype(int)
    size = np.bitwise_count(np.arange(1 << n, dtype=np.uint64)).astype(int)
    best_at = np.zeros(k + 1, int)
    np.maximum.at(best_at, m, size)
    return np.maximum.accumulate(best_at[::-1])[::-1][1:]                           # best with >= m common, m = 1..K


def operating_point(cells, n):
    ok = np.flatnonzero(cells >= np.ceil(n / 3))
    return (int(ok[-1]) + 1, int(cells[ok[-1]])) if len(ok) else (0, n)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(24102026)
    summary, curves, check = {}, {}, []
    for arm in ARMS:
        z = np.load(RES / f"dropout_matrix_{arm}.npz")
        Y, clone, depth = z["recovered"], z["clone"], z["depth"]
        assert np.all(z["term"][Y & (depth == 0)] == 2), "recovered depth-0 reads should all be JUNK at site 1"
        junk0 = float((Y & (depth == 0)).sum() / Y.sum())
        sel = (Y.sum(1) >= THR[arm]) & (clone >= 0)
        Y, clone = Y[sel], clone[sel]
        ids, cnt = np.unique(clone, return_counts=True)
        rows = []
        for cid in ids[cnt >= MINCL]:
            R = Y[clone == cid]
            n = len(R)
            cells = greedy_curve(R)
            ms, keep = operating_point(cells, n)
            rows.append(dict(n=n, reads=int(R.sum()), m_star=ms, kept_cells=keep, used=ms * keep / R.sum(),
                             complete_all=int(R.all(1).sum()), curve=cells / n))
        for cid in rng.permutation(ids[(cnt >= 12) & (cnt <= 22)])[:10]:
            R = Y[clone == cid]
            n = len(R)
            g, e = greedy_curve(R), exact_curve(R)
            me, ke = operating_point(e, n)
            mg, kg = operating_point(g, n)
            check.append(dict(arm=arm, n=n, m_star_exact=me, m_star_greedy=mg,
                              cells_exact_at_me=int(e[me - 1]) if me else n, cells_greedy_at_me=int(g[me - 1]) if me else n,
                              max_cell_gap_any_m=int(np.max(e - g))))
        N = np.array([r["n"] for r in rows])
        curves[arm] = np.array([r["curve"] for r in rows])
        summary[arm] = dict(clones=len(rows), cells=int(N.sum()), clone_size_median=float(np.median(N)),
                            m_star_median=float(np.median([r["m_star"] for r in rows])),
                            m_star_range=[int(min(r["m_star"] for r in rows)), int(max(r["m_star"] for r in rows))],
                            used_median=float(np.median([r["used"] for r in rows])),
                            used_pooled=float(sum(r["m_star"] * r["kept_cells"] for r in rows) / sum(r["reads"] for r in rows)),
                            cells_kept_pooled=float(sum(r["kept_cells"] for r in rows) / N.sum()),
                            complete_all_166_pooled=float(sum(r["complete_all"] for r in rows) / N.sum()),
                            read_share_of_matrix=float(sum(r["reads"] for r in rows) / (N.sum() * K)),
                            recovered_with_depth0_junk_share=junk0)
        print(arm, json.dumps(summary[arm]))
    gaps = [(c["cells_exact_at_me"] - c["cells_greedy_at_me"]) / max(c["cells_exact_at_me"], 1) for c in check]
    chk = dict(clones=len(check), median_rel_cell_shortfall=float(np.median(gaps)), max_rel_cell_shortfall=float(np.max(gaps)),
               m_star_equal=int(sum(c["m_star_exact"] == c["m_star_greedy"] for c in check)),
               m_star_max_shortfall=int(max(c["m_star_exact"] - c["m_star_greedy"] for c in check)), rows=check)
    print("CHECK", json.dumps({k: v for k, v in chk.items() if k != "rows"}))
    if chk["median_rel_cell_shortfall"] > 0.10:
        raise SystemExit("ABANDON: greedy keeps > 10% fewer cells than exact (median over the check clones)")

    # ================= (a) the trade-off curves =================
    m = np.arange(1, K + 1)
    fig, axes = plt.subplots(1, len(ARMS), figsize=(21, 6.4), sharey=True)
    for ax, arm in zip(axes, ARMS):
        C = curves[arm]
        for c in C:
            ax.plot(m, c, color="#9ca3af", lw=0.6, alpha=0.35)
        med = np.median(C, 0)
        ax.plot(m, med, color=COL, lw=3)
        ax.axhline(1 / 3, color="black", ls="--", lw=1.4)
        s = summary[arm]
        ms = s["m_star_median"]
        ax.plot(ms, 1 / 3, "o", ms=11, color="#b91c1c", zorder=5)
        ax.text(0.97, 0.97, f"{s['clones']} clones\nSciPhy keeps ~{ms:.0f} of 166 tapes\nand uses {100 * s['used_pooled']:.0f}% "
                f"of the reads", transform=ax.transAxes, ha="right", va="top", fontsize=13)
        ax.set_xlim(0, K)
        ax.set_ylim(0, 1.02)
        ax.set_title(LABEL[arm], loc="left")
        ax.set_xlabel("tapes kept (of 166)")
    axes[0].set_ylabel("share of the clone's cells\nwith every kept tape read")
    axes[-1].text(K, 1 / 3 + 0.02, "SciPhy's rule:\nkeep ≥ 1/3 of cells", ha="right", va="bottom", fontsize=12)
    fig.suptitle("Requiring complete data: every extra tape kept costs cells   (grey = one clone, blue = median clone)",
                 x=0.01, ha="left", fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT / "sciphy_filter_a_curves.png", dpi=200)
    plt.close(fig)

    # ================= (b) share of the reads SciPhy could use =================
    fig, ax = plt.subplots(figsize=(11, 6.2))
    vals = [100 * summary[a]["used_pooled"] for a in ARMS]
    y = np.arange(len(ARMS))[::-1]
    ax.barh(y, [100] * len(ARMS), color="#e5e7eb", height=0.6)
    ax.barh(y, vals, color=COL, height=0.6)
    for yy, v in zip(y, vals):
        ax.text(v + 1, yy, f"{v:.0f}%", va="center", fontsize=15, fontweight="bold")
    ax.set_yticks(y, [LABEL[a].replace("\n", " ") for a in ARMS])
    ax.set_xlim(0, 100)
    ax.set_xlabel("share of the sequenced tape reads SciPhy could use (%)")
    ax.set_title("Most of what was sequenced is discarded before SciPhy sees it", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "sciphy_filter_b_used.png", dpi=200)
    plt.close(fig)

    (RES / "sciphy_filter_summary.json").write_text(json.dumps(dict(rule="largest complete tape set with >= 1/3 of the "
                                                                    "clone's cells (greedy lower bound)", mincl=MINCL,
                                                                    arms=summary, check=chk), indent=1))


if __name__ == "__main__":
    main()
