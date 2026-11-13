"""Q0 K6 figures (approved with the K6 proposal, 2026-11-12).  Reads results/k6_<arm>.json (aggregates only).
(a) figures/q0_k6a_score_hist.png: per arm, histogram of the pair score s = max(p_{B|A}, p_{A|B}) over tested pairs
    (stronger direction reaches the count floor w_min), tie rule 'half', w_min = 2; tau grid as dashed lines; K4 high-band
    forks as ticks.
(b) figures/q0_k6b_grid.png: per arm (columns), each metric (rows) vs tau; colour = tie rule, line style = w_min.
  /data1/choij10/justin/envs/pando/bin/python analyses/2026-11_q0-rate/src/44_k6_figs.py [arms...]
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = sys.argv[1:] or ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
TIE_COL = {"gt": "#2a6fdb", "half": "#e07b39", "ge": "#3a9d5d"}
TIE_LAB = {"gt": "ties count 0 (>)", "half": "ties count ½", "ge": "ties count 1 (≥)"}
WLS = {2: "-", 3: "--"}
TAUS = [0.05, 0.10, 0.15, 0.20]

data = {a: json.load(open(os.path.join(RES, f"k6_{a}.json"))) for a in ARMS if os.path.exists(os.path.join(RES, f"k6_{a}.json"))}
arms = list(data)

# (a) score histogram
fig, axes = plt.subplots(1, len(arms), figsize=(4.2 * len(arms), 3.6), squeeze=False)
for ax, a in zip(axes[0], arms):
    D = data[a]; sh = D["s_hist"]["half|2"]; b = np.array(D["s_bins"])
    ax.bar(b[:-1], sh["all"], width=np.diff(b), align="edge", color="#9aa4b1", edgecolor="white", linewidth=0.5)
    ax.set_yscale("log")
    for t in TAUS:
        ax.axvline(t, color="#444", ls=":", lw=1)
    k4 = [x for x in sh["K4"] if x is not None]
    ymax = max(sh["all"]) if max(sh["all"]) else 1
    ax.plot(k4, [ymax * 1.6] * len(k4), "|", color="#c0392b", ms=12, mew=1.5, label=f"K4 copy forks (n={len(k4)})")
    ax.set_title(f"{a}: {sh['n']:,} tested pairs", fontsize=10)
    ax.set_xlabel("pair score s")
    ax.set_xlim(0, 1)
    ax.set_ylim(top=ymax * 4)
    ax.legend(fontsize=8, loc="upper left", frameon=False, bbox_to_anchor=(0.0, 0.92))
axes[0][0].set_ylabel("sibling pairs (log)")
fig.suptitle("K6 pair score s = max(p_B|A, p_A|B): the share of one symbol's cells where the other is at least as strong (ties count ½), "
             "over pairs passing the count floor w_min = 2.\nDotted lines = τ grid (a pair conflicts when s > τ). Red ticks = K4 copy forks.",
             fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.9))
fig.savefig(os.path.join(FIG, "q0_k6a_score_hist.png"), dpi=150)
plt.close(fig)

# (b) grid metrics
METRICS = [("K4 caught / reached", lambda r: r["K4_caught"] / max(r["K4_reached"], 1), "share (1 = admissible)"),
           ("conflicts (reached nodes)", lambda r: r["conflicts_reached"], "pairs"),
           ("Jaccard to τ − 0.05", lambda r: r["jaccard_lower"], "overlap (1 = same set)"),
           ("entries changed", lambda r: r["changed_pct_all"], "% of entries"),
           ("missing added", lambda r: r["missing_added_pct_all"], "% of entries (0 = none)"),
           ("suspect conflicts (reached)", lambda r: r["suspect_conflicts_reached"], "pairs"),
           ("blind-spot candidates", lambda r: r["blind_spot"]["candidates_pct_entries"], "% of entries"),
           ("candidates' foreign-match excess", lambda r: r["blind_spot"]["foreign_excess_pts_depth_matched"],
            "pts vs depth-matched (0 = none)")]
fig, axes = plt.subplots(len(METRICS), len(arms), figsize=(3.6 * len(arms), 2.1 * len(METRICS)), squeeze=False, sharex=True)
for j, a in enumerate(arms):
    S = data[a]["settings"]
    for i, (name, f, unit) in enumerate(METRICS):
        ax = axes[i][j]
        for tie in TIE_COL:
            for w in WLS:
                rows = sorted([r for r in S if r["tie"] == tie and r["w_min"] == w], key=lambda r: r["tau"])
                xs = [r["tau"] for r in rows]; ys = [f(r) for r in rows]
                xs, ys = zip(*[(x, y) for x, y in zip(xs, ys) if y is not None]) if any(y is not None for y in ys) else ([], [])
                ax.plot(xs, ys, color=TIE_COL[tie], ls=WLS[w], marker="o", ms=3, lw=1.3,
                        label=f"{TIE_LAB[tie]}, w_min={w}" if (i == 0 and j == 0) else None)
        if i == 0:
            ax.set_title(a, fontsize=10)
        if j == 0:
            ax.set_ylabel(f"{name}\n[{unit}]", fontsize=8)
        ax.tick_params(labelsize=7)
        if i == 0:
            ax.set_ylim(0, 1.05)
        elif i == 2:
            ax.set_ylim(0.8, 1.0)
        elif i == len(METRICS) - 1:
            ax.axhline(0, color="#444", lw=0.8)
            lo, hi = ax.get_ylim(); ax.set_ylim(min(lo, -1), max(hi, 1))
        else:
            ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25)
for ax in axes[-1]:
    ax.set_xlabel("τ")
    ax.set_xticks(TAUS)
fig.legend(loc="upper center", ncol=6, fontsize=8, frameon=False)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(os.path.join(FIG, "q0_k6b_grid.png"), dpi=150)
plt.close(fig)
print("wrote q0_k6a_score_hist.png, q0_k6b_grid.png for", arms)
