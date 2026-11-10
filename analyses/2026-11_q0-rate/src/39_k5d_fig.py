"""Q0 K5d figure (specified in the approved proposal, 2026-11-10).  Reads results/k5d_<arm>.json (src/38; aggregates only).
One panel per arm: x = psi_large threshold c (0.05..0.95), y = pairs with psi_large >= c (log).
  observed scored pairs (blue, solid); F(c) uniform null (grey line = mean of 20 draws, band = min-max over draws);
  F_U(c) U-weighted null (orange, dashed); budget line y = 1 pair; vertical line at c_apply; K4 copy forks as red ticks.
Arms without a result file are skipped.  Writes figures/q0_k5d_nullcut.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_k5d_nullcut.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BLUE, ORANGE, GREY, RED = "#2a78d6", "#d9822b", "#a9a8a0", "#b3261e"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
FLOOR = 0.03          # log-axis floor; the null's resolution is 1 pair / 20 draws = 0.05


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.tick_params(labelsize=8, colors=MUTED)


def main():
    arms = [(a, d) for a, d in ARMS if os.path.exists(os.path.join(RES, f"k5d_{a}.json"))]
    js = {a: json.load(open(os.path.join(RES, f"k5d_{a}.json"))) for a, _ in arms}
    n = len(arms)
    fig, axs = plt.subplots(1, n, figsize=(4.4 * n, 6.2), dpi=200, squeeze=False)
    axs = axs[0]
    fig.patch.set_facecolor(SURF)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.62, bottom=0.11, wspace=0.28)
    fig.text(0.06, 0.965, "K5d: where does the contamination null run out?  The ψ_large cut that allows ≤ 1 false copy call per arm",
             fontsize=12, weight="bold", color=INK)
    fig.text(0.06, 0.785,
             "ψ_large = cells carrying both sibling branches ÷ cells carrying the larger branch (cells with ≥ 10 tape UMIs). Each curve counts scored "
             "pairs with ψ_large ≥ c.\nNull = every second molecule moved to a random cell of its capture on that tape (20 draws): grey = recipient drawn "
             "uniformly (line = mean, band = range over draws),\norange dashed = recipient drawn in proportion to its tape UMIs. A null count is the "
             "number of contamination-only pairs expected above c.\nc* = smallest c where the null expects ≤ 1 pair (dotted line); the applied cut is the "
             "larger of the two nulls' c* (vertical line). Red ticks = K4 copy forks (positive control).",
             fontsize=8.3, color=MUTED, linespacing=1.45)
    for ax, (a, day) in zip(axs, arms):
        d = js[a]
        style(ax)
        ax.set_title(" ", pad=0)
        g = np.array(d["grid"])
        obs = np.array(d["observed_ge"], float)
        Fu, FU = np.array(d["F_uniform"]), np.array(d["F_U"])
        lo, hi = np.array(d["F_uniform_min"], float), np.array(d["F_uniform_max"], float)
        cl = lambda v: np.maximum(v, FLOOR)
        ax.fill_between(g, cl(lo), cl(hi), color=GREY, alpha=0.25, lw=0, step=None)
        nz = lambda v: np.where(v > 0, v, np.nan)                     # a null at 0 ends its line (log axis)
        ax.plot(g, nz(Fu), color=GREY, lw=2, label="null, uniform recipient")
        ax.plot(g, nz(FU), color=ORANGE, lw=2, ls=(0, (4, 2)), label="null, recipient ∝ tape UMIs")
        ax.plot(g, cl(obs), color=BLUE, lw=2, label="observed")
        ax.axhline(1.0, color=MUTED, lw=0.8, ls=":")
        ax.text(0.955, 1.08, "1 pair", fontsize=7, color=MUTED, ha="right", va="bottom")
        ca = d["c_apply"]
        if ca is not None:
            ax.axvline(ca, color=INK, lw=1.0)
            i = int(np.argmin(np.abs(g - ca)))
            ax.annotate(f"{int(obs[i]):,} called", (ca, obs[i]), xytext=(8, 6), textcoords="offset points",
                        fontsize=8, color=INK)
        for t in d["K4_psi_large"]:
            ax.plot([t, t], [FLOOR, FLOOR * 1.6], color=RED, lw=0.9)
        ax.set_yscale("log")
        ax.set_xlim(0, 1)
        ax.set_ylim(FLOOR, max(obs.max(), Fu.max(), FU.max()) * 2.5)
        ax.set_xlabel("ψ_large threshold c", fontsize=8.5, color=INK)
        if ax is axs[0]:
            ax.set_ylabel("pairs with ψ_large ≥ c (log)", fontsize=8.5, color=INK)
            ax.legend(fontsize=7.5, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.06))
        ax.text(0.0, 1.20, f"{a} · day {day}", transform=ax.transAxes, fontsize=10.5, weight="bold", color=INK)
        k4ok = f"{d['K4_ge_c_apply']}/{d['K4_forks']}"
        ax.text(0.0, 1.015,
                f"c* uniform {d['c_star']} · c* UMI-weighted {d['c_star_U']} → cut {ca}\n"
                f"called {d['observed_called']:,} of {d['observed_scored']:,} scored ({d['observed_called_pct']:.0f}%) · "
                f"K4 forks above cut {k4ok}\nby eye (ψ_large ≥ 0.5) it was {d['observed_ge_0.5']:,}",
                transform=ax.transAxes, fontsize=7.4, color=INK, va="bottom", linespacing=1.35)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
