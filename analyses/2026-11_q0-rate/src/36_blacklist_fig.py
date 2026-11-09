"""Q0 K5a' figure (approved 2026-11-09).  Reads results/k5a_<arm>.json (src/35; aggregates and per-pair numbers, no barcodes).
Row a: psi_large vs psi_small per scored sibling pair, observed (colour = level), K4 high-band forks ringed.
Row b: the same for the shuffled reference (non-top molecules permuted within capture x tape).
Row c: psi_large histograms, observed vs shuffled (share of scored pairs), K4 forks as ticks.
Row d: psi_large vs Q of the smaller branch (observed), log Q.
Writes figures/q0_k5a_cooccurrence.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_k5a_cooccurrence.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BLUE, ORANGE, GREY, RED = "#2a78d6", "#d9822b", "#a9a8a0", "#b3261e"
LEVC = {1: BLUE, 2: ORANGE}
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
PB = np.linspace(0, 1, 21)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.tick_params(labelsize=7.5, colors=MUTED)


def arr(v):
    return np.array([np.nan if x is None else x for x in v], float)


def main():
    js = {a: json.load(open(os.path.join(RES, f"k5a_{a}.json"))) for a, _ in ARMS}
    fig, axs = plt.subplots(4, 5, figsize=(18, 16), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.905, bottom=0.045, hspace=0.70, wspace=0.28)
    fig.text(0.05, 0.968, "K5a′: do sibling branches co-occur like copies, or like contamination?", fontsize=12.5,
             weight="bold", color=INK)
    fig.text(0.05, 0.950, "Sibling branches = two edit histories in one clone that agree up to a site and differ there. Over "
             "cells with ≥ 10 UMIs on the tape: ψ_small = cells with both ÷ the smaller branch's cells;\nψ_large = cells with "
             "both ÷ the larger branch's cells. Scored: smaller branch ≥ 5 such cells and ≥ 3 cells with both. Doublets removed (f′ ≥ 0.3).",
             fontsize=8.5, color=MUTED)
    heads = [(0.935, "a  Observed sibling pairs (blue: split at site 1, orange: site 2, grey: site ≥ 3); red rings = K4 copy forks"),
             (0.710, "b  Shuffled reference: second molecules permuted among cells of the same capture × tape (contamination-like)"),
             (0.484, "c  ψ_large: observed vs shuffled (share of scored pairs); red ticks = K4 copy forks"),
             (0.258, "d  ψ_large vs Q (share of OTHER clones' cells carrying the smaller branch)")]
    for y, t in heads:
        fig.text(0.05, y, t, fontsize=10, weight="bold", color=INK)
    for j, (a, day) in enumerate(ARMS):
        d = js[a]
        pp = d["per_pair"]
        ps, pl, k, q, isk = arr(pp["psi"]), arr(pp["psi_large"]), np.array(pp["k"]), arr(pp["Q"]), np.array(pp["isK4"], bool)
        col = [LEVC.get(int(x), GREY) for x in k]
        sp = d.get("shuffled_per_pair", {})
        sps, spl = arr(sp.get("psi", [])), arr(sp.get("psi_large", []))
        # a
        ax = axs[0, j]; style(ax)
        ax.scatter(ps, pl, s=9, c=col, alpha=0.55, lw=0)
        ax.scatter(ps[isk], pl[isk], s=26, facecolor="none", edgecolor=RED, lw=0.9)
        ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        ax.text(0.0, 1.03, f"{d['scored']:,} scored pairs   K4 forks scored at ψ_small ≥ 0.3: {d['K4_recovered_psi_ge_0.3']}/{d['K4_high_forks']}",
                transform=ax.transAxes, fontsize=6.8, color=INK, va="bottom")
        ax.text(1.0, 1.10, f"{a} · d{day}", transform=ax.transAxes, ha="right", va="bottom", fontsize=9.5, weight="bold", color=INK)
        ax.set_xlabel("ψ_small", fontsize=8)
        if j == 0:
            ax.set_ylabel("ψ_large", fontsize=8.5)
        # b
        ax = axs[1, j]; style(ax)
        ax.scatter(sps, spl, s=9, color=GREY, alpha=0.55, lw=0)
        ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
        smx = d.get("shuffled_max_psi_large")
        ax.text(0.0, 1.03, f"{d['shuffled_scored']:,} scored pairs; max ψ_large {smx if smx is None else round(smx, 2)}",
                transform=ax.transAxes, fontsize=6.8, color=INK, va="bottom")
        ax.set_xlabel("ψ_small", fontsize=8)
        if j == 0:
            ax.set_ylabel("ψ_large", fontsize=8.5)
        # c
        ax = axs[2, j]; style(ax)
        for v, c_, lab in ((pl, BLUE, "observed"), (spl, GREY, "shuffled")):
            v = v[np.isfinite(v)]
            if len(v):
                h = np.histogram(v, bins=PB)[0] / len(v) * 100
                ax.step(PB, np.r_[h, h[-1]], where="post", color=c_, lw=1.5, label=lab)
        for t in pl[isk]:
            ax.plot([t, t], [0, 1.5], color=RED, lw=0.9)
        ax.set_xlim(0, 1)
        b = d["scored_bands_large"]
        ax.text(0.98, 0.97, f"observed ψ_large ≥ 0.5: {b['[.5,1]']}\n0.2–0.5: {b['[.2,.5)']}   < 0.2: {b['[0,.05)'] + b['[.05,.2)']}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK)
        ax.set_xlabel("ψ_large", fontsize=8)
        if j == 0:
            ax.set_ylabel("% of scored pairs", fontsize=8.5); ax.legend(fontsize=7, frameon=False, loc="center right")
        # d
        ax = axs[3, j]; style(ax)
        qq = np.where(np.isfinite(q), np.maximum(q, 1e-4), np.nan)
        ax.scatter(qq, pl, s=9, c=col, alpha=0.55, lw=0)
        ax.scatter(qq[isk], pl[isk], s=26, facecolor="none", edgecolor=RED, lw=0.9)
        ax.set_xscale("log"); ax.set_xlim(8e-5, 1.2); ax.set_ylim(-0.02, 1.02)
        ax.axvline(0.05, color=FAINT, lw=0.8, ls="--")
        ax.set_xlabel("Q of the smaller branch (log; 1e-4 = none seen)", fontsize=8)
        if j == 0:
            ax.set_ylabel("ψ_large", fontsize=8.5)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
