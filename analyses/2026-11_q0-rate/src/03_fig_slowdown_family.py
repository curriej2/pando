"""Teaching figure Q0-T2: what S2 = 0.48 and S3 = 0.27 mean, drawn on Park's axes (Justin's request).

Our hard-wall model runs at speed r0 (write attempts per tape per day) over days 0-10 and at S x r0
afterwards, for a family of slowdown factors S.  r0 is chosen so every curve passes through Park's curve at
day 10 (mu(10) = mu_P(10)).  Each curve is drawn on Park's scale: average filled sites per EDITED tape,
Ebar(mu(t)).  The factor that makes our curve land on Park's at day 45 is S3^P; at day 24, S2^P.
Single-rate reading only (no per-tape estimates drawn).  No data read; numbers from results/step0.json.

Usage: python 03_fig_slowdown_family.py   (writes ../figures/q0_t2_slowdown_family.png)
"""
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import poisson

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "q0_t2_slowdown_family.png")
S0 = json.load(open(os.path.join(HERE, "..", "results", "step0.json")))
N = 6
A, TAU = 4.9553, 10.7089
INK, MUTED, FAINT, SURF, PARK = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb", "#eb6834"
BG = "#8fb3de"                                                # background members of the family (one tone)
RAMP = {1.0: BG, 0.75: BG, 0.1: BG}
HILITE = {"S2": "#2a78d6", "S3": "#104281"}


def Ebar(mu):
    if mu <= 0:
        return 1.0
    en = sum(poisson.sf(j - 1, mu) for j in range(1, N + 1))
    return en / (1 - math.exp(-mu))


def mu_path(t, r0, S):
    return np.where(t <= 10, r0 * t, r0 * 10 + S * r0 * (t - 10))


def main():
    s2, s3 = S0["park_implied_S"]["S2"], S0["park_implied_S"]["S3"]
    r0 = S0["park_mu_P"]["10"] / 10
    t = np.linspace(0.05, 45, 600)

    fig = plt.figure(figsize=(17, 7.4), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.015, 0.96, "What S₂ = 0.48 and S₃ = 0.27 mean", fontsize=15, weight="bold",
             color=INK, va="top")
    fig.text(0.015, 0.915, "Our hard-wall model writes at one speed until day 10, then at S × that speed. "
             "S is the slowdown factor (1 = no slowdown). Every curve starts on the manuscript's curve at day 10.",
             fontsize=9.5, color=MUTED, va="top")

    family = [(1.0, RAMP[1.0], "S = 1  (no slowdown)", 1.6), (0.75, RAMP[0.75], "S = 0.75", 1.6),
              (s2, HILITE["S2"], f"S = {s2:.2f}: lands on the manuscript's curve at day 24  (= S₂)", 2.6),
              (s3, HILITE["S3"], f"S = {s3:.2f}: lands on the manuscript's curve at day 45  (= S₃)", 2.6),
              (0.1, RAMP[0.1], "S = 0.10", 1.6)]

    # ---- a: speed schedules ----
    ax = fig.add_axes([0.05, 0.12, 0.3, 0.66])
    for S, col, lab, lw in family:
        ax.plot([0, 10, 10, 45], [r0, r0, S * r0, S * r0], color=col, lw=lw)
        ax.text(45.6, S * r0, f"S = {S:.2f}", fontsize=7.8, va="center",
                color=col if lw > 2 else MUTED, weight="bold" if lw > 2 else "normal")
    ax.annotate("", xy=(27, s3 * r0), xytext=(27, r0),
                arrowprops=dict(arrowstyle="->", color=INK, lw=1))
    ax.text(27.6, (r0 + s3 * r0) / 2, f"× {s3:.2f}", fontsize=9, color=INK)
    ax.set_xlim(0, 45)
    ax.set_ylim(0, 0.34)
    ax.set_xlabel("day", fontsize=9)
    ax.set_ylabel("write speed (attempts per tape per day)", fontsize=9)
    ax.set_xticks([0, 10, 24, 45])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    fig.text(0.05, 0.82, "a   The speed schedules (inputs)", fontsize=11, weight="bold", color=INK)
    ax.text(1, 0.305, f"days 0–10: {r0:.3f} for every curve", fontsize=7.8, color=INK)

    # ---- b: resulting curves on Park's axes ----
    axb = fig.add_axes([0.45, 0.12, 0.52, 0.66])
    for S, col, lab, lw in family:
        axb.plot(t, [Ebar(m) for m in mu_path(t, r0, S)], color=col, lw=lw, label=lab,
                 zorder=4 if lw > 2 else 2)
    tp = np.linspace(2.5, 45, 400)
    axb.plot(tp, A * (1 - np.exp(-tp / TAU)), color=PARK, lw=2.8, ls="--", label="manuscript's fitted curve",
             zorder=5)
    for d in (10, 24, 45):
        e = A * (1 - math.exp(-d / TAU))
        axb.plot(d, e, "o", ms=9, mfc="none", mec=PARK, mew=2, zorder=6)
    axb.plot([], [], "o", ms=9, mfc="none", mec=PARK, mew=2, label="manuscript's curve at days 10, 24, 45")
    axb.axhline(N, color=FAINT, lw=1)
    axb.text(30, N + 0.06, "6 sites: the wall", fontsize=7.6, color=MUTED)
    axb.axvline(10, color=FAINT, lw=0.9)
    axb.set_xlim(0, 47)
    axb.set_ylim(0.8, 6.3)
    axb.set_xticks([0, 10, 24, 45])
    axb.set_xlabel("day", fontsize=9)
    axb.set_ylabel("average filled sites per edited tape", fontsize=9)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.tick_params(labelsize=8)
    axb.legend(fontsize=7.6, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.96))
    fig.text(0.45, 0.82, "b   The curves they produce, on the manuscript's axes", fontsize=11, weight="bold",
             color=INK)

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
