"""Teaching figure Q0-T1: two ways a tape can saturate (Justin's request, 2026-11-03).

Our model (hard wall): one editable site at a time; the next write arrives at rate lambda whatever the
tape's depth, until all N = 6 sites are full.  Park's curve, read as a mechanism (room left): the next
write arrives at rate (slots left)/tau, with A ~ 5 slots.  Both start at the same speed, 5/tau per day.

Panel a: the per-tape write rate against filled sites.  Panel b: simulated single tapes over 45 days.
Panel c: the average curves on the per-edited-tape scale Park uses: Park's published E_P(t) against our
model run at the same constant starting rate.  This shows the shapes; it does NOT compute the
time-varying rate our model would need to reproduce Park's curve (that is Step 0, gated).

Usage: python 01_fig_two_saturation_models.py   (writes ../figures/q0_t1_two_saturation_models.png)
"""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import poisson

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "q0_t1_two_saturation_models.png")

A, TAU = 4.9553, 10.7089          # Park's published clock (sites/tape, days)
SLOTS = 5                          # integer stand-in for A when simulating single tapes
N = 6                              # sites per tape (our wall)
LAM = SLOTS / TAU                  # matched starting speed, writes per tape per day
T_END = 45.0
OURS, PARK, INK, MUTED, FAINT, SURF = "#2a78d6", "#eb6834", "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"


def simulate(rate_of_depth, max_depth, rng):
    """One tape: Gillespie steps with a depth-dependent write rate. Returns jump times."""
    t, d, times = 0.0, 0, []
    while d < max_depth:
        r = rate_of_depth(d)
        if r <= 0:
            break
        t += rng.exponential(1 / r)
        if t > T_END:
            break
        times.append(t)
        d += 1
    return times


def staircase(ax, times, color, alpha=0.9, lw=1.4):
    xs, ys = [0.0], [0]
    for k, t in enumerate(times, 1):
        xs += [t, t]
        ys += [k - 1, k]
    xs.append(T_END)
    ys.append(len(times))
    ax.plot(xs, ys, color=color, lw=lw, alpha=alpha)


def ebar(mu):
    en = sum(poisson.sf(j - 1, mu) for j in range(1, N + 1))
    return en / (1 - math.exp(-mu))


def main():
    rng = np.random.default_rng(20261103)
    fig = plt.figure(figsize=(17, 6.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.015, 0.955, "Two ways a tape can saturate", fontsize=15, weight="bold", color=INK, va="top")
    fig.text(0.015, 0.905, "Both models start at the same speed (5/τ ≈ 0.47 writes per tape per day). "
             "They differ only in how the speed depends on how full the tape already is.", fontsize=9.5,
             color=MUTED, va="top")

    # ---- a: write rate vs filled sites ----
    ax = fig.add_axes([0.045, 0.13, 0.27, 0.62])
    d = np.arange(0, 7)
    ours = [LAM if k < N else 0 for k in d]
    park = [max(SLOTS - k, 0) / TAU for k in d]
    ax.step(d, ours, where="post", color=OURS, lw=2.4, label="ours: hard wall at 6")
    ax.plot(d, park, "o-", color=PARK, lw=2.2, ms=5, label="Park's curve as a mechanism: room left")
    ax.set_xlabel("sites already filled on this tape", fontsize=9)
    ax.set_ylabel("speed of the next write (writes per tape per day)", fontsize=9)
    ax.set_xticks(range(7))
    ax.set_ylim(0, 0.55)
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    ax.text(0.2, 0.06, "ours: one editable site at a time,\nso a half-full tape writes as fast as an empty "
            "one", fontsize=7.6, color=OURS)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    fig.text(0.045, 0.8, "a   How fast the next write comes", fontsize=11, weight="bold", color=INK)

    # ---- b: single tapes ----
    axb = fig.add_axes([0.375, 0.13, 0.27, 0.62])
    for _ in range(3):
        staircase(axb, simulate(lambda k: LAM, N, rng), OURS, alpha=0.9, lw=1.8)
    for _ in range(3):
        staircase(axb, simulate(lambda k: (SLOTS - k) / TAU, SLOTS, rng), PARK, alpha=0.9, lw=1.8)
    axb.axhline(N, color=FAINT, lw=1)
    axb.set_xlim(0, T_END)
    axb.set_ylim(0, 6.4)
    axb.set_xlabel("day", fontsize=9)
    axb.set_ylabel("filled sites on one tape", fontsize=9)
    axb.text(0.6, 6.08, "6 sites: our wall", fontsize=7.6, color=MUTED)
    axb.text(25, 1.2, "blue: steady steps, then a hard stop at 6\norange: each step slower than the last\n(5 slots, the integer nearest A = 4.96)",
             fontsize=7.8, color=INK)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.tick_params(labelsize=8)
    fig.text(0.375, 0.8, "b   Three simulated tapes under each model", fontsize=11, weight="bold", color=INK)

    # ---- c: average curves on the per-edited-tape scale ----
    axc = fig.add_axes([0.705, 0.13, 0.27, 0.62])
    t = np.linspace(0.3, T_END, 300)
    axc.plot(t, [ebar(LAM * x) for x in t], color=OURS, lw=2.4,
             label="ours at a CONSTANT speed (no slowdown)")
    axc.plot(t, A * (1 - np.exp(-t / TAU)), color=PARK, lw=2.4, label="Park's fitted curve E_P(t)")
    axc.axvspan(0, 10, color="#ecebe5", zorder=0)
    axc.axhline(1, color=FAINT, lw=0.8, ls=":")
    axc.annotate("Park's curve is below 1 before day 2.4:\nimpossible for an EDITED tape (\u22651 site)",
                 xy=(1.2, A * (1 - math.exp(-1.2 / TAU))), xytext=(12, 0.35), fontsize=7.3, color=PARK,
                 arrowprops=dict(arrowstyle="->", color=PARK, lw=0.8))
    axc.text(5, 5.7, "the steep part,\nbefore day 10", ha="center", fontsize=7.6, color=MUTED)
    axc.set_xlim(0, T_END)
    axc.set_ylim(0, 6.4)
    axc.set_xlabel("day", fontsize=9)
    axc.set_ylabel("average filled sites per edited tape", fontsize=9)
    axc.legend(fontsize=8, frameon=False, loc="center right")
    axc.text(13, 2.0, "the gap between the curves is what our\nmodel must explain with a FALLING speed.\n"
             "How much it must fall = Step 0", fontsize=7.8, color=INK)
    for s in ("top", "right"):
        axc.spines[s].set_visible(False)
    axc.tick_params(labelsize=8)
    fig.text(0.705, 0.8, "c   The average tape", fontsize=11, weight="bold", color=INK)

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
