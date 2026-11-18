"""Figure for Q0 Step 1c Stage 3 (first estimate), redrawn in the style of Fig T2 (src/03) at Justin's request (2026-11-17):
separate day-24 and day-45 windows from day 10, no R0 line, no rung labels.  Reads results/capacity_refit_summary.json only
(no data, no refit); replaces the figure src/63 drew.

For each model (refined table, hard wall = rung R3; refined table, own capacity = rung R4):
  a  the speed schedules: the median day-10 tape's mean speed over days 0-10, R1 = median mu(10) / 10 (write attempts per tape per
     day), then S x R1 over days 10-24 (S2, day-24 in-vitro colonies) and over days 10-45 (S3, day-45 mice) -- two separate windows,
     each with its 95% clone-bootstrap band (S CI x R1).
  b  the clock readings they produce: mu(t) = R1 t to day 10, then mu(10) + S R1 (t - 10) to day 24 (S2) and to day 45 (S3); the
     dashed line continues the day 0-10 speed (S = 1); open circles = the fitted median mu at days 10, 24, 45.
Usage: python 65_fig_stage3.py   (writes ../figures/q0_1c_stage3_refit.png)
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "q0_1c_stage3_refit.png")
J = json.load(open(os.path.join(HERE, "..", "results", "capacity_refit_summary.json")))
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
MODELS = [("R3", "refined table, hard wall (every tape 6 sites)", "#2a78d6"),
          ("R4", "refined table, own capacity (closed-short tapes full at their own length)", "#eb6834")]


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.set_xticks([0, 10, 24, 45])
    ax.set_xlabel("day", fontsize=9)


def main():
    fig = plt.figure(figsize=(17, 7.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.015, 0.965, "What reading each tape at its own capacity does to S₂ and S₃", fontsize=15, weight="bold",
             color=INK, va="top")
    fig.text(0.015, 0.92, "Median tape. Each model writes at one speed over days 0–10, then at S × that speed. S₂ compares the day-24 "
             "in-vitro colonies with day 10, and S₃ the day-45 mice with day 10:\nseparate windows from separate arms, each starting at "
             "day 10. S = 1 means no slowdown. Own capacity is APPROXIMATE (the mark check failed, so its model error is not in the bands).",
             fontsize=9.5, color=MUTED, va="top")

    ax = fig.add_axes([0.05, 0.11, 0.33, 0.64])
    axb = fig.add_axes([0.47, 0.11, 0.5, 0.64])
    t0 = np.linspace(0, 10, 50)
    for key, lab, col in MODELS:
        R = J[key]
        mu10 = R["median_mu"]["Initial"]
        r1 = mu10 / 10
        s2, s3 = R["S2_Subclone"], R["S3_Mice"]
        # ---- a: speed schedules
        ax.plot([0, 10], [r1, r1], color=col, lw=2.6)
        for S, end, ls in ((s2, 24, (0, (4, 2))), (s3, 45, "-")):
            ax.plot([10, 10, end], [r1, S["S"] * r1, S["S"] * r1], color=col, lw=2.6, ls=ls)
            ax.fill_between([10, end], S["lo"] * r1, S["hi"] * r1, color=col, alpha=0.13, lw=0)
            name = "S₂" if end == 24 else "S₃"
            ax.text(end + 0.6, S["S"] * r1, f"{name} = {S['S']:.2f}", fontsize=8, va="center", color=col, weight="bold")
        # ---- b: clock readings
        axb.plot(t0, r1 * t0, color=col, lw=2.6)
        for S, end, ls in ((s2, 24, (0, (4, 2))), (s3, 45, "-")):
            tt = np.linspace(10, end, 50)
            axb.plot(tt, mu10 + S["S"] * r1 * (tt - 10), color=col, lw=2.6, ls=ls)
        tt = np.linspace(10, 45, 50)
        axb.plot(tt, r1 * tt, color=col, lw=1.1, ls=":", alpha=0.9)
        for d, arm in ((10, "Initial"), (24, "Subclone"), (45, "Mice")):
            axb.plot(d, R["median_mu"][arm], "o", ms=9, mfc="none", mec=col, mew=2, zorder=6)
        axb.text(45.6, R["median_mu"]["Mice"], f"S₃ = {s3['S']:.2f}", fontsize=8, va="center", color=col, weight="bold")
        axb.text(24.6, R["median_mu"]["Subclone"] - (0.35 if key == "R3" else -0.35), f"S₂ = {s2['S']:.2f}", fontsize=8,
                 va="center", color=col, weight="bold")
        axb.text(45.6, r1 * 45, f"S = 1 ({lab.split(',')[1].split('(')[0].strip()})", fontsize=7.6, va="center", color=col)
        axb.plot([], [], color=col, lw=2.6, label=lab)
    # shared legend entries
    axb.plot([], [], color=MUTED, lw=2.0, ls=(0, (4, 2)), label="days 10–24, day-24 in-vitro colonies (S₂)")
    axb.plot([], [], color=MUTED, lw=2.0, ls="-", label="days 10–45, day-45 mice (S₃)")
    axb.plot([], [], color=MUTED, lw=1.1, ls=":", label="day 0–10 speed held (S = 1, no slowdown)")
    axb.plot([], [], "o", ms=9, mfc="none", mec=MUTED, mew=2, label="fitted median μ̂ at days 10, 24, 45")

    ax.axvline(10, color=FAINT, lw=0.9)
    ax.set_xlim(0, 45); ax.set_ylim(0, 0.36)
    ax.set_ylabel("write speed (attempts per tape per day)", fontsize=9)
    style(ax)
    ax.text(0.6, 0.335, "shaded: 95% clone-bootstrap band of S × the day 0–10 speed", fontsize=7.8, color=MUTED)
    fig.text(0.05, 0.795, "a   The speed schedules (median tape)", fontsize=11, weight="bold", color=INK)

    axb.axvline(10, color=FAINT, lw=0.9)
    axb.set_xlim(0, 55); axb.set_ylim(0, 15)
    axb.set_ylabel("clock reading μ: write attempts per tape (median tape)", fontsize=9)
    style(axb)
    axb.legend(fontsize=7.8, frameon=False, loc="upper left")
    fig.text(0.47, 0.795, "b   The clock readings they produce, and the fitted values", fontsize=11, weight="bold", color=INK)
    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
