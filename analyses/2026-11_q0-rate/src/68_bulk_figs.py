"""Q0 Step 1B figure (reads results/bulk_clock_summary.json ONLY -- no data, no refit).  T2 style, as src/65.
(a) the bulk series and the fitted clocks on a day axis, with the three sequencing runs shown as a strip at the top and the held-out
    day-45 mice marked; (b) the resolution budget -- the share of the day 0-45 record spent in each of five windows -- per fit.
Usage: python 68_bulk_figs.py   (writes ../figures/q0_1B_bulk_clock.png)
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "..", "results", "bulk_clock_summary.json")))
OUT = os.path.join(HERE, "..", "figures", "q0_1B_bulk_clock.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
FITS = [("P", "P   Park's scoring: every read counted at all six sites", "#2a78d6", "P_E"),
        ("L1", "L1  own capacity: a site counted only on tapes that have it", "#eb6834", "L1_Ecap"),
        ("L2b", "L2b own capacity + censored-Poisson model (write attempts)", "#1baf7a", "L2b_mu")]
WINLAB = ["day 0–3", "day 3–10", "day 10–21", "day 21–34", "day 34–45"]
WINCOL = ["#2a78d6", "#7fb2ea", "#c9c8c1", "#f2ad7e", "#eb6834"]
BATCHES = [(15.5, 18.5, "MiSeq run 30"), (22.5, 32.5, "MiSeq run 35"), (36.5, 46.5, "SH00316 — different instrument")]
YMAX, STRIP = 6.9, 6.05


def main():
    days = np.array(J["series"]["days"], float)
    fig = plt.figure(figsize=(16.8, 7.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    g2 = J["gates"]["G2"]
    fig.text(0.015, 0.967, "Reading each bulk tape at its own capacity: what it does to Park's clock",
             fontsize=15, weight="bold", color=INK, va="top")
    fig.text(0.015, 0.924,
             "In-vitro parallel culture, gDNA amplicon, days 17–45. Park's parser scores a tape that ran out of units as a tape that had room and did not use it.\n"
             "Gate: re-fitting Park's own scoring returns A = %.4f, τ = %.4f, φ = %.4f against the published 4.9553 / 10.7089 / 1.0839 (exact).  "
             "⚠ Batch is perfectly confounded with time — the strip is a warning, not a correction." % (g2["A"], g2["tau"], g2["phi"]),
             fontsize=9.5, color=MUTED, va="top")

    ax = fig.add_axes([0.052, 0.135, 0.455, 0.63])
    axb = fig.add_axes([0.632, 0.20, 0.300, 0.565])
    tt = np.linspace(0, 48, 400)

    # --- sequencing-run strip along the top of panel a
    for (t0, t1, lab) in BATCHES:
        ax.add_patch(plt.Rectangle((t0, STRIP), t1 - t0, 0.17, color=FAINT, lw=0, zorder=2))
        ax.text((t0 + t1) / 2, STRIP + 0.26, lab, fontsize=7, color=MUTED, ha="center", va="bottom")
    ax.text(0.6, STRIP + 0.02, "sequencing run:", fontsize=7, color=MUTED, ha="left", va="bottom")

    for key, lab, col, skey in FITS:
        f = J["fits"][key]
        ax.plot(tt, f["A"] * (1 - np.exp(-tt / f["tau"])), color=col, lw=2.6, zorder=4,
                label="%s\n       A = %.2f edits/tape, τ = %.1f d" % (lab, f["A"], f["tau"]))
        ax.plot(days, f["phi"] * np.array(J["series"][skey], float), "o", ms=7, mfc=col, mec="white", mew=1.2, zorder=6)
    for d, y, g in [(10.0, 3.028, "Initial"), (24.0, 4.416, "Subclone")]:
        ax.plot(d, y, "s", ms=8, mfc="none", mec=INK, mew=1.7, zorder=7)
        ax.annotate("single-cell anchor\n(%s, day %d)" % (g, d), (d, y), textcoords="offset points", xytext=(4, -32),
                    fontsize=7, color=INK, ha="center", va="top")
    sc = J.get("single_cell", {}).get("Mice_pooled_d45")
    if sc:
        ax.plot(45.0, sc["E_Park_conv"], "D", ms=9, mfc="none", mec="#8a4fbd", mew=2.0, zorder=8)
        ax.annotate("day-45 mice\nHELD OUT  (%.2f)" % sc["E_Park_conv"], (45.0, sc["E_Park_conv"]),
                    textcoords="offset points", xytext=(-14, 30), fontsize=7.4, color="#8a4fbd", ha="center",
                    arrowprops=dict(arrowstyle="-", color="#8a4fbd", lw=0.9))
    ax.set_xlim(0, 48.5); ax.set_ylim(0, YMAX)
    ax.set_xticks([0, 10, 17, 24, 31, 38, 45])
    ax.set_xlabel("day since Cre (recording start)", fontsize=9)
    ax.set_ylabel("edits per tape   (write attempts per tape, L2b)", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7.6, frameon=False, loc="lower right", bbox_to_anchor=(1.015, 0.025), labelspacing=0.75,
              handlelength=1.6, borderpad=0.2)
    fig.text(0.052, 0.805, "a   The series and the three clocks", fontsize=11, weight="bold", color=INK)

    keys = [k for k, _l, _c, _s in FITS]
    names = ["Park's scoring (P)", "own capacity (L1)", "own capacity\n+ Poisson (L2b)"]
    ypos = np.arange(len(keys))[::-1]
    for j, k in enumerate(keys):
        left = 0.0
        for i, v in enumerate(J["fits"][k]["budget_pct"]):
            axb.barh(ypos[j], v, left=left, height=0.5, color=WINCOL[i], edgecolor=SURF, lw=1.3)
            if v >= 6:
                axb.text(left + v / 2, ypos[j], "%.0f" % v, fontsize=8.5, color="white" if i in (0, 4) else INK,
                         ha="center", va="center", weight="bold")
            left += v
        axb.text(102.5, ypos[j], "day 34–45\n%.1f%%" % J["fits"][k]["budget_pct"][4], fontsize=8,
                 color="#eb6834", ha="left", va="center", weight="bold")
    axb.set_yticks(ypos); axb.set_yticklabels(names, fontsize=8.5)
    axb.set_xlim(0, 100); axb.set_xlabel("share of the whole day 0–45 record (%)", fontsize=9)
    for s in ("top", "right", "left"):
        axb.spines[s].set_visible(False)
    axb.tick_params(labelsize=8); axb.tick_params(axis="y", length=0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=WINCOL[i]) for i in range(5)]
    axb.legend(handles, WINLAB, fontsize=7.8, frameon=False, ncol=5, loc="upper center",
               bbox_to_anchor=(0.5, -0.16), columnspacing=1.1, handlelength=1.3)
    fig.text(0.635, 0.805, "b   Where the record is spent  (the resolution budget)", fontsize=11, weight="bold", color=INK)
    fig.text(0.635, 0.047,
             "Reading rule set before the run: decisive only if the day 34–45 share rises above 10% (from 2.7%).\n"
             "It reaches 3.1% under L1 ⇒ the defect is real but its effect on the clock is NOT decisive.",
             fontsize=8.2, color=MUTED, va="top")
    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
