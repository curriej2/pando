"""Q0 K3-D: doublets by f alone (approved 2026-11-11).  Reads results/k3d_f_<arm>.json (src/41).  No f', no copy handling.
Row A: per-cell f = share of the cell's recorded tapes carrying >= 2 kept molecules (inherited copies included), log count.
Row B: R = total tape UMIs per cell / arm median, by f bin (median, IQR; bins with >= 5 cells).  References: R = 1 (typical
       cell), R = 1 + f (second molecules alone, co-expressed ~1:1, no doublet), R = 2 (doublet).
Writes figures/q0_k3d_f_doublets.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_k3d_f_doublets.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BLUE, ORANGE, GREY = "#2a78d6", "#d9822b", "#a9a8a0"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
FB = np.linspace(0, 1, 51)
TITLE = ("After Park's Scrublet filter, cells with second histories on many tapes carry ~2 cells' worth of tape RNA "
         "(clear of 1 + f in 4 of 5 arms; Initial marginal)")   # set AFTER reading src/41, 2026-11-11


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.tick_params(labelsize=7.5, colors=MUTED)


def main():
    js = {a: json.load(open(os.path.join(RES, f"k3d_f_{a}.json"))) for a, _ in ARMS}
    fig, axs = plt.subplots(2, 5, figsize=(18, 8.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.80, bottom=0.08, hspace=0.62, wspace=0.28)
    fig.text(0.05, 0.955, TITLE, fontsize=12.5, weight="bold", color=INK)
    fig.text(0.05, 0.925, "f = share of a cell's recorded tapes (≥ 1 kept edited molecule) carrying a second history (≥ 2 kept "
             "molecules after the molecule, prefix and 1-nt rules). Inherited copies are NOT removed, so a cell in a copy-rich "
             "clone\nalso scores high f. Cells were already Scrublet-filtered on the transcriptome by Park's pipeline; tape UMIs "
             "are a channel Scrublet never sees.", fontsize=8.5, color=MUTED, va="top")
    heads = [(0.855, "A  Per-cell share of recorded tapes with a second history, f"),
             (0.425, "B  Total tape UMIs ÷ arm median (R), by f: median and IQR.  R = 1 typical cell · R = 1 + f second molecules "
                     "alone, no doublet · R = 2 doublet")]
    for y, t in heads:
        fig.text(0.05, y, t, fontsize=10, weight="bold", color=INK)
    for j, (a, day) in enumerate(ARMS):
        d = js[a]; h = d["hi"]; l = d["lo"]
        # A
        ax = axs[0, j]; style(ax)
        hh = np.array(d["f_hist"], float)
        ax.step(FB, np.r_[np.maximum(hh, 0.8), max(hh[-1], 0.8)], where="post", color=BLUE, lw=1.5)
        ax.axvline(d["cut"], color=FAINT, lw=1, ls=":")
        ax.set_yscale("log"); ax.set_xlim(0, 1); ax.set_ylim(0.8, None)
        ax.set_title(f"{a} · d{day}  ({d['cells']:,} cells)", fontsize=9.5, color=INK, loc="left")
        ax.text(0.98, 0.96, f"f ≥ 0.3: {h['cells']:,} cells ({h['pct']:.1f}%)\nhold {h['Y_entries_held_pct']:.0f}% of "
                f"second-history entries", transform=ax.transAxes, ha="right", va="top", fontsize=7.2, color=INK)
        ax.set_xlabel("f (share of the cell's recorded tapes)", fontsize=8)
        if j == 0:
            ax.set_ylabel("cells (log)", fontsize=8.5)
        # B
        ax = axs[1, j]; style(ax)
        rb = [r for r in d["ratio_by_f_bin"] if r["cells"] >= 5]
        x = [r["f_lo"] + 0.025 for r in rb]
        ax.plot(x, [r["R_median"] for r in rb], color=BLUE, marker="o", ms=3, lw=1.5, label="median R")
        ax.fill_between(x, [r["R_q25"] for r in rb], [r["R_q75"] for r in rb], color=BLUE, alpha=0.15, lw=0)
        ax.axhline(1, color=GREY, lw=1, ls="--", label="R = 1")
        ax.plot([0, 1], [1, 2], color=INK, lw=1, ls=":", label="R = 1 + f")
        ax.axhline(2, color=ORANGE, lw=1, ls="--", label="R = 2")
        ax.set_xlim(0, 1); ax.set_ylim(0, 4)
        ax.text(0.03, 0.96, f"f ≥ 0.3: median R {h['R_median']:.2f}× (1 + f = {1 + h['f_median']:.2f})\n"
                f"f < 0.3: median R {l['R_median']:.2f}×", transform=ax.transAxes, ha="left", va="top", fontsize=7.2,
                color=INK)
        ax.set_xlabel("f (bins with ≥ 5 cells)", fontsize=8)
        if j == 0:
            ax.set_ylabel("tape UMIs ÷ arm median", fontsize=8.5)
            ax.legend(fontsize=7.2, frameon=False, loc="lower right")
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
