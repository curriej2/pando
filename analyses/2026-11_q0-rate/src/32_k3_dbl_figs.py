"""Q0 K3-D doublet follow-up figure (approved 2026-11-09).  Reads results/k3d_dbl_<arm>.json (src/31).
Row A: per-cell f (all second histories) vs f' (second histories NOT shared as the clone's modal fork), log count.
Row B: total tape UMIs per cell / arm median, by f' bin (median, IQR); reference lines at 1 (singlet) and 2 (doublet).
Row C: carrier share s(10) histograms: observed with no cut vs f' < 0.3, and the shuffled reference at the 0.3 cut.
Row D: s vs u (median) for the s(10) >= 0.5 and 0.1-0.5 bands, no cut (solid) vs each cut (dashed).
Writes figures/q0_k3d_doublets.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_k3d_doublets.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BLUE, ORANGE, GREY = "#2a78d6", "#d9822b", "#a9a8a0"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
FB = np.linspace(0, 1, 51)
SB = np.linspace(0, 1, 21)
CUTSTYLE = {"none": "-", "0.2": ":", "0.3": "--", "0.4": "-."}


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.tick_params(labelsize=7.5, colors=MUTED)


def main():
    js = {a: json.load(open(os.path.join(RES, f"k3d_dbl_{a}.json"))) for a, _ in ARMS}
    fig, axs = plt.subplots(4, 5, figsize=(18, 16), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.905, bottom=0.045, hspace=0.62, wspace=0.28)
    fig.text(0.05, 0.968, "Doublets after accounting for real copies, and the carrier shares with doublet-like cells removed",
             fontsize=12.5, weight="bold", color=INK)
    fig.text(0.05, 0.950, "f′ = share of a cell's tapes whose second history is NOT its clone's most common fork (so inherited "
             "copies drop out). Cells were already Scrublet-filtered on the transcriptome by Park's pipeline.",
             fontsize=8.5, color=MUTED)
    heads = [(0.925, "A  Per-cell share of tapes with a second history: all (f, grey) vs not shared by the clone (f′, blue)"),
             (0.700, "B  Is a high-f′ cell carrying two cells' worth of tape RNA? Total tape UMIs ÷ arm median, by f′ (median, IQR)"),
             (0.474, "C  Carrier share of the clone's most common fork (U ≥ 10): no cut vs cells with f′ ≥ 0.3 removed"),
             (0.248, "D  Share vs UMI threshold, before (solid) and after each cut (dotted 0.2, dashed 0.3, dash-dot 0.4)")]
    for y, t in heads:
        fig.text(0.05, y, t, fontsize=10, weight="bold", color=INK)
    for j, (a, day) in enumerate(ARMS):
        d = js[a]
        # A
        ax = axs[0, j]; style(ax)
        for key, col, lab in (("f_hist", GREY, "f"), ("fp_hist", BLUE, "f′")):
            h = np.array(d[key], float)
            ax.step(FB, np.r_[np.maximum(h, 0.8), max(h[-1], 0.8)], where="post", color=col, lw=1.5, label=lab)
        ax.set_yscale("log"); ax.set_xlim(0, 1); ax.set_ylim(0.8, None)
        ax.set_title(f"{a} · d{day}  ({d['cells']:,} cells)", fontsize=9.5, color=INK, loc="left")
        ct = {r["cut"]: r for r in d["cut_table"]}
        ax.text(0.98, 0.96, f"f′ ≥ 0.3: {ct[0.3]['cells']:,} cells ({ct[0.3]['pct']:.1f}%)\nhold {ct[0.3]['Y_entries_held_pct']:.0f}% "
                f"of second-history entries\ncopy entries discounted: {d['copies_removed_entries']:,} of {d['Y_entries']:,}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.2, color=INK)
        ax.set_xlabel("share of the cell's tapes", fontsize=8)
        if j == 0:
            ax.set_ylabel("cells (log)", fontsize=8.5); ax.legend(fontsize=7.5, frameon=False, loc="center right")
        # B
        ax = axs[1, j]; style(ax)
        rb = [r for r in d["ratio_by_fp_bin"] if r["cells"] >= 5]
        x = [r["fp_lo"] + 0.025 for r in rb]
        ax.plot(x, [r["ratio_median"] for r in rb], color=BLUE, marker="o", ms=3, lw=1.5)
        ax.fill_between(x, [r["ratio_q25"] for r in rb], [r["ratio_q75"] for r in rb], color=BLUE, alpha=0.15, lw=0)
        ax.axhline(1, color=GREY, lw=1, ls="--"); ax.axhline(2, color=ORANGE, lw=1, ls="--")
        ax.set_xlim(0, 1); ax.set_ylim(0, 4)
        ax.text(0.03, 0.96, f"f′ ≥ 0.3: median {ct[0.3]['ratio_median']:.2f}×\nf′ < 0.3: median {ct[0.3]['rest_ratio_median']:.2f}×",
                transform=ax.transAxes, ha="left", va="top", fontsize=7.2, color=INK)
        ax.set_xlabel("f′ (bins with ≥ 5 cells)", fontsize=8)
        if j == 0:
            ax.set_ylabel("tape UMIs ÷ arm median", fontsize=8.5)
        # C
        ax = axs[2, j]; style(ax)
        for key, cut, col, lab in (("s_hist_obs", "none", GREY, "observed, no cut"),
                                   ("s_hist_obs", "0.3", BLUE, "observed, f′ ≥ 0.3 removed"),
                                   ("s_hist_shuf", "0.3", ORANGE, "shuffled, f′ ≥ 0.3 removed")):
            h = np.array(d["reruns"][cut][key], float)
            if h.sum():
                p = h / h.sum() * 100
                ax.step(SB, np.r_[p, p[-1]], where="post", color=col, lw=1.5, label=lab)
        ax.set_yscale("log"); ax.set_ylim(0.05, 150); ax.set_xlim(0, 1)
        r0, r3 = d["reruns"]["none"], d["reruns"]["0.3"]
        ax.text(0.98, 0.96, f"s ≥ 0.5: {r0['s_ge_0.5_pairs']} → {r3['s_ge_0.5_pairs']} pairs\n0.1–0.5: {r0['s_0.1_0.5_pct']:.1f} → "
                f"{r3['s_0.1_0.5_pct']:.1f}%\nshuffled max (0.3 cut): {r3['shuffled_max']:.2f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.2, color=INK)
        ax.set_xlabel("carrier share s (cells with U ≥ 10)", fontsize=8)
        if j == 0:
            ax.set_ylabel("% of pairs (log)", fontsize=8.5)
            ax.legend(fontsize=7.2, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.08), ncol=3)
        # D
        ax = axs[3, j]; style(ax)
        for band, col in (("0.5-1", BLUE), ("0.1-0.5", ORANGE)):
            for cut, ls in CUTSTYLE.items():
                pts = [p for p in d["reruns"][cut]["curves"][band] if p["median"] is not None]
                if pts:
                    ax.plot([p["u"] for p in pts], [p["median"] for p in pts], color=col, ls=ls, lw=1.4)
        ax.set_xscale("log"); ax.set_xticks([2, 4, 6, 10, 20, 30]); ax.set_xticklabels(["2", "4", "6", "10", "20", "30"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(0, 1.02); ax.set_xlim(1.8, 40)
        ax.set_xlabel("UMI threshold u", fontsize=8)
        if j == 0:
            ax.set_ylabel("median carrier share", fontsize=8.5)
            ax.plot([], [], color=BLUE, label="s(10) ≥ 0.5"); ax.plot([], [], color=ORANGE, label="0.1 ≤ s(10) < 0.5")
            ax.legend(fontsize=7.2, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.04), ncol=2)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
