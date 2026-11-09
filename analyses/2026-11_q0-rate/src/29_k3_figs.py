"""Q0 K3-D figures (approved 2026-11-09): descriptive only, no calls.
Row D1: per-cell share f_c of recovered tapes with a genuine second history (log count), with the arm's mean Y rate (expected
        singlet position) and the expected heterotypic-doublet zone (~0.6-0.8, two median cells' shared recovery).
Row D2: carrier share s of the modal fork at U >= 10 over (clone, tape) pairs with >= 20 such cells: observed vs shuffled
        reference (share of pairs, log), 1C' Tier A pairs as ticks.
Row D3: s vs the U threshold u, median and IQR over pairs, grouped by s(u = 10) band (bands, not thirds: most pairs sit at 0).
Reads results/k3d_<arm>.json (aggregates).  Writes figures/q0_k3d_describe.png.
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
FIG = os.path.join(HERE, "..", "figures", "q0_k3d_describe.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
OBS, SHUF, LOW, MID, HIGH = "#2a78d6", "#a9a8a0", "#a9a8a0", "#d9822b", "#2a78d6"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
FB = np.linspace(0, 1, 51)
SB = np.linspace(0, 1, 21)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.tick_params(labelsize=7.5, colors=MUTED)


def main():
    js = {a: json.load(open(os.path.join(RES, f"k3d_{a}.json"))) for a, _ in ARMS}
    fig, axs = plt.subplots(3, 5, figsize=(18, 12.5), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.885, bottom=0.06, hspace=0.62, wspace=0.28)
    fig.text(0.05, 0.965, "K3-D: how often does a cell × tape hold a genuine second history, and does the pairing recur across a clone?",
             fontsize=12.5, weight="bold", color=INK)
    fig.text(0.05, 0.943, "Descriptive only, no calls. Molecules: ≥ 2 UMIs, own their UMIs (ω ≥ 0.95), prefix rule applied "
             "(a prefix of a deeper molecule is dropped). Fork = where the two strongest molecules split (shared inserts + the "
             "two different inserts); later edits ignored.", fontsize=8.5, color=MUTED)
    for j, (a, day) in enumerate(ARMS):
        d = js[a]
        # D1
        ax = axs[0, j]; style(ax)
        h = np.array(d["f_hist"], float)
        ax.bar(FB[:-1], np.maximum(h, 0.8), width=0.019, align="edge", color=OBS, edgecolor=SURF, lw=0.3)
        ax.set_yscale("log"); ax.set_ylim(0.8, h.max() * 3); ax.set_xlim(0, 1)
        ax.axvline(d["Y_rate_pct"] / 100, color=INK, lw=1, ls="--")
        ax.axvspan(0.6, 0.8, color=MID, alpha=0.12, lw=0)
        ax.set_title(f"{a} · d{day}   ({d['cells']:,} cells)", fontsize=9.5, color=INK, loc="left")
        q = d["f_quantiles"]
        ax.text(0.98, 0.95, f"median {q['0.5']:.3f}\n99th pct {q['0.99']:.3f}\n99.9th pct {q['0.999']:.3f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.3, color=INK)
        ax.set_xlabel("f = share of the cell's tapes with Y = 1", fontsize=8)
        if j == 0:
            ax.set_ylabel("cells (log)", fontsize=8.5)
        # D2
        ax = axs[1, j]; style(ax)
        sh = d["s_hist"]["10"]
        o = np.array(sh["obs"], float); s = np.array(sh["shuf"], float)
        if o.sum():
            ax.step(SB, np.r_[o / o.sum(), o[-1] / o.sum()] * 100, where="post", color=OBS, lw=1.6, label="observed")
        if s.sum():
            ax.step(SB, np.r_[s / s.sum(), s[-1] / s.sum()] * 100, where="post", color=SHUF, lw=1.6,
                    label="shuffled (2nd molecules permuted within capture × tape)")
        ax.set_yscale("log"); ax.set_ylim(0.05, 150); ax.set_xlim(0, 1)
        for t in d.get("tierA_s10", []):
            ax.plot([t, t], [0.05, 0.09], color=MID, lw=1)
        bnd = d["bands_u10"]
        ax.set_title(f"{a}: {sh['n_obs']:,} clone × tape pairs", fontsize=9, color=INK, loc="right")
        ax.text(0.98, 0.95, f"s ≥ 0.5: {bnd[2]['pairs']} pairs ({bnd[2]['pct']:.1f}%)\n0.1–0.5: {bnd[1]['pairs']} "
                f"({bnd[1]['pct']:.1f}%)\nshuffled max s: {sh['shuf_max']:.2f}", transform=ax.transAxes, ha="right",
                va="top", fontsize=7.3, color=INK)
        ax.set_xlabel("carrier share s of the modal fork (cells with U ≥ 10)", fontsize=8)
        if j == 0:
            ax.set_ylabel("% of pairs (log)", fontsize=8.5)
        if j == 0:
            ax.legend(fontsize=7.3, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.07), ncol=2)
        # D3
        ax = axs[2, j]; style(ax)
        for (bk, col, lab) in (("0-0.1", LOW, "s(10) < 0.1"), ("0.1-0.5", MID, "0.1 ≤ s(10) < 0.5"),
                               ("0.5-1", HIGH, "s(10) ≥ 0.5")):
            pts = [p for p in d["s_vs_u"][bk] if p["median"] is not None]
            if not pts:
                continue
            u = [p["u"] for p in pts]
            ax.plot(u, [p["median"] for p in pts], color=col, lw=1.8, marker="o", ms=3.5, label=f"{lab}")
            ax.fill_between(u, [p["q25"] for p in pts], [p["q75"] for p in pts], color=col, alpha=0.15, lw=0)
            last = pts[-1]
            ax.text(last["u"] + 0.8, last["median"], f"n={pts[0]['pairs']}", fontsize=6.8, color=col, va="center")
        ax.set_xscale("log"); ax.set_xticks([2, 4, 6, 10, 20, 30]); ax.set_xticklabels(["2", "4", "6", "10", "20", "30"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(0, 1.02); ax.set_xlim(1.8, 40)
        ax.set_xlabel("UMI threshold u (cells with U ≥ u)", fontsize=8)
        if j == 0:
            ax.set_ylabel("carrier share s (median, IQR)", fontsize=8.5)
        if j == 0:
            ax.legend(fontsize=7.3, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=3)
    fig.text(0.05, 0.905, "D1  Doublet check: per-cell share of tapes with a genuine second history. Dashed = the arm's mean "
             "(singlet expectation); shaded = where I PREDICTED heterotypic doublets (they sit lower, ~0.5–0.6).", fontsize=10, weight="bold", color=INK)
    fig.text(0.05, 0.605, "D2  How often the clone's most common pairing recurs (cells with ≥ 10 UMIs on the tape). Orange "
             "ticks = Step 1C′ Tier A pairs (mice).", fontsize=10, weight="bold", color=INK)
    fig.text(0.05, 0.315, "D3  Does the share level off as the UMI threshold rises? Pairs grouped by their share at u = 10; "
             "a real copy should rise and plateau.", fontsize=10, weight="bold", color=INK)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
