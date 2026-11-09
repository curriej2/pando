"""Q0 K4 figure (approved 2026-11-09).  Reads results/k4_<arm>.json (src/33; aggregates and per-pair numbers, no barcodes).
Row a: flip rate r vs carrier share s(10), per clone x tape pair; colour = Q (< 0.05 / >= 0.05 / not available).
Row b: observed r vs sampling expectation r_hat; diagonal = noise only.
Row c: per-cell copy share phi_c (copy B's share of the tape's UMIs, cells holding both copies), per band.
Row d: dispersion D per pair (log); 1 = binomial noise, > 3 = cells differ beyond noise.
Writes figures/q0_k4_flips.png.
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
FIG = os.path.join(HERE, "..", "figures", "q0_k4_flips.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BLUE, ORANGE, GREY = "#2a78d6", "#d9822b", "#a9a8a0"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
PB = np.linspace(0, 1, 21)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.tick_params(labelsize=7.5, colors=MUTED)


def qcol(q):
    return GREY if q is None else (BLUE if q < 0.05 else ORANGE)


def main():
    js = {a: json.load(open(os.path.join(RES, f"k4_{a}.json"))) for a, _ in ARMS}
    fig, axs = plt.subplots(4, 5, figsize=(18, 16), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.905, bottom=0.045, hspace=0.62, wspace=0.28)
    fig.text(0.05, 0.968, "K4: how often do clone-mates report DIFFERENT copies of the same tape in Park's edit table?",
             fontsize=12.5, weight="bold", color=INK)
    fig.text(0.05, 0.950, "Clone × tape pairs whose most common fork is carried by ≥ 10% of well-captured cells (doublets "
             "removed). Copy A = the copy detected in more cells; flip rate r = cells whose reported (winner) history is copy B "
             "÷ cells whose winner is A or B.", fontsize=8.5, color=MUTED)
    heads = [(0.935, "a  Flip rate vs carrier share, per pair (0 = never flips; 0.5 = coin flip). Colour: Q < 0.05 (blue, "
                     "clone-specific), ≥ 0.05 (orange), n/a (grey)"),
             (0.700, "b  Observed flip rate vs the rate expected from UMI sampling alone (diagonal = pure sampling noise)"),
             (0.474, "c  Copy B's share of the tape's UMIs in cells holding both copies (0.5 = equally expressed)"),
             (0.248, "d  Dispersion of that share across cells (1 = binomial noise; > 3 = cells differ beyond noise)")]
    for y, t in heads:
        fig.text(0.05, y, t, fontsize=10, weight="bold", color=INK)
    for j, (a, day) in enumerate(ARMS):
        d = js[a]
        hb, mb = d["bands"]["high"], d["bands"]["mid"]
        # a
        ax = axs[0, j]; style(ax)
        for band, mk in (("high", "o"), ("mid", "^")):
            b = d["bands"][band]
            if not b.get("pairs"):
                continue
            pp = b["per_pair"]
            ax.scatter(pp["s10"], [np.nan if v is None else v for v in pp["r"]], s=10, marker=mk,
                       c=[qcol(q) for q in pp["Q"]], alpha=0.7, lw=0)
        ax.axhline(0.5, color=FAINT, lw=0.8, ls="--"); ax.axhline(0.05, color=FAINT, lw=0.8, ls=":")
        ax.set_xlim(0.08, 1.02); ax.set_ylim(-0.02, 0.62)
        ax.text(1.0, 1.03, f"{a} · d{day}", transform=ax.transAxes, ha="right", va="bottom", fontsize=9.5, color=INK,
                weight="bold")
        txt = (f"high (s ≥ 0.5, ●): {hb.get('pairs', 0)} pairs, median r {hb.get('r_median') or 0:.2f}\n"
               f"mid (0.1–0.5, ▲): {mb.get('pairs', 0)} pairs, median r {mb.get('r_median') or 0:.2f}\n"
               f"flipped entries: {hb.get('entries_flipped_pct_of_arm', 0) + mb.get('entries_flipped_pct_of_arm', 0):.2f}% of arm")
        ax.text(0.0, 1.03, txt, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.8, color=INK)
        ax.set_xlabel("carrier share s (U ≥ 10)", fontsize=8)
        if j == 0:
            ax.set_ylabel("flip rate r", fontsize=8.5)
        # b
        ax = axs[1, j]; style(ax)
        for band, col in (("high", BLUE), ("mid", ORANGE)):
            b = d["bands"][band]
            if not b.get("pairs"):
                continue
            pp = b["per_pair"]
            ax.scatter([np.nan if v is None else v for v in pp["r_hat"]], [np.nan if v is None else v for v in pp["r"]],
                       s=10, color=col, alpha=0.6, lw=0, label=f"{band} band")
        ax.plot([0, 0.6], [0, 0.6], color=INK, lw=0.8)
        ax.set_xlim(-0.02, 0.62); ax.set_ylim(-0.02, 0.62)
        ax.text(0.03, 0.97, f"median r − r̂\nhigh {hb.get('r_minus_rhat_median') or 0:+.2f}, mid {mb.get('r_minus_rhat_median') or 0:+.2f}",
                transform=ax.transAxes, ha="left", va="top", fontsize=7, color=INK)
        ax.set_xlabel("expected r̂ (sampling only)", fontsize=8)
        if j == 0:
            ax.set_ylabel("observed r", fontsize=8.5); ax.legend(fontsize=7, frameon=False, loc="lower right")
        # c
        ax = axs[2, j]; style(ax)
        for band, col in (("high", BLUE), ("mid", ORANGE)):
            b = d["bands"][band]
            if not b.get("pairs"):
                continue
            h = np.array(b["phi_c_hist"], float)
            if h.sum():
                p = h / h.sum() * 100
                ax.step(PB, np.r_[p, p[-1]], where="post", color=col, lw=1.5, label=f"{band} band")
        ax.set_xlim(0, 1)
        ax.text(0.98, 0.97, f"pair median φ̂: high {hb.get('phi_hat_median') or 0:.2f}, mid {mb.get('phi_hat_median') or 0:.2f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK)
        ax.set_xlabel("φ = copy B's share of UMIs", fontsize=8)
        if j == 0:
            ax.set_ylabel("% of cells", fontsize=8.5)
        # d
        ax = axs[3, j]; style(ax)
        for k, (band, col) in enumerate((("high", BLUE), ("mid", ORANGE))):
            b = d["bands"][band]
            if not b.get("pairs"):
                continue
            v = np.array([x for x in b["per_pair"]["D"] if x is not None], float)
            v = v[v > 0]
            ax.scatter(k + np.random.default_rng(1).uniform(-0.18, 0.18, len(v)), v, s=9, color=col, alpha=0.6, lw=0)
            if len(v):
                ax.plot([k - 0.25, k + 0.25], [np.median(v)] * 2, color=INK, lw=1.4)
        ax.axhline(1, color=GREY, lw=0.8, ls="--"); ax.axhline(3, color=ORANGE, lw=0.8, ls=":")
        ax.set_yscale("log"); ax.set_ylim(0.05, 20); ax.set_yticks([0.1, 1, 3, 10]); ax.set_yticklabels(["0.1", "1", "3", "10"])
        ax.yaxis.set_minor_formatter(NullFormatter()); ax.set_xticks([0, 1]); ax.set_xticklabels(["high", "mid"]); ax.set_xlim(-0.6, 1.6)
        ax.text(0.98, 0.97, f"D > 3: high {hb.get('D_gt3_pct') or 0:.0f}%, mid {mb.get('D_gt3_pct') or 0:.0f}%",
                transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK)
        if j == 0:
            ax.set_ylabel("dispersion D (log)", fontsize=8.5)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
