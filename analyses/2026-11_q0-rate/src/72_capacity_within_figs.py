#!/usr/bin/env python
"""
Step 1B" figure: within-cell agreement on array length.  Drawn from results/capacity_within.json only.

(a) the two stories, as a cartoon: one cell, one genomic locus, several transcripts.
(b) A_k against k, per arm, between its two computed bounds (A_k = 1 genomic ceiling; sum_m g(m)^k technical floor).
(c) Theta_k per arm with bootstrap CIs, at ladder levels L1 and L2 (Justin's one-array amendment).
(d) Psi_cell, the cell-level common-factor guard, against its shuffle null.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
KS = [2, 3, 4, 6]
COL = {"Initial": "#6a3d9a", "Subclone": "#ff7f00", "Mouse1": "#1f78b4", "Mouse2": "#33a02c", "Mouse3": "#e31a1c"}
CG = "#777777"


def panel_cartoon(ax):
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
    ax.text(5, 9.6, "one cell  ·  one tape  ·  one genomic locus", ha="center", fontsize=9.5, style="italic")

    def array(x, y, n, filled, c, w=0.52):
        for j in range(6):
            fc = (c if j < filled else "#ffffff") if j < n else "#f0f0f0"
            ec = "#333333" if j < n else "#dddddd"
            ax.add_patch(Rectangle((x + j * w, y), w * 0.86, 0.42, fc=fc, ec=ec, lw=0.8))

    ax.text(0.2, 8.5, "GENOMIC  —  the array really is short", fontsize=9.5, weight="bold", color="#1a9850")
    ax.text(0.2, 8.0, "every transcript inherits the same length", fontsize=8.3, color="#444444")
    for i, yy in enumerate([7.2, 6.6, 6.0]):
        array(0.5, yy, 4, 3, "#1a9850")
        ax.text(4.1, yy + 0.08, "molecule %d:  m = 4" % (i + 1), fontsize=8)
    ax.text(0.5, 5.3, r"$\Rightarrow$  they agree.   $\mathcal{A}_k = 1$", fontsize=9, weight="bold", color="#1a9850")

    ax.text(0.2, 4.3, "TECHNICAL  —  the array is full, reads truncate", fontsize=9.5, weight="bold", color="#b2182b")
    ax.text(0.2, 3.8, "each molecule is an independent draw", fontsize=8.3, color="#444444")
    for i, (yy, n) in enumerate(zip([3.0, 2.4, 1.8], [6, 4, 5])):
        array(0.5, yy, n, min(n, 5), "#b2182b")
        ax.text(4.1, yy + 0.08, "molecule %d:  m = %d" % (i + 1, n), fontsize=8)
    ax.text(0.5, 1.1, r"$\Rightarrow$  they disagree.   $\mathcal{A}_k = \sum_m g(m)^k$",
            fontsize=9, weight="bold", color="#b2182b")
    ax.text(0.5, 0.35, "The data sits between these two, and both ends are computed, not fitted.",
            fontsize=8.3, style="italic", color="#333333")


def main():
    J = json.load(open(os.path.join(RES, "capacity_within.json")))
    arms = [a for a in ARMS if a in J]

    fig = plt.figure(figsize=(13.6, 10.0))
    gs = fig.add_gridspec(2, 2, left=0.07, right=0.975, top=0.835, bottom=0.085, hspace=0.42, wspace=0.26)

    axa = fig.add_subplot(gs[0, 0])
    panel_cartoon(axa)
    axa.set_title("(a)  The two stories", loc="left", fontsize=11.5, weight="bold")

    # ---------------- (b) A_k between its bounds
    ax = fig.add_subplot(gs[0, 1])
    ax.axhline(1.0, color="#1a9850", lw=1.8, ls="--", zorder=2)
    ax.text(KS[-1], 1.012, "genomic ceiling  $\\mathcal{A}_k = 1$", ha="right", fontsize=8.5, color="#1a9850")
    for a in arms:
        H = J[a]["L2_prefix_coherent"]
        ko = [k for k in KS if H.get("k%d" % k, {}).get("n_units")]
        ax.plot(ko, [H["k%d" % k]["A_obs"] for k in ko], "-o", ms=5, lw=2.0, color=COL[a], label=a, zorder=5)
        ax.plot(ko, [H["k%d" % k]["A_tech"] for k in ko], ":", lw=1.6, color=COL[a], alpha=0.75, zorder=3)
    ax.plot([], [], "-", color=CG, lw=2.0, label="observed")
    ax.plot([], [], ":", color=CG, lw=1.6, label="technical floor $\\sum_m g(m)^k$")
    ax.set_xticks(KS); ax.set_xlabel("$k$ = molecules drawn from one cell × tape")
    ax.set_ylabel("$\\mathcal{A}_k$ = P(all $k$ report the same length)")
    ax.set_ylim(-0.03, 1.09)
    ax.set_title("(b)  A cell's own molecules agree, nearly always", loc="left", fontsize=11.5, weight="bold")
    ax.legend(fontsize=7.8, loc="center left", ncol=2, framealpha=0.95)

    # ---------------- (c) Theta
    ax = fig.add_subplot(gs[1, 0])
    w, x = 0.38, np.arange(len(arms))
    for off, lvl, lab, al in [(-w / 2, "L1_minus_doublet_k6", "L1  minus doublets + K6", 0.55),
                              (w / 2, "L2_prefix_coherent", "L2  + one-array rule (headline)", 1.0)]:
        v, lo, hi = [], [], []
        for a in arms:
            b = J[a][lvl].get("k4") or J[a][lvl].get("k2")
            v.append(b["Theta"]); lo.append(b["Theta"] - b["Theta_ci"][0]); hi.append(b["Theta_ci"][1] - b["Theta"])
        ax.bar(x + off, v, w, yerr=[lo, hi], capsize=3, alpha=al,
               color=[COL[a] for a in arms], edgecolor="#333333", lw=0.6, label=lab)
    ax.axhline(0.0, color="#b2182b", lw=1.6, ls="--")
    ax.axhline(1.0, color="#1a9850", lw=1.6, ls="--")
    ax.text(len(arms) - 0.45, 0.035, "0 = technical", ha="right", fontsize=8.5, color="#b2182b")
    ax.text(len(arms) - 0.45, 0.955, "1 = genomic", ha="right", va="top", fontsize=8.5, color="#1a9850")
    ax.axhspan(0.3, 0.7, color="#eeeeee", zorder=0)
    ax.text(-0.45, 0.5, "ambiguous", fontsize=8, color=CG, va="center")
    ax.set_xticks(x); ax.set_xticklabels(arms, fontsize=9)
    ax.set_ylim(-0.05, 1.12); ax.set_ylabel(r"$\Theta_4$   (genomic share, upper bound)")
    ax.set_title("(c)  Capacity is genomic, not a read artefact", loc="left", fontsize=11.5, weight="bold")
    ax.legend(fontsize=8, loc="lower center", framealpha=0.95)

    # ---------------- (d) Psi_cell
    ax = fig.add_subplot(gs[1, 1])
    for i, a in enumerate(arms):
        p = J[a]["P2_cell_factor_L2"]
        if "psi_cell" not in p:
            continue
        ax.bar(i, p["psi_cell"], 0.58, color=COL[a], edgecolor="#333333", lw=0.6)
        ax.plot([i - 0.33, i + 0.33], [p["psi_null_ci"][1]] * 2, color="#333333", lw=1.8, zorder=5)
    ax.plot([], [], color="#333333", lw=1.8, label="shuffle null (upper 97.5%)")
    ax.set_xticks(range(len(arms))); ax.set_xticklabels(arms, fontsize=9)
    ax.set_ylabel(r"$\Psi_{\rm cell}$ = share of length variation at the CELL level")
    ax.set_title("(d)  The guard: is there a cell-wide truncation factor?", loc="left", fontsize=11.5, weight="bold")
    ax.legend(fontsize=8.5, loc="upper right", framealpha=0.95)
    ax.text(0.5, -0.185, "A cell-wide factor (degraded RNA, low capture) would raise agreement without being genomic.\n"
                         "Small $\\Psi_{\\rm cell}$ ⇒ the 166 tapes of a cell truncate independently ⇒ panel (c) reads as genomic.",
            transform=ax.transAxes, ha="center", va="top", fontsize=8.3, style="italic", color="#333333")

    fig.suptitle("Step 1B″ — array length is a property of the MOLECULE, not of the read",
                 fontsize=14.5, weight="bold", x=0.07, ha="left", y=0.972)
    h = J[arms[-1]]["L2_prefix_coherent"]["k2"]
    fig.text(0.07, 0.935,
             "In single-cell cDNA many transcripts come from ONE genomic locus, so genomic length is constant within a cell × tape and any "
             "disagreement among a cell's own\nmolecules must be technical.  They agree: %.2f%% of pairs against a technical floor of %.0f%%.  "
             "⇒ the day-45 capacity readout IS the molecule." % (100 * h["A_obs"], 100 * h["A_tech"]),
             fontsize=9.3, ha="left", va="top", color="#333333")

    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, "q0_1Bpp_within_cell.png")
    fig.savefig(out, dpi=170)
    print("wrote", os.path.abspath(out))


if __name__ == "__main__":
    main()
