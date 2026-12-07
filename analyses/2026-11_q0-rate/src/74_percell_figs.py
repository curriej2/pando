#!/usr/bin/env python3
r"""
Q0 Step D1 Part A -- figure.  Reads only results/percell_spread_<arm>.json and percell_rhat_<arm>.tsv.gz
(written by src/73).  No fitting here.

  (a) rho^B vs rho^A, one panel per arm: round blob = cells do not differ, tilted cigar = they do.
  (b) the same thing as one number: spread of the SUM vs spread of the DIFFERENCE.  Var(S) - Var(D) = V_log.
      D is pure noise by construction, so if the sum is no wider than the difference there is nothing here.
  (c) CV per arm, within-clone, with clone-bootstrap CI, the 0 null, the cell-label permutation null (G1),
      and the marsupial 0.32 reference (Drummond et al. 2006; notes sec G.5.7).
  (d) the A4 diagnostic: CV inside entry-count deciles.  A downward gradient means poorly covered cells
      look more variable -- the capture confound -- and CV is then an UPPER BOUND.
  /data1/choij10/justin/envs/pando/bin/python analyses/2026-11_q0-rate/src/74_percell_figs.py
"""
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
DAY = {"Initial": 10, "Subclone": 24, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
COL = {"Initial": "#2a78d6", "Subclone": "#0f9b72", "Mouse1": "#eb6834", "Mouse2": "#b5651d", "Mouse3": "#8b4bb5"}


def main():
    S, P = {}, {}
    for a in ARMS:
        with open(os.path.join(RES, f"percell_spread_{a}.json")) as f:
            j = json.load(f)
        S[a] = j["arms"][a]
        S[a]["_perm"] = j["G1_perm"][a]
        P[a] = pd.read_csv(os.path.join(RES, f"percell_rhat_{a}.tsv.gz"), sep="\t")

    fig = plt.figure(figsize=(13.4, 12.2))
    gs = fig.add_gridspec(3, 5, height_ratios=[1.0, 0.78, 1.15], hspace=0.52, wspace=0.34,
                          left=0.065, right=0.985, top=0.855, bottom=0.065)
    fig.text(0.065, 0.975, "Q0 Step D1 Part A — do individual cells differ in editing speed?",
             fontsize=14.5, fontweight="bold", color=INK, ha="left")
    fig.text(0.065, 0.945,
             "Each cell's captured tapes are split at random into two halves sharing no molecules; a rate multiplier "
             r"$\hat\varrho=\log\hat r$ is fitted on each half.", fontsize=9.6, color=INK2, ha="left")
    fig.text(0.065, 0.925,
             r"The halves' errors are independent by construction, so $\mathrm{Cov}(\hat\varrho^A,\hat\varrho^B)=\mathrm{Var}(\varrho)$"
             "  —  no noise model is used, and none is assumed.", fontsize=9.6, color=INK2, ha="left")
    fig.text(0.065, 0.900, r"Null everywhere: $\mathrm{CV}=0$, i.e. every cell edits at the same speed.  "
             r"Reference: a mammalian alignment sits at 0.32.", fontsize=9.6, color=INK, ha="left")

    # ---- (a) the scatter
    for i, a in enumerate(ARMS):
        ax = fig.add_subplot(gs[0, i])
        d = P[a][P[a]["ok"].astype(bool)]
        ax.hexbin(d["rA"], d["rB"], gridsize=42, bins="log", cmap="Blues", mincnt=1,
                  extent=(-4, 4, -4, 4), linewidths=0)
        ax.plot([-4, 4], [-4, 4], color=INK2, lw=0.8, ls="--", zorder=3)
        ax.axhline(0, color=GRID, lw=0.7); ax.axvline(0, color=GRID, lw=0.7)
        ax.set_xlim(-4, 4); ax.set_ylim(-4, 4); ax.set_aspect("equal")
        ax.set_title(f"{a}  (day {DAY[a]})", fontsize=10, color=COL[a], fontweight="bold")
        ax.set_xlabel(r"$\hat\varrho$ from half A", fontsize=8.5)
        if i == 0:
            ax.set_ylabel(r"$\hat\varrho$ from half B", fontsize=8.5)
        ax.tick_params(labelsize=7.5)
    fig.text(0.065, 0.873, "(a)  one random split, every cell.   round blob = no difference between cells  ·  "
             "tilted cigar = real difference", fontsize=10, fontweight="bold", color=INK)

    # ---- (b) sum vs difference
    for i, a in enumerate(ARMS):
        ax = fig.add_subplot(gs[1, i])
        d = P[a][P[a]["ok"].astype(bool)]
        s, df = (d["rA"] + d["rB"]) / 2, (d["rA"] - d["rB"]) / 2
        bins = np.linspace(-3.2, 3.2, 81)
        ax.hist(df, bins=bins, color=INK2, alpha=0.40, label=f"difference  SD {df.std():.2f}")
        ax.hist(s, bins=bins, histtype="step", color=COL[a], lw=1.7, label=f"sum  SD {s.std():.2f}")
        ax.set_xlim(-3.2, 3.2); ax.tick_params(labelsize=7.5); ax.set_yticks([])
        ax.legend(fontsize=6.6, frameon=False, loc="upper left", handlelength=1.1)
        ax.set_xlabel(r"$(\hat\varrho^A\pm\hat\varrho^B)/2$", fontsize=8.5)
    fig.text(0.065, 0.575, r"(b)  the same comparison as one number:  $\mathrm{Var}(\mathrm{sum})-\mathrm{Var}"
             r"(\mathrm{difference})=\mathrm{Var}(\varrho)$   (shown over ALL cells; the headline in (c) is within-clone, hence smaller)",
             fontsize=10, fontweight="bold", color=INK)

    # ---- (c) CV per arm
    ax = fig.add_subplot(gs[2, :2])
    x = np.arange(len(ARMS))
    cv = [S[a]["CV_within"] for a in ARMS]
    lo = [S[a]["CV_within"] - S[a]["CV_within_lo"] for a in ARMS]
    hi = [S[a]["CV_within_hi"] - S[a]["CV_within"] for a in ARMS]
    ax.axhline(0, color=INK, lw=1.2)
    ax.axhline(0.32, color="#c0392b", lw=1.0, ls="--")
    ax.text(len(ARMS) - 0.45, 0.335, "marsupials 0.32", fontsize=7.6, color="#c0392b", ha="right")
    ax.errorbar(x, cv, yerr=[lo, hi], fmt="o", ms=7, capsize=4, lw=1.4,
                color=INK, ecolor=INK2, zorder=4)
    for i, a in enumerate(ARMS):
        ax.plot(i, cv[i], "o", ms=7, color=COL[a], zorder=5)
        pv = S[a]["_perm"]["V_within"]
        ax.plot(i + 0.22, np.sqrt(np.expm1(pv)) if pv > 0 else 0.0, "s", ms=4.5, color="#999", zorder=4)
        ax.plot(i + 0.42, S[a]["CV_by_decile"][-1], "^", ms=5.5, color=COL[a], mfc="none", zorder=4)
    ax.set_xticks(x); ax.set_xticklabels([f"{a}\nday {DAY[a]}" for a in ARMS], fontsize=8.2)
    ax.set_ylabel(r"$\widehat{\mathrm{CV}}(r_c)$, within clone", fontsize=9.5)
    ax.set_ylim(bottom=-0.03)
    ax.tick_params(labelsize=8)
    ax.text(0.015, 0.97, "● pooled estimate (95% clone-bootstrap)\n■ cell-label permutation null (G1)\n"
            "△ best-covered decile only", transform=ax.transAxes, fontsize=7.6, va="top", color=INK2)
    fig.text(0.065, 0.335, "(c)  the headline.   null 0; larger = more cell-to-cell spread",
             fontsize=10, fontweight="bold", color=INK)

    # ---- (d) decile diagnostic
    ax = fig.add_subplot(gs[2, 2:])
    for a in ARMS:
        y = np.array(S[a]["CV_by_decile"], float)
        ax.plot(np.arange(1, len(y) + 1), y, "-o", ms=4, lw=1.5, color=COL[a], label=a)
    ax.axhline(0, color=INK, lw=1.0)
    ax.set_xlabel("decile of entries captured per cell   (1 = worst covered, 10 = best)", fontsize=9)
    ax.set_ylabel(r"$\widehat{\mathrm{CV}}(r_c)$ inside the decile", fontsize=9.5)
    ax.set_xticks(range(1, 11)); ax.tick_params(labelsize=8)
    ax.legend(fontsize=7.6, frameon=False, ncol=2)
    ax.set_ylim(bottom=-0.03)
    fig.text(0.455, 0.335, "(d)  A4 — the capture confound.   a falling line means poorly covered\n       cells LOOK more variable  ⇒  CV is an upper bound", fontsize=10, fontweight="bold", color=INK)

    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, "q0_D1a_percell_spread.png")
    fig.savefig(out, dpi=165)
    print("wrote", out)
    for a in ARMS:
        s = S[a]
        print(f"{a:9s} CV_within {s['CV_within']:.3f} [{s['CV_within_lo']:.3f}, {s['CV_within_hi']:.3f}]"
              f"  perm {np.sqrt(max(s['_perm']['V_within'],0)):.3f}"
              f"  noedge {s['CV_within_noedge']:.3f}  fastslow {s['CV_fastslow_within']:.3f}"
              f"  top-decile {s['CV_by_decile'][-1]:.3f}  openmed {s['open_per_cell_median']:.0f}"
              f"  |rho|>1 {np.mean(np.abs(P[a]['rho']) > 1):.4f}")


if __name__ == "__main__":
    main()
