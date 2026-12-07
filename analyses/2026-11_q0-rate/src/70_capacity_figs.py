#!/usr/bin/env python
"""
Step 1B' figure: is array capacity a fixed property of each TargetBC?

Draws figures/q0_1Bp_capacity_identity.png from results/capacity_identity.json
and results/capacity_pertape.tsv.gz only -- no data pass.

Panels, as specified in the approved proposal (notes/q0_draft.md, PROPOSAL 2026-12-04 Step 1B'):
 (a) Gate A -- per-tape change in mean LENGTH against change in mean DEPTH, d17 -> d45,
     with the fitted slope and the beta = 0 / beta = 1 reference lines.
 (b) Gate B -- bulk against single-cell per-tape mean capacity, with the identity line.
 (c) P1/P2 -- variance shares by level.
 (d) CHANGED FROM THE PROPOSAL, and why: panel (d) was specified as m histograms for
     three copy-called and three non-copy-called tapes, to show copies driving bimodality.
     P3 is null (Fisher OR 1.60, p = 0.20) and every one of the 166 tapes has the SAME
     shape -- mode at m = 6, second mode at exactly m = 4. So the informative picture is
     all 166 length distributions overlaid, which is the actual finding; the copy-call
     split is kept as the colouring so the null is still visible.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
NSITE = 6
GOOD_DAYS = [17, 38, 45]

CB, CS, CG = "#2166ac", "#b2182b", "#777777"


def main():
    J = json.load(open(os.path.join(RES, "capacity_identity.json")))
    P = pd.read_csv(os.path.join(RES, "capacity_pertape.tsv.gz"), sep="\t")

    fig = plt.figure(figsize=(13.2, 9.9))
    gs = fig.add_gridspec(2, 2, left=0.075, right=0.975, top=0.838, bottom=0.085,
                          hspace=0.46, wspace=0.26)

    # ---------------------------------------------------------------- (a) Gate A
    ax = fig.add_subplot(gs[0, 0])
    gA = J["gateA_bulk"]
    dd = (P["bulk_mean_d_d45"] - P["bulk_mean_d_d17"]).to_numpy()
    dm = (P["bulk_mean_m_d45"] - P["bulk_mean_m_d17"]).to_numpy()
    ax.axhline(0, color="#cccccc", lw=0.8, zorder=0)
    ax.axvline(0, color="#cccccc", lw=0.8, zorder=0)
    ax.scatter(dd, dm, s=16, color=CB, alpha=0.65, lw=0, zorder=3)
    xs = np.linspace(dd.min() - 0.05, dd.max() + 0.05, 50)
    ax.plot(xs, gA["beta"] * xs + gA["intercept"], color=CB, lw=2.0, zorder=4,
            label=r"fitted  $\beta$ = %.3f [%.3f, %.3f]" % (gA["beta"], gA["beta_ci"][0], gA["beta_ci"][1]))
    ax.plot(xs, 0 * xs + dm.mean(), color="#1a9850", lw=1.6, ls="--", zorder=4,
            label=r"$\beta$ = 0  (capacity real)")
    ax.plot(xs, 1.0 * xs + (dm.mean() - dd.mean()), color=CS, lw=1.6, ls=":", zorder=4,
            label=r"$\beta$ = 1  ($m$ is just $d$)")
    ax.set_xlabel(r"change in mean DEPTH $\Delta\bar d_z$, day 17 $\to$ 45 (sites)")
    ax.set_ylabel(r"change in mean LENGTH $\Delta\bar m_z$ (sites)")
    ax.set_title("(a)  Gate A — length does not follow depth  ⇒ PASS", loc="left", fontsize=11.5, weight="bold")
    ax.legend(fontsize=8.0, loc="lower left", framealpha=0.92)
    ax.text(0.985, 0.96, "one point = one of %d tapes" % len(P), transform=ax.transAxes,
            ha="right", va="top", fontsize=8, color=CG)

    # ---------------------------------------------------------------- (b) Gate B
    ax = fig.add_subplot(gs[0, 1])
    gB = J["gateB"]["pooled"]
    ok = P["sc_mean_m"].notna()
    x = P.loc[ok, "bulk_mean_m_d45"].to_numpy()
    # Gate B used the pooled-over-days bulk histogram; rebuild it for the plot
    hp = P.loc[ok, ["frac_m%d" % j for j in range(1, NSITE + 1)]].to_numpy()
    x = (hp * np.arange(1, NSITE + 1)).sum(axis=1)
    y = P.loc[ok, "sc_mean_m"].to_numpy()
    lo, hi = min(x.min(), y.min()) - 0.06, max(x.max(), y.max()) + 0.06
    ax.plot([lo, hi], [lo, hi], color=CG, lw=1.4, ls="--", zorder=2, label="identity")
    ax.scatter(x, y, s=16, color=CS, alpha=0.65, lw=0, zorder=3)
    b, a0 = np.polyfit(x, y, 1)
    ax.plot(np.array([lo, hi]), b * np.array([lo, hi]) + a0, color=CS, lw=2.0, zorder=4,
            label="fit, slope %.2f" % b)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("bulk gDNA mean capacity per tape (sites)")
    ax.set_ylabel("single-cell cDNA mean capacity per tape (sites)")
    ax.set_title("(b)  Gate B — the two assays barely agree  ⇒ FAIL", loc="left", fontsize=11.5, weight="bold")
    ax.legend(fontsize=8.5, loc="upper left", framealpha=0.92)
    ax.text(0.985, 0.045,
            "Pearson $r$ = %.2f  (threshold 0.50)\nmeans %.2f bulk vs %.2f single cell"
            % (gB["pearson_r"], gB["bulk_mean_cap"], gB["sc_mean_cap"]),
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5)

    # ---------------------------------------------------------------- (c) variance shares
    ax = fig.add_subplot(gs[1, 0])
    labs, between, within, notes = [], [], [], []
    for d in GOOD_DAYS:
        v = J["P1_bulk"]["day%d" % d]
        labs.append("bulk d%d" % d); between.append(v["R2_tape"]); within.append(1 - v["R2_tape"])
        notes.append("%.3f" % v["R2_tape"])
    yy = np.arange(len(labs))
    ax.barh(yy, between, color=CB, label="between tapes  (tape identity)")
    ax.barh(yy, within, left=between, color="#d9d9d9", label="within a tape  (molecule to molecule)")
    for i, (b_, n_) in enumerate(zip(between, notes)):
        ax.text(b_ + 0.015, i, r"$R^2_{\rm tape}$ = " + n_, va="center", fontsize=9, color=CB, weight="bold")
    ceil = np.mean([J["P1_bulk"]["day%d" % d]["reliability_ceiling_SB"] for d in GOOD_DAYS])
    ax.axvline(ceil, color="#1a9850", lw=1.6, ls="--")
    ax.text(ceil - 0.015, -0.56, "reliability ceiling %.2f\n(what $R^2$ could reach)" % ceil,
            ha="right", va="center", fontsize=8.5, color="#1a9850")
    ax.set_yticks(yy); ax.set_yticklabels(labs); ax.set_ylim(2.6, -0.95)
    ax.set_xlim(0, 1.0); ax.set_xlabel(r"share of Var($m$)   (total Var $\approx$ 0.85 sites$^2$)")
    ax.set_title("(c)  Knowing which tape it is tells you almost nothing", loc="left",
                 fontsize=11.5, weight="bold")
    ax.legend(fontsize=8.5, loc="lower right", framealpha=0.95)
    ax.text(0.5, -0.215,
            "Reading rule: 0 = tape identity tells you nothing about array length;  1 = capacity is a fixed per-tape constant.",
            transform=ax.transAxes, ha="center", va="top", fontsize=8.5, style="italic", color="#333333")

    # ---------------------------------------------------------------- (d) all 166 length distributions
    ax = fig.add_subplot(gs[1, 1])
    jj = np.arange(1, NSITE + 1)
    H = P[["frac_m%d" % j for j in jj]].to_numpy()
    cop = P["k6_missrate"] > P["k6_missrate"].median()
    for i in range(len(P)):
        ax.plot(jj, H[i], color=(CS if cop.iloc[i] else CB), alpha=0.16, lw=0.9, zorder=2)
    ax.plot(jj, H.mean(axis=0), color="black", lw=2.6, zorder=5, label="mean over %d tapes" % len(P))
    ax.plot([], [], color=CB, lw=1.4, label="low K6 copy rate")
    ax.plot([], [], color=CS, lw=1.4, label="high K6 copy rate")
    ax.annotate("mode at 6\n%.0f%% of reads" % (100 * H[:, 5].mean()), xy=(6, H[:, 5].mean()),
                xytext=(5.0, 0.60), fontsize=8.5, ha="center",
                arrowprops=dict(arrowstyle="->", lw=1.0, color="black"))
    ax.annotate("second mode at exactly 4\nin %d / %d tapes" % (J["P3_bimodality"]["n_bimodal"], len(P)),
                xy=(4, H[:, 3].mean()), xytext=(2.5, 0.40), fontsize=8.5, ha="center",
                arrowprops=dict(arrowstyle="->", lw=1.0, color="black"))
    ax.set_xticks(jj); ax.set_xlabel("array length $m$ = sites physically present")
    ax.set_ylabel("share of reads")
    ax.set_ylim(0, 0.72)
    ax.set_title("(d)  Every tape carries the same length mixture", loc="left", fontsize=11.5, weight="bold")
    ax.legend(fontsize=8.5, loc="upper left", framealpha=0.95)

    fig.suptitle("Step 1B′ — array capacity is NOT a fixed property of the TargetBC",
                 fontsize=14.5, weight="bold", x=0.075, ha="left", y=0.972)
    fig.text(0.075, 0.936,
             "Bulk in-vitro gDNA, days 17/38/45, %d tapes.  Length is independent of depth (a), so the mixture is real — but it is the "
             "SAME mixture in every tape (c, d),\nand bulk and single cell disagree about which tapes are long (b).  "
             r"⇒ a per-molecule process, not a per-tape constant: $S_3$ = 0.391 stays APPROXIMATE." % len(P),
             fontsize=9.3, ha="left", va="top", color="#333333")

    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, "q0_1Bp_capacity_identity.png")
    fig.savefig(out, dpi=170)
    print("wrote", os.path.abspath(out))


if __name__ == "__main__":
    main()
