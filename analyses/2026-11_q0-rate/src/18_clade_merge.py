"""Q0 Step 1C', merge: Table C1 (tiers), Table C2 (doublets), Fig C (approved 2026-11-05).
Reading rules (pre-set): Tier A ratio >= 2 in >= 50% of Tier A pairs => inherited from the clone founder.  Tier B
>= 50% of eligible pairs significant (Bonferroni) with copy-prefix ratio >= 2 => gains within clones too
(10-50% present but not dominant; < 10% not shown).  Abandon: a mouse with < 10 eligible Tier B pairs.
Writes results/clade2_summary.json, figures/q0_step1C_clades.png (aggregates only; the example tree shows no barcodes).
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_step1C_clades.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
ARMCOL = {"Mouse1": "#5a5a56", "Mouse2": "#104281", "Mouse3": "#c0392b", "Initial": "#8fb3de", "Subclone": "#2a78d6"}


def main(arms):
    js = {a: json.load(open(os.path.join(RES, f"clade2_{a}.json"))) for a in arms}
    pr = {a: pd.read_csv(os.path.join(RES, f"clade2_pairs_{a}.tsv.gz"), sep="\t") for a in arms}
    C1 = []
    for a in arms:
        j = js[a]
        fa = j["tierA_ratio_ge2_frac"]; fb = j["tierB_significant_frac"]
        C1.append({"arm": a, "pairs": j["pairs"], "tierA_pairs": j["tierA_pairs"],
                   "tierA_ratio_ge2_pct": None if fa is None else 100 * fa,
                   "tierA_cp_obs_vs_null_pct": [100 * j["tierA_median_cp_obs"], 100 * j["tierA_median_cp_null"]]
                   if j["tierA_pairs"] else None,
                   "tierA_verdict": "inherited from clone founder" if (fa or 0) >= 0.5 else "not shown",
                   "tierA_delta0_share": j["tierA_median_delta0_share"],
                   "tapes_tierA_in_ge3_clones": j["tapes_tierA_in_ge3_clones"],
                   "tierB_eligible": j["tierB_eligible"], "abandon": j["abandon_lt10_eligible"],
                   "tierB_sig_pct": None if fb is None else 100 * fb,
                   "tierB_sig_cp_ratio_ge2_pct": None if j["tierB_sig_cp_ratio_ge2_frac"] is None
                   else 100 * j["tierB_sig_cp_ratio_ge2_frac"],
                   "tierB_sig_median_clade_frac": j["tierB_sig_median_clade_frac"],
                   "tierB_verdict": ("gains within clones" if (fb or 0) >= 0.5 and (j["tierB_sig_cp_ratio_ge2_frac"] or 0) >= 0.5
                                     else "present, not dominant" if (fb or 0) >= 0.1 else "not shown"),
                   "doublets_called": j["doublets_called"], "doublet_rate_pct": 100 * j["doublet_rate"],
                   "cells": j["cells"]})
    out = {"C1": C1}
    json.dump(out, open(os.path.join(RES, "clade2_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

    fig = plt.figure(figsize=(18, 6.4), dpi=200); fig.patch.set_facecolor(SURF)
    # a: example tree
    ex = None
    for a in arms:
        p = os.path.join(RES, f"clade2_example_{a}.json")
        if os.path.exists(p):
            e = json.load(open(p))
            if ex is None or e["lambda_max"] > ex[1]["lambda_max"]:
                ex = (a, e)
    ax = fig.add_axes([0.03, 0.14, 0.36, 0.66])
    if ex:
        a, e = ex
        Z = np.array(e["Z"]); X = np.array(e["X"]); lv = set(e["clade_leaves"])
        dn = dendrogram(Z, no_labels=True, color_threshold=0, above_threshold_color=FAINT, ax=ax)
        order = dn["leaves"]; xs = np.arange(5, 10 * len(order), 10)
        for xpos, leaf in zip(xs, order):
            ax.scatter(xpos, -0.03, s=10, color="#c0392b" if X[leaf] else "#e4e3dc", clip_on=False, zorder=3)
            if leaf in lv:
                ax.plot([xpos - 5, xpos + 5], [-0.07, -0.07], color=INK, lw=2.5, clip_on=False)
        ax.set_ylim(-0.1, None)
        ax.set_ylabel("tree height (1 − κ, other tapes)", fontsize=8.5)
        ax.text(0.01, 0.97, f"{a}: one clone ({e['n']} cells) on one tape; red dot = carries a second molecule; "
                f"black bar = best clade", transform=ax.transAxes, fontsize=8, color=INK, va="top")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xticks([])
    fig.text(0.03, 0.88, "a   Worked example (strongest significant Tier B pair, ≤ 400 cells)", fontsize=10.5,
             weight="bold", color=INK)
    # b: Tier A copy-prefix sharing
    ax = fig.add_axes([0.45, 0.14, 0.23, 0.66])
    for a in arms:
        A = pr[a][pr[a]["tierA"]]
        ax.scatter(100 * A["cp_null"].clip(lower=0.1 / 100), 100 * A["cp_obs"].clip(lower=0.1 / 100), s=12,
                   color=ARMCOL[a], alpha=0.75, label=f"{a} ({len(A)} pairs)")
    lim = [0.1, 100]
    ax.plot(lim, lim, color=FAINT, lw=1); ax.plot(lim, [2 * x for x in lim], color=FAINT, lw=1, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("null: other clones, same tape (%)", fontsize=8.5)
    ax.set_ylabel("carriers within the clone (%)", fontsize=8.5)
    ax.legend(fontsize=7, frameon=False, loc="lower right"); ax.tick_params(labelsize=7.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.text(0.45, 0.88, "b   Tier A: do carriers share one copy? (copy-prefix\n      sharing; dashed = 2× null)",
             fontsize=10.5, weight="bold", color=INK)
    # c: Tier B p-values
    ax = fig.add_axes([0.75, 0.14, 0.22, 0.66])
    for i, a in enumerate(arms):
        B = pr[a][pr[a]["eligibleB"]]
        if not len(B):
            continue
        y = -np.log10(B["p"].to_numpy())
        ax.scatter(i + np.random.default_rng(0).uniform(-0.2, 0.2, len(y)), y, s=12, color=ARMCOL[a], alpha=0.8)
        ax.plot([i - 0.3, i + 0.3], [-np.log10(js[a]["tierB_bonferroni_p"])] * 2, color=INK, lw=1.5)
    ax.set_xticks(range(len(arms))); ax.set_xticklabels(arms, fontsize=8.5)
    ax.set_ylabel("−log10 p (20,000 shuffles; line = Bonferroni)", fontsize=8.5); ax.tick_params(labelsize=7.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.text(0.75, 0.88, "c   Tier B: subclade carriers\n      (eligible pairs: clone ≥ 80 cells, R_z > 0)",
             fontsize=10.5, weight="bold", color=INK)
    fig.text(0.03, 0.965, "Step 1C′: are second molecules inherited?  Tier A = clone-wide carriers (tree-free); "
             "Tier B = subclade carriers (tree from the other tapes)", fontsize=12, weight="bold", color=INK)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main(sys.argv[1:] or ["Mouse1", "Mouse2", "Mouse3"])
