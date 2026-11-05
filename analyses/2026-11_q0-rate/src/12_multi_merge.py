"""Q0 Step 1D, merge: Tables M1 / M2, parental-duplicate tapes, Fig D a-c.  Proposal approved 2026-11-05.
Reading rules (pre-set):
  prevalence (flagged / evaluable, u_A >= 3, phi >= 0.2): < 2% negligible, 2-10% marginal, > 10% must be modelled.
  Test D: doublets iff (obs - null share of cells above the null 99th pct) >= 2 pts AND Spearman(g, capture) > 0.
  Test K: inherited copies iff obs / null >= 2 (null = 0 in every permutation => reported as 'obs vs 0').
  Parental duplicates: tapes flagged in >= 30% of evaluable entries in every arm.
  Test S: |Delta_S| < 2 pts => Step 1M stands.   Abandon iff >= 50% of flagged entries have an other-clone match.
Writes results/multi_summary.json and figures/q0_step1D_multimolecule.png.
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
FIG = os.path.join(HERE, "..", "figures", "q0_step1D_multimolecule.png")
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
COLS = ["#8fb3de", "#2a78d6", "#5a5a56", "#104281", "#c0392b"]


def main():
    js = {a: json.load(open(os.path.join(RES, f"multi_{a}.json"))) for a, _ in ARMS}
    pt = {a: pd.read_csv(os.path.join(RES, f"multi_pertape_{a}.tsv.gz"), sep="\t").set_index("TargetBC")
          for a, _ in ARMS}
    M1, M2 = [], []
    for a, day in ARMS:
        j = js[a]
        p = 100 * j["flagged_frac"]
        g = [100 * v for v in j["grid_flagged_frac"].values()]
        M1.append({"arm": a, "day": day, "evaluable": j["evaluable"], "flagged_pct": p,
                   "grid_min_pct": min(g), "grid_max_pct": max(g),
                   "verdict": "negligible" if p < 2 else "marginal" if p <= 10 else "must model",
                   "foreign_other_clone_pct": 100 * j["foreign_match"].get("other_clone", 0),
                   "foreign_same_clone_only_pct": 100 * j["foreign_match"].get("same_clone_only", 0),
                   "foreign_none_pct": 100 * j["foreign_match"].get("none", 0),
                   "length_distinct_only_pct": 100 * j["length_distinct_only_frac"],
                   "delta_S_pts": j["testS"]["delta_pts"],
                   "flagged_one_short_one_6site_pct": 100 * j["testS"]["flagged_one_short_one_6site"]})
        D, K = j["testD"], j["testK"]
        null0 = K["null"] == 0
        M2.append({"arm": a, "cells": D["cells_used"], "D_obs_pct": 100 * D["obs_share_above"],
                   "D_null_pct": 100 * D["null_share_above"], "D_excess_pts": D["excess_pts"],
                   "spearman_g_capture": D["spearman_g_capture"],
                   "D_verdict": "doublets" if D["excess_pts"] >= 2 and D["spearman_g_capture"] > 0 else "no",
                   "clones_ge20": K["clones_ge20"], "K_obs_pct": 100 * K["share_flags_in_h_ge_0.5_obs"],
                   "K_null_pct": 100 * K["null"], "K_ratio": None if null0 else K["ratio"],
                   "K_verdict": ("inherited copies" if (null0 and K["share_flags_in_h_ge_0.5_obs"] > 0) or
                                 (K["ratio"] or 0) >= 2 else "no")})
    abandon = any(r["foreign_other_clone_pct"] >= 50 for r in M1)
    rates = pd.DataFrame({a: pt[a]["flagged"] / pt[a]["evaluable"] for a, _ in ARMS})
    parental = rates.index[(rates >= 0.30).all(axis=1)].tolist()
    mice = sum(pt[a][["evaluable", "flagged"]] for a in ["Mouse1", "Mouse2", "Mouse3"])
    r45 = mice["flagged"] / mice["evaluable"]
    out = {"abandon": abandon, "M1": M1, "M2": M2, "parental_duplicate_tapes_n": len(parental),
           "per_tape_rate_quantiles_pct": {a: {q: float(100 * rates[a].quantile(q)) for q in (0.5, 0.9, 0.99)}
                                           for a, _ in ARMS},
           "tapes_ge10pct_any_arm": int((rates >= 0.10).any(axis=1).sum())}
    json.dump(out, open(os.path.join(RES, "multi_summary.json"), "w"), indent=1)
    # tape barcodes go to a gitignored sidecar (collaborator data; committed JSON carries counts only)
    json.dump({"parental_duplicate_tapes": parental}, open(os.path.join(RES, "multi_parental_tapes.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

    fig = plt.figure(figsize=(17, 5.6), dpi=200); fig.patch.set_facecolor(SURF)
    for i, ((a, day), col) in enumerate(zip(ARMS, COLS)):
        ax = fig.add_axes([0.04 + i * 0.086, 0.14, 0.074, 0.64])
        D = js[a]["testD"]
        b = np.array(D["hist_bins"]); c = 0.5 * (b[1:] + b[:-1])
        o = np.array(D["hist_obs"], float); nl = np.array(D["hist_null_per_perm"], float)
        ax.plot(o / o.sum(), c, color=col, lw=1.8, label="observed")
        ax.plot(nl / nl.sum(), c, color=INK, lw=1, ls="--", label="null")
        ax.axhline(D["null_q99"], color=FAINT, lw=0.8)
        ax.set_title(f"{a}\nday {day}", fontsize=8.5, color=INK)
        ax.set_xscale("log"); ax.tick_params(labelsize=7)
        ax.set_xlabel("share of cells", fontsize=7)
        if i == 0:
            ax.set_ylabel("g = flagged share of a cell's tapes", fontsize=8)
            ax.legend(fontsize=6.5, frameon=False, loc="upper right")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.text(0.04, 0.88, "a   Doublets? Per-cell flag share, observed vs null (flags shuffled across cells within "
             "clone × tape)", fontsize=10, weight="bold", color=INK)

    ax = fig.add_axes([0.5, 0.14, 0.2, 0.64])
    r10 = rates["Initial"]
    ok = (pt["Initial"]["evaluable"] >= 50) & (mice["evaluable"] >= 50)
    ax.scatter(100 * r10[ok], 100 * r45[ok], s=12, color="#2a78d6", alpha=0.8)
    lim = max(5, float(100 * max(r10[ok].max(), r45[ok].max())) * 1.1)
    ax.plot([0, lim], [0, lim], color=FAINT, lw=1)
    ax.axvline(30, color=FAINT, lw=0.8, ls=":"); ax.axhline(30, color=FAINT, lw=0.8, ls=":")
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel("day 10: % of entries flagged", fontsize=8.5); ax.set_ylabel("day 45 (mice pooled)", fontsize=8.5)
    ax.tick_params(labelsize=7.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.text(0.5, 0.88, "b   Per-tape flag rate (dotted = 30%)", fontsize=10, weight="bold", color=INK)

    ax = fig.add_axes([0.77, 0.14, 0.2, 0.64])
    for (a, day), col in zip(ARMS, COLS):
        q = js[a]["flag_by_capture_quintile"]
        ax.plot(range(1, 6), [100 * q[str(i)] for i in range(1, 6)], marker="o", color=col, lw=1.6,
                label=f"{a} (d{day})")
    ax.set_xticks(range(1, 6)); ax.set_xticklabels(["1\nlow", "2", "3", "4", "5\nhigh"], fontsize=7.5)
    ax.set_xlabel("cell capture quintile", fontsize=8.5); ax.set_ylabel("% of entries flagged", fontsize=8.5)
    ax.legend(fontsize=6.8, frameon=False)
    ax.tick_params(labelsize=7.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.text(0.77, 0.88, "c   Detection rises with capture", fontsize=10, weight="bold", color=INK)
    fig.text(0.04, 0.955, "Step 1D: how often does one cell × tape carry two distinct molecules?  Flag = an "
             "edit-distinct second molecule with ≥ 3 UMIs and ≥ 20% of the top two's UMIs", fontsize=12,
             weight="bold", color=INK)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
