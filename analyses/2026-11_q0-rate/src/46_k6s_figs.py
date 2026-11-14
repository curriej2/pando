"""Q0 K6-S figures + setting choice (approved with K6-S, reading points agreed 2026-11-13).  Reads results/k6s_<arm>.json.
Reading rule (as agreed): admissible = FC <= 1% in BOTH node-size columns (< 20 cells, >= 20 cells) in EVERY arm (finer bins descriptive);
choose the admissible setting with the highest MINIMUM overall Se across arms (same stratified design in every arm, so settings compare
fairly); ties -> fewer genuine entries lost.  Decisive iff the chosen setting has K4-shaped Se >= 0.95 in every arm; marginal if 0.80-0.95
or admissible only in some arms.  Blind-spot rate read as an upper bound (recurrence dominates).
Writes figures/q0_k6s_a_tradeoff.png, figures/q0_k6s_b_curves.png, results/k6s_summary.json.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = [a for a in (sys.argv[1:] or ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]) if os.path.exists(os.path.join(RES, f"k6s_{a}.json"))]
TIE_COL = {"gt": "#2a6fdb", "half": "#e07b39", "ge": "#3a9d5d"}
TIE_LAB = {"gt": "ties 0 (>)", "half": "ties ½", "ge": "ties 1 (≥)"}
MK = {2: "o", 3: "s"}
D = {a: json.load(open(os.path.join(RES, f"k6s_{a}.json"))) for a in ARMS}


def key(r):
    return (r["tie"], r["tau"], r["w_min"])


# ---- setting choice
sets = [key(r) for r in D[ARMS[0]]["per_setting"]]
table = []
for s in sets:
    rows = {a: next(r for r in D[a]["per_setting"] if key(r) == s) for a in ARMS}
    adm = all((rows[a].get("FC_small_lt20") or 0) <= 0.01 and (rows[a].get("FC_any_ge20") or 0) <= 0.01 for a in ARMS)
    adm_arms = [a for a in ARMS if (rows[a].get("FC_small_lt20") or 0) <= 0.01 and (rows[a].get("FC_any_ge20") or 0) <= 0.01]
    table.append({"setting": list(map(str, s)), "admissible_all": adm, "admissible_arms": adm_arms,
                  "min_Se": min(rows[a]["Se"] for a in ARMS), "min_Se_k4": min(rows[a]["Se_k4_shaped"] for a in ARMS),
                  "mean_lost_pct": float(np.mean([rows[a]["genuine_entries_lost_mean_pct"] for a in ARMS])),
                  "per_arm": {a: {"Se": rows[a]["Se"], "Se_k4": rows[a]["Se_k4_shaped"], "FC_lt20": rows[a].get("FC_small_lt20"),
                                  "FC_ge20": rows[a].get("FC_any_ge20"), "BS_pct": rows[a].get("BS_pct"),
                                  "lost_pct": rows[a]["genuine_entries_lost_mean_pct"],
                                  "minority_reported": rows[a]["losing_source_reported_mean"]} for a in ARMS}})
cand = [t for t in table if t["admissible_all"]]
choice = max(cand, key=lambda t: (round(t["min_Se"], 6), -t["mean_lost_pct"])) if cand else None
verdict = None
if choice:
    verdict = "decisive" if choice["min_Se_k4"] >= 0.95 else ("marginal" if choice["min_Se_k4"] >= 0.80 else "fails")
summary = {"arms": ARMS, "choice": choice, "verdict": verdict, "n_admissible_all": len(cand),
           "realism": {a: D[a]["realism"] for a in ARMS},
           "G": {a: {k: D[a][k] for k in ("G_pairs", "G_units", "G_scored", "G_agree_quartiles", "ABANDON_G_pairs_lt_50")} for a in ARMS},
           "table": table}
json.dump(summary, open(os.path.join(RES, "k6s_summary.json"), "w"), indent=1)

# ---- (a) trade-off: Se vs FC per setting, one panel per arm
fig, axes = plt.subplots(1, len(ARMS), figsize=(3.8 * len(ARMS), 3.8), squeeze=False)
for ax, a in zip(axes[0], ARMS):
    for r in D[a]["per_setting"]:
        fc = 100 * max(r.get("FC_small_lt20") or 0, r.get("FC_any_ge20") or 0)
        ax.scatter(fc, r["Se"], c=TIE_COL[r["tie"]], marker=MK[r["w_min"]], s=18 + 60 * r["tau"], alpha=0.85, edgecolor="white", lw=0.5)
    if choice:
        r = next(r for r in D[a]["per_setting"] if list(map(str, key(r))) == choice["setting"])
        ax.scatter(100 * max(r.get("FC_small_lt20") or 0, r.get("FC_any_ge20") or 0), r["Se"], s=160, facecolor="none", edgecolor="k", lw=1.2)
    ax.axvline(1.0, color="#c0392b", ls=":", lw=1)
    ax.set_title(f"{a}", fontsize=10)
    ax.set_xlabel("false conflicts, worse of the two size columns [% of merged units]", fontsize=8)
    ax.set_ylim(0, 1); ax.grid(alpha=0.25); ax.tick_params(labelsize=7)
axes[0][0].set_ylabel("copies caught, Se [share of transplants]", fontsize=8)
h = [plt.Line2D([], [], color=TIE_COL[t], marker="o", ls="", label=TIE_LAB[t]) for t in TIE_COL] + \
    [plt.Line2D([], [], color="#555", marker=MK[w], ls="", label=f"w_min = {w}") for w in MK] + \
    [plt.Line2D([], [], color="k", marker="o", mfc="none", ls="", ms=10, label="chosen setting")]
fig.legend(handles=h, loc="upper center", ncol=6, fontsize=8, frameon=False)
fig.text(0.5, 0.005, "Marker size grows with τ (0.05–0.20). Red dotted line = the 1% false-conflict limit. Ideal = top left.", ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.03, 1, 0.92))
fig.savefig(os.path.join(FIG, "q0_k6s_a_tradeoff.png"), dpi=150)
plt.close(fig)

# ---- (b) curves at the chosen setting: Se by co-detection, Se by host size, FC by size bins, blind spot by donor abundance
if choice:
    fig, axes = plt.subplots(1, 4, figsize=(17, 3.9))
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(ARMS)))
    for a, c in zip(ARMS, cols):
        r = next(r for r in D[a]["per_setting"] if list(map(str, key(r))) == choice["setting"])
        for ax, fld in ((axes[0], "Se_by_codet"), (axes[1], "Se_by_host_size")):
            labs = list(r[fld]); ys = [r[fld][k][0] for k in labs]
            ax.plot(range(len(labs)), ys, marker="o", color=c, label=a)
            ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, fontsize=7)
        lab3 = list(r["FC_by_sizes"]); axes[2].plot(range(len(lab3)), [100 * r["FC_by_sizes"][k][0] for k in lab3], marker="o", color=c, label=a)
        axes[2].set_xticks(range(len(lab3))); axes[2].set_xticklabels(lab3, fontsize=6, rotation=60)
        lab4 = list(r["BS_by_donor_abundance"]); axes[3].plot(range(len(lab4)), [r["BS_by_donor_abundance"][k][0] for k in lab4], marker="o", color=c, label=a)
        axes[3].set_xticks(range(len(lab4))); axes[3].set_xticklabels(lab4, fontsize=7, rotation=30)
    axes[0].set_xlabel("achieved co-detection (cells with both copies ÷ cells with either)"); axes[0].set_ylabel("copies caught, Se")
    axes[1].set_xlabel("host node size [cells]"); axes[1].set_ylabel("copies caught, Se")
    axes[2].set_xlabel("smaller | larger clone size [cells on the tape]"); axes[2].set_ylabel("false conflicts [% of merged units]")
    axes[2].axhline(1.0, color="#c0392b", ls=":", lw=1)
    axes[3].set_xlabel("donor clone's share of the shared captures' cells"); axes[3].set_ylabel("blind-spot rate [% of recipient cells]\n(upper bound: includes recurrence)")
    for ax in axes[:2]:
        ax.set_ylim(0, 1.02)
    for ax in axes:
        ax.grid(alpha=0.25)
    axes[0].legend(fontsize=8, frameon=False)
    fig.suptitle(f"K6-S at the chosen setting (ties {choice['setting'][0]}, τ {choice['setting'][1]}, w_min {choice['setting'][2]})", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(FIG, "q0_k6s_b_curves.png"), dpi=150)
    plt.close(fig)
print(json.dumps({"choice": choice["setting"] if choice else None, "verdict": verdict, "n_admissible_all": len(cand)}))
