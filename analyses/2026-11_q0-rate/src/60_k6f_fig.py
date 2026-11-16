"""Q0 K6-F figure (approved 2026-11-16).  Reads results/k6f_<arm>.json (src/59).  Writes figures/q0_k6f_fragmentation.png + results/k6f_summary.json.
(a) F (share of cells whose reported site-1 insert is held by < theta of the clone) against theta, one line per arm, clone x tapes >= 20 cells;
    markers = the three size strata at theta 0.5.
(b) Copy Test: share of copy flips removed by K6 (tau 0.05) by fragmentation class of the clone's two original tapes; unit counts on the bars.
(c) Remaining copy flips per 1,000 unit entries split into coin-flip cells (still hold the majority copy) and wrong-copy cells (only the minority copy).
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
ACOL = {"Initial": "#1f3b73", "Subclone": "#d62728", "Mouse1": "#3a9d5d", "Mouse2": "#9467bd", "Mouse3": "#e07b39"}
INK, MUTED = "#222222", "#666666"
CLS = ["clone-wide", "one fragmented", "both fragmented"]
CCOL = ["#2a6fdb", "#8fb2ee", "#cfdcf5"]
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})

D = {a: json.load(open(os.path.join(RES, f"k6f_{a}.json"))) for a in ARMS if os.path.exists(os.path.join(RES, f"k6f_{a}.json"))}
assert all(d["F2b_gate"]["PASS"] for d in D.values())
fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(17, 5.4), gridspec_kw={"width_ratios": [1, 1.5, 1]})
for i, (a, d) in enumerate(D.items()):
    th = d["thetas"]
    axA.plot(th, [d["F1"][str(t)]["all_n_ge20"]["F"] for t in th], "-o", color=ACOL[a], lw=1.6, ms=4,
             label=f"{a} ({d['F1']['0.5']['all_n_ge20']['clone_tapes']:,} clone × tapes)")
    for k, s in enumerate(["20-49", "50-99", ">=100"]):
        v = d["F1"]["0.5"][s]["F"]
        if v is not None:
            axA.scatter([0.5 + (k - 1) * 0.025], [v], marker=["v", "s", "^"][k], s=16, color=ACOL[a], zorder=3)
    f2 = d["F2"]
    for k, c in enumerate(CLS):
        r = f2[c]; x = i + (k - 1) * 0.27
        if r["share_removed"] is not None:
            axB.bar(x, r["share_removed"], width=0.25, color=CCOL[k], edgecolor="#2a6fdb", lw=0.6, label=c if i == 0 else None)
            axB.text(x, r["share_removed"] + 0.015, f"{r['units']}", ha="center", fontsize=5.8, color=MUTED, rotation=90)
    al = f2["all"]
    axC.bar(i, al["coin_per_1000"], color="#8e44ad", width=0.6, label="coin-flip cells (still hold the majority copy)" if i == 0 else None)
    axC.bar(i, al["wrong_per_1000"], bottom=al["coin_per_1000"], color="#f0b27a", width=0.6, label="wrong-copy cells (only the minority copy left)" if i == 0 else None)
    axC.text(i, al["coin_per_1000"] + al["wrong_per_1000"] + 2, f"{al['coin_per_1000'] + al['wrong_per_1000']:.0f}", ha="center", fontsize=7, weight="bold")
axA.set_xlabel("θ: an insert counts as clone-wide if held by ≥ θ of the clone's cells on this tape")
axA.set_ylabel("F = share of cells whose reported site-1 insert\nis NOT clone-wide (cell-weighted, clone × tapes ≥ 20 cells)")
axA.set_title("(a) How often site 1 is split across subclades", fontsize=9.5, weight="bold", loc="left")
axA.text(0.98, 0.5, "markers at θ 0.5:\n▼ 20-49, ■ 50-99, ▲ ≥ 100 cells\n(Initial has 1 clone × tape ≥ 100)", transform=axA.transAxes, fontsize=6.6, va="center", ha="right")
axA.legend(fontsize=6.5, frameon=False, loc="upper left"); axA.set_ylim(bottom=0); axA.spines[["top", "right"]].set_visible(False)
axB.set_xticks(range(len(D))); axB.set_xticklabels(list(D)); axB.set_ylim(0, 1.12)
axB.set_ylabel("share of copy flips removed by K6 (τ 0.05)\n(0 = none, 1 = all)")
axB.set_title("(b) Copy Test, by fragmentation of the clone's two original tapes", fontsize=9.5, weight="bold", loc="left")
axB.legend(title="class (fragmented = f ≥ 0.2 at θ 0.5)", fontsize=6.6, title_fontsize=6.6, frameon=False, loc="upper left", ncol=3)
axB.text(0.99, -0.13, "numbers on bars = Copy Test units", transform=axB.transAxes, ha="right", fontsize=6.5, color=MUTED)
axB.spines[["top", "right"]].set_visible(False)
axC.set_xticks(range(len(D))); axC.set_xticklabels(list(D)); axC.set_ylabel("copy flips left after K6, per 1,000 unit entries")
axC.set_title("(c) Which failure the remaining flips are", fontsize=9.5, weight="bold", loc="left")
axC.legend(fontsize=6.6, frameon=False, loc="upper right"); axC.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "q0_k6f_fragmentation.png"), dpi=170)
summ = {a: {"F_theta0.5_all": d["F1"]["0.5"]["all_n_ge20"]["F"], "F_theta0.5_strata": {s: d["F1"]["0.5"][s]["F"] for s in ["20-49", "50-99", ">=100"]},
            "F_theta0.3_0.7": [d["F1"]["0.3"]["all_n_ge20"]["F"], d["F1"]["0.7"]["all_n_ge20"]["F"]],
            "F2": d["F2"], "F2_host_ge20": d["F2_sensitivity_host_ge20"], "gate": d["F2b_gate"]} for a, d in D.items()}
json.dump(summ, open(os.path.join(RES, "k6f_summary.json"), "w"), indent=1)
for a, s in summ.items():
    print(a, "F0.5", round(s["F_theta0.5_all"], 3), {k: (round(v, 3) if v is not None else None) for k, v in s["F_theta0.5_strata"].items()},
          "| removed", {c: (s["F2"][c]["units"], round(s["F2"][c]["share_removed"], 2) if s["F2"][c]["share_removed"] is not None else None) for c in CLS},
          "| frag share of flips after", round(s["F2"]["fragmented_share_of_flips_after"], 2),
          "| coin/wrong per 1000", round(s["F2"]["all"]["coin_per_1000"], 1), round(s["F2"]["all"]["wrong_per_1000"], 1))
