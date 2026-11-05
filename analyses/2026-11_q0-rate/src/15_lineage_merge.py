"""Q0 Step 1D'', merge: Tables D'1 / D'2 and Fig D' (approved 2026-11-05).
Reading rules (pre-set): unrelated >= 50% => mostly contamination; related + private >= 50% AND lineage excess
>= 10 pts => mostly lineage-borne; partner-clone excess >= 2 pts => doublets present.  Abandon: any capture with
clone-mate sensitivity < 50% or random-pair gap share (0.05 <= kappa < 0.5) > 5%.
Writes results/lineage2_summary.json and figures/q0_step1D2_lineage.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_step1D2_lineage.png")
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
KB = np.linspace(0, 1, 41); KC = 0.5 * (KB[1:] + KB[:-1])
CCOL = {"related": "#2a78d6", "private": "#8fb3de", "unrelated": "#c0392b"}


def main():
    js = {a: json.load(open(os.path.join(RES, f"lineage2_{a}.json"))) for a, _ in ARMS}
    T1, T2 = [], []
    for a, day in ARMS:
        j = js[a]; L = j["lineage"]; C = j["calibration"]
        rp = L["classes"]["related"] + L["classes"]["private"]
        verdict = ("contamination" if L["classes"]["unrelated"] >= 0.5 else
                   "lineage-borne" if rp >= 0.5 and L["lineage_excess_pts"] >= 10 else "split")
        T1.append({"arm": a, "day": day, "deep_flagged": L["deep_flagged"],
                   "deep_share_of_flagged_pct": 100 * L["deep_flagged"] / max(L["flagged"], 1),
                   "p2": j["p2_clone_weighted"], "p2_cell": j["p2_cell_weighted"],
                   "kappa_thr_n100": j["kappa_threshold_at_n"].get("100"),
                   "sensitivity_min_pct": 100 * min(c["clone_mate_sensitivity"] for c in C.values()
                                                    if c["clone_mate_sensitivity"] is not None),
                   "gap_max_pct": 100 * max(c["gap_share"] for c in C.values()),
                   "related_pct": 100 * L["classes"]["related"], "null_related_pct": 100 * L["null_related"],
                   "lineage_excess_pts": L["lineage_excess_pts"], "unrelated_pct": 100 * L["classes"]["unrelated"],
                   "private_pct": 100 * L["classes"]["private"],
                   "related_diff_clonalbc_pct": None if L["related_with_different_clonalbc"] is None
                   else 100 * L["related_with_different_clonalbc"],
                   "median_abund_unrel": L["median_abundance_unrelated"],
                   "median_abund_rel": L["median_abundance_related"], "verdict": verdict})
        Pt = j["partner"]
        T2.append({"arm": a, "high_g_cells": Pt.get("high_g_cells", 0),
                   "obs_pct": None if not Pt.get("high_g_cells") else 100 * Pt["obs_share_above"],
                   "null_pct": None if not Pt.get("high_g_cells") else 100 * Pt["null_share_above"],
                   "excess_pts": Pt.get("excess_pts"), "top_partner_own_clone_pct":
                   None if not Pt.get("high_g_cells") else 100 * Pt["top_partner_is_own_clone"],
                   "verdict": "doublets present" if (Pt.get("excess_pts") or 0) >= 2 else "no"})
    abandon = sorted({c for a, _ in ARMS for c in js[a]["abandon_captures"]})
    out = {"abandon_captures": abandon, "T1": T1, "T2": T2}
    json.dump(out, open(os.path.join(RES, "lineage2_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

    fig = plt.figure(figsize=(18, 8.4), dpi=200); fig.patch.set_facecolor(SURF)
    for i, (a, day) in enumerate(ARMS):
        ax = fig.add_axes([0.04 + i * 0.19, 0.56, 0.16, 0.3])
        C = js[a]["calibration"]
        hr = sum(np.array(c["hist_random"], float) for c in C.values())
        hs = sum(np.array(c["hist_stranger_binomial"], float) for c in C.values())
        hc = sum(np.array(c["hist_clonemate"], float) for c in C.values() if c["hist_clonemate"])
        hm = np.array(js[a]["lineage"]["hist_matched_kappa"], float)
        for h, col, lab, ls in ((hr, MUTED, "random pairs", "-"), (hs, INK, "strangers (Binomial)", ":"),
                                (hc, "#2a78d6", "clone-mates", "-"), (hm, "#c0392b", "flagged matches", "-")):
            if np.sum(h) > 0:
                ax.plot(KC, np.maximum(h / h.sum(), 1e-6), color=col, ls=ls, lw=1.5, label=lab)
        thr = js[a]["kappa_threshold_at_n"].get("100")
        if thr:
            ax.axvline(thr, color=FAINT, lw=1)
        ax.set_yscale("log"); ax.set_ylim(1e-5, 1.5)
        ax.set_title(f"{a} · day {day}", fontsize=9, color=INK)
        ax.set_xlabel("κ (share of co-observed tapes with identical first two inserts)", fontsize=7)
        ax.tick_params(labelsize=7)
        if i == 0:
            ax.set_ylabel("share of pairs", fontsize=8); ax.legend(fontsize=6.5, frameon=False, loc="upper center")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.text(0.04, 0.92, "a   Kinship from the other tapes: strangers sit at κ ≈ 0, relatives near 1 "
             "(grey line = threshold at 100 co-observed tapes)", fontsize=10.5, weight="bold", color=INK)

    ax = fig.add_axes([0.04, 0.08, 0.42, 0.33])
    x = np.arange(len(ARMS)); bottom = np.zeros(len(ARMS))
    for k in ("related", "private", "unrelated"):
        v = np.array([r[k + "_pct"] for r in T1])
        ax.bar(x, v, bottom=bottom, color=CCOL[k], width=0.6, label=k, edgecolor="white")
        for xi, (b, vi) in enumerate(zip(bottom, v)):
            if vi >= 5:
                ax.text(xi, b + vi / 2, f"{vi:.0f}", ha="center", va="center", fontsize=8,
                        color="white" if k != "private" else INK)
        bottom += v
    for xi, r in enumerate(T1):
        ax.plot([xi - 0.3, xi + 0.3], [r["null_related_pct"]] * 2, color=INK, lw=2, ls="--")
    ax.plot([], [], color=INK, lw=2, ls="--", label="related expected by chance (null)")
    ax.set_xticks(x); ax.set_xticklabels([f"{a}\nday {d}" for a, d in ARMS], fontsize=8)
    ax.set_ylabel("% of deep flagged entries", fontsize=8.5); ax.set_ylim(0, 100)
    ax.legend(fontsize=7.5, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.text(0.04, 0.44, "b   Where does the second molecule's structure appear as another cell's top?", fontsize=10.5,
             weight="bold", color=INK)

    ax = fig.add_axes([0.62, 0.08, 0.34, 0.33])
    for (a, day), col in zip(ARMS, ["#8fb3de", "#2a78d6", "#5a5a56", "#104281", "#c0392b"]):
        Pt = js[a]["partner"]
        if not Pt.get("high_g_cells"):
            continue
        o = np.array(Pt["hist_obs"], float); n = np.array(Pt["hist_null_per_perm"], float)
        ax.plot(KC, np.cumsum(o[::-1])[::-1] / o.sum(), color=col, lw=1.8, label=f"{a} (n={Pt['high_g_cells']})")
        ax.plot(KC, np.cumsum(n[::-1])[::-1] / n.sum(), color=col, lw=1, ls="--")
    ax.set_xlabel("ω = largest share of a cell's second molecules matching one clone", fontsize=8.5)
    ax.set_ylabel("share of high-g cells with ω ≥ x (dashed = null)", fontsize=8.5)
    ax.legend(fontsize=7, frameon=False); ax.tick_params(labelsize=7.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.text(0.62, 0.44, "c   Doublets? One partner lineage behind a cell's second molecules", fontsize=10.5,
             weight="bold", color=INK)
    fig.text(0.04, 0.965, "Step 1D″: are second molecules from the cell's own lineage or from contamination?",
             fontsize=12.5, weight="bold", color=INK)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
