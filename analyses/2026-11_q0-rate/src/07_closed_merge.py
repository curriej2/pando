"""Q0 Step 1M, merge: Table A per arm, matched-tape Delta_z, modal closure depth, capture guard, figure.
Proposal approved 2026-11-04 (notes/q0_draft.md).  Reading rules (pre-set):
  p_10 = P/(P+C) at day 10:  < 0.1 => (3) write-coupled truncation decisive;  > 0.5 => (1) short arrays decisive;
  between => mixture.
  Delta_z = s_z,45 - s_z,10 (pct points; s = (P+C)/(O+F+C+P); mice pooled; tapes with >= 50 edited entries both
  days):  median >= 10 pts AND >= 80% of tapes above the line => (3) decisive;  no-effect value 0.
  Capture guard: closed share C/(O+C+P) by rank quintile of cell total tape UMIs, per arm; passes if it does
  not fall with capture.
  Abandon: five states cover < 95% of kept entries, or day-10 P + C < 2,000.
Writes results/closed_summary.json and figures/q0_step1M_closed_tapes.png.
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
FIG = os.path.join(HERE, "..", "figures", "q0_step1M_closed_tapes.png")
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
MICE = ["Mouse1", "Mouse2", "Mouse3"]
INK, MUTED, FAINT, SURF, ACC = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb", "#2a78d6"
MIN_ED, MIN_C = 50, 20


def main():
    js = {a: json.load(open(os.path.join(RES, f"closed_{a}.json"))) for a, _ in ARMS}
    pt = {a: pd.read_csv(os.path.join(RES, f"closed_pertape_{a}.tsv.gz"), sep="\t").set_index("tape")
          for a, _ in ARMS}

    tableA, coverage = [], {}
    for a, day in ARMS:
        sc = js[a]["state_counts"]
        kept = js[a]["kept_nonrt_junkfree"]
        five = sum(sc[s] for s in ("U", "O", "F", "C", "P"))
        coverage[a] = five / kept
        sub = sc["O"] + sc["C"] + sc["P"]
        tableA.append({"arm": a, "day": day, "sub_full_edited": sub,
                       "C_pct": 100 * sc["C"] / sub, "P_pct": 100 * sc["P"] / sub, "O_pct": 100 * sc["O"] / sub,
                       "p": sc["P"] / (sc["P"] + sc["C"]), "P": sc["P"], "C": sc["C"],
                       "unedited": sc["U"], "unedited_m_lt6_pct": 100 * js[a]["U_m_lt6"] / max(sc["U"], 1),
                       "F_pct_of_edited": 100 * sc["F"] / (sub + sc["F"]),
                       "X_pct_of_kept": 100 * sc["X"] / kept,
                       "C_by_depth": js[a]["C_by_depth"], "P_by_m_d": js[a]["P_by_m_d"],
                       "capture_quintiles_closed_share": {k: v["closed_share"]
                                                          for k, v in js[a]["capture_quintiles"].items()}})
    abandon = (min(coverage.values()) < 0.95) or (tableA[0]["P"] + tableA[0]["C"] < 2000)
    p10 = tableA[0]["p"]
    p_verdict = "(3) decisive" if p10 < 0.1 else "(1) decisive" if p10 > 0.5 else "mixture"

    def s_of(df):
        ed = df[["O", "F", "C", "P"]].sum(axis=1)
        return (df["P"] + df["C"]) / ed.replace(0, np.nan), ed
    s10, ed10 = s_of(pt["Initial"])
    mice = sum(pt[a][["U", "O", "F", "C", "P", "X"] + [f"C_d{d}" for d in range(2, 6)]] for a in MICE)
    s45, ed45 = s_of(mice)
    ok = (ed10 >= MIN_ED) & (ed45 >= MIN_ED)
    delta = 100 * (s45 - s10)[ok]
    frac_above = float((delta > 0).mean())
    med_delta = float(delta.median())
    d_verdict = ("(3) decisive" if med_delta >= 10 and frac_above >= 0.8 else
                 "no effect" if abs(med_delta) < 1 else "intermediate")
    cd = [f"C_d{d}" for d in range(2, 6)]
    m10 = pt["Initial"][cd]
    m45 = mice[cd]
    okc = (m10.sum(axis=1) >= MIN_C) & (m45.sum(axis=1) >= MIN_C)
    mode10 = m10[okc].to_numpy().argmax(axis=1) + 2
    mode45 = m45[okc].to_numpy().argmax(axis=1) + 2
    out = {
        "abandon": bool(abandon), "coverage_five_states": coverage,
        "tableA": tableA, "p_day10": p10, "p_verdict": p_verdict,
        "delta": {"tapes": int(ok.sum()), "median_pts": med_delta, "q25": float(delta.quantile(0.25)),
                  "q75": float(delta.quantile(0.75)), "frac_above_line": frac_above, "verdict": d_verdict,
                  "s10_median": float(s10[ok].median()), "s45_median": float(s45[ok].median()),
                  "spearman_s10_s45": float(pd.Series(s10[ok]).corr(pd.Series(s45[ok]), method="spearman"))},
        "modal_closure_depth": {"tapes": int(okc.sum()), "same": int((mode10 == mode45).sum()),
                                "deeper_at_45": int((mode45 > mode10).sum()),
                                "shallower_at_45": int((mode45 < mode10).sum()),
                                "mode10_counts": {str(v): int((mode10 == v).sum()) for v in range(2, 6)},
                                "mode45_counts": {str(v): int((mode45 == v).sum()) for v in range(2, 6)}},
    }
    json.dump(out, open(os.path.join(RES, "closed_summary.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "tableA"}, indent=1))
    for r in tableA:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})

    fig = plt.figure(figsize=(13, 5.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    ax = fig.add_axes([0.07, 0.13, 0.38, 0.68])
    ax.scatter(100 * s10[ok], 100 * s45[ok], s=14, color=ACC, alpha=0.8, zorder=3)
    ax.plot([0, 100], [0, 100], color=FAINT, lw=1)
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    ax.set_xlabel("day 10 (Initial): % of edited entries on a short array, s", fontsize=9)
    ax.set_ylabel("day 45 (mice pooled): same tape", fontsize=9)
    ax.text(3, 94, f"{ok.sum()} tapes matched by TargetBC\nmedian Δ = {med_delta:+.1f} pts; "
            f"{100 * frac_above:.0f}% above the line", fontsize=8, color=INK, va="top")
    ax.text(70, 64, "no change\n(short from the start)", fontsize=7.5, color=MUTED, rotation=45)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    fig.text(0.07, 0.88, "a   Short-array share per tape, day 10 vs day 45", fontsize=10.5, weight="bold",
             color=INK)

    axb = fig.add_axes([0.57, 0.13, 0.38, 0.68])
    rng = np.random.default_rng(0)
    axb.scatter(mode10 + rng.uniform(-0.2, 0.2, mode10.size), mode45 + rng.uniform(-0.2, 0.2, mode45.size),
                s=14, color=ACC, alpha=0.8, zorder=3)
    axb.plot([1.5, 5.5], [1.5, 5.5], color=FAINT, lw=1)
    axb.set_xticks([2, 3, 4, 5]); axb.set_yticks([2, 3, 4, 5])
    axb.set_xlim(1.5, 5.5); axb.set_ylim(1.5, 5.5)
    axb.set_xlabel("day 10: most common closure depth (sites)", fontsize=9)
    axb.set_ylabel("day 45: same tape", fontsize=9)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.tick_params(labelsize=8)
    fig.text(0.57, 0.88, f"b   Closure depth per tape (≥ {MIN_C} closed entries both days)",
             fontsize=10.5, weight="bold", color=INK)
    fig.text(0.07, 0.955, "Step 1M: are short tapes short from the start, or made short by editing?",
             fontsize=13, weight="bold", color=INK)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
