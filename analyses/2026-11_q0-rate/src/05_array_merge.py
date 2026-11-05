"""Q0 Step 1N, merge: Table A (array length classes), Table B (dead-end signature by arm), the
abandon check, and the two-panel figure.  Proposal approved 2026-11-04 (notes/q0_draft.md).

Array length:  N_hat_z = mode of monomer_num over junk-free, non-read-through entries (all arms pooled);
pi_z = share of those entries at the mode.  'fixed' iff pooled pi_z >= 0.9 AND, in every arm with >= 50
junk-free entries on that tape, the arm mode equals N_hat_z with arm pi >= 0.9; otherwise 'mixed'.
ABANDON iff fewer than 80% of tapes have pooled pi_z >= 0.9.
Dead ends:  b_T = terminal junk / contiguous edited non-RT entries (%; a per-site rate, one terminal site
per entry);  b_I = interior junk sites / interior non-empty sites (%).  Reading rule (pre-set): decisive iff
day-45 b_T - b_I >= 5 points AND rising with day; marginal 1-5 points.
Writes results/array_summary.json (aggregates only) and figures/q0_step1N_array_length.png.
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
FIG = os.path.join(HERE, "..", "figures", "q0_step1N_array_length.png")
CLOCK = os.path.join(HERE, "..", "..", "2026-10_likelihood-engine", "results", "tape_clock_pertape.tsv.gz")
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
MICE = ["Mouse1", "Mouse2", "Mouse3"]
MCOLS = [f"m{v}" for v in range(1, 13)]
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
DAYCOL = {10: "#8fb3de", 24: "#2a78d6", 45: "#104281"}
MIN_ARM = 50


def main():
    pt = {a: pd.read_csv(os.path.join(RES, f"array_pertape_{a}.tsv.gz"), sep="\t").set_index("tape")
          for a, _ in ARMS}
    js = {a: json.load(open(os.path.join(RES, f"array_{a}.json"))) for a, _ in ARMS}
    tapes = pt["Initial"].index
    for a, _ in ARMS:
        assert list(pt[a].index) == list(tapes), f"tape order differs in {a}"

    # ---------------- array length ----------------
    M = sum(pt[a][MCOLS].to_numpy() for a, _ in ARMS)               # tapes x 12
    tot = M.sum(axis=1)
    Nhat = M.argmax(axis=1) + 1
    pi = M.max(axis=1) / np.maximum(tot, 1)
    fixed = pi >= 0.9
    arm_detail = {}
    for a, _ in ARMS:
        Ma = pt[a][MCOLS].to_numpy()
        ta = Ma.sum(axis=1)
        ma = Ma.argmax(axis=1) + 1
        pa = Ma.max(axis=1) / np.maximum(ta, 1)
        ok = ta >= MIN_ARM
        bad = ok & ((ma != Nhat) | (pa < 0.9))
        fixed &= ~bad
        arm_detail[a] = {"tapes_with_ge50": int(ok.sum()), "tapes_disagreeing": int(bad.sum())}
    share_pi90 = float((pi >= 0.9).mean())
    abandon = share_pi90 < 0.8

    clock = pd.read_csv(CLOCK, sep="\t").set_index("tape").reindex(tapes)
    ed45 = sum(pt[a]["edited_all"] for a in MICE).to_numpy()
    cls = np.where(~fixed, "mixed", np.where(Nhat <= 4, "<=4", np.where(Nhat == 5, "5",
                                                                     np.where(Nhat == 6, "6", ">=7"))))
    tableA = []
    for c in ["<=4", "5", "6", ">=7", "mixed"]:
        k = cls == c
        tableA.append({"class": c, "tapes": int(k.sum()),
                       "pct_day45_edited_entries": float(100 * ed45[k].sum() / ed45.sum()),
                       "median_mu_mice_day45": float(np.median(clock["mu_Mice"].to_numpy()[k])) if k.any()
                       else None})
    wmean_N_fixed = float((Nhat[fixed] * ed45[fixed]).sum() / ed45[fixed].sum())
    wmean_N_all = float((Nhat * ed45).sum() / ed45.sum())
    pct_short = float(100 * ed45[(Nhat < 6)].sum() / ed45.sum())
    pct_short_fixed = float(100 * ed45[fixed & (Nhat < 6)].sum() / ed45.sum())

    # ---------------- dead ends ----------------
    tableB = []
    for a, day in ARMS:
        j = js[a]
        p = pt[a]
        bT = 100 * j["term_junk"] / j["contig_edited_nonrt"]
        bI = 100 * j["int_junk"] / j["int_sites"]
        okz = p["contig_edited_nonrt"] >= MIN_ARM
        bT_z = 100 * p.loc[okz, "term_junk"] / p.loc[okz, "contig_edited_nonrt"]
        tableB.append({"arm": a, "day": day, "entries_parsed": j["entries_parsed"],
                       "edited_entries": j["edited"], "b_T_pct": bT, "b_I_per_site_pct": bI,
                       "b_T_minus_b_I_pts": bT - bI, "b_T_median_over_tapes_pct": float(bT_z.median()),
                       "read_through_pct_of_entries": 100 * j["rt"] / j["entries_parsed"],
                       "junk_after_hole_pct_of_edited_nonrt": 100 * j["after_hole_junk"] / j["edited_nonrt"],
                       "junk_length_classes": j["junk_length_classes"],
                       "unparsed_dropped": j["entries_unparsed_dropped"]})
    gaps45 = [r["b_T_minus_b_I_pts"] for r in tableB if r["day"] == 45]
    bT_by_day = {d: float(np.mean([r["b_T_pct"] for r in tableB if r["day"] == d])) for d in (10, 24, 45)}
    rising = bT_by_day[10] < bT_by_day[24] < bT_by_day[45]
    g = float(np.mean(gaps45))
    deadend_verdict = ("decisive" if g >= 5 and rising else "marginal" if g >= 1 else "no effect")

    short_verdict = ("decisive" if pct_short_fixed >= 5 else "marginal" if pct_short_fixed >= 1 else "no effect")
    out = {
        "abandon_check": {"share_tapes_pi_ge_0.9": share_pi90, "threshold": 0.8, "abandon": bool(abandon)},
        "arm_consistency": arm_detail,
        "tableA": tableA,
        "entry_weighted_mean_Nhat_fixed_tapes": wmean_N_fixed,
        "entry_weighted_mean_Nhat_all_tapes": wmean_N_all,
        "pct_day45_edited_on_Nhat_lt6_all": pct_short,
        "pct_day45_edited_on_Nhat_lt6_fixed": pct_short_fixed,
        "short_array_verdict": short_verdict,
        "Nhat_counts": {str(v): int((Nhat == v).sum()) for v in sorted(set(Nhat.tolist()))},
        "pi_quantiles": {q: float(np.quantile(pi, float(q))) for q in ("0.05", "0.25", "0.5")},
        "tableB": tableB,
        "b_T_mean_by_day": bT_by_day, "b_T_rising_with_day": bool(rising),
        "day45_mean_gap_pts": g, "deadend_verdict": deadend_verdict,
    }
    json.dump(out, open(os.path.join(RES, "array_summary.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "tableB"}, indent=1))
    for r in tableB:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()
               if k != "junk_length_classes"})

    # ---------------- figure ----------------
    fig = plt.figure(figsize=(14, 5.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    ax = fig.add_axes([0.06, 0.13, 0.38, 0.68])
    vals = sorted(set(Nhat.tolist()) | {4, 5, 6, 7})
    for v in vals:
        k = Nhat == v
        jit = np.linspace(-0.25, 0.25, max(k.sum(), 1))
        ax.scatter(v + jit[:k.sum()], pi[k], s=14, color=np.where(fixed[k], INK, "#d0602e"), alpha=0.75,
                   zorder=3)
        ax.text(v, 1.035, f"{k.sum()}", ha="center", fontsize=8, color=INK)
    ax.axhline(0.9, color=FAINT, lw=1)
    ax.text(vals[0] - 0.45, 0.905, "π = 0.9", fontsize=7.5, color=MUTED, va="bottom")
    ax.set_xticks(vals)
    ax.set_xlim(vals[0] - 0.6, vals[-1] + 0.6)
    ax.set_ylim(max(0, pi.min() - 0.05), 1.06)
    ax.set_xlabel("array length N̂_z (sites; mode of monomer_num, junk-free entries)", fontsize=9)
    ax.set_ylabel("π_z  (share of entries at the mode)", fontsize=9)
    ax.scatter([], [], s=14, color=INK, label="fixed (π ≥ 0.9 pooled and in every arm)")
    ax.scatter([], [], s=14, color="#d0602e", label="mixed")
    ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    fig.text(0.06, 0.88, "a   Array length per tape (166 tapes; count above each column)", fontsize=10.5,
             weight="bold", color=INK)

    axb = fig.add_axes([0.55, 0.13, 0.42, 0.68])
    for a, day in ARMS:
        p = pt[a]
        okz = p["contig_edited_nonrt"] >= MIN_ARM
        axb.scatter(p.loc[okz, "mean_depth_edited_nonrt"],
                    100 * p.loc[okz, "term_junk"] / p.loc[okz, "contig_edited_nonrt"],
                    s=10, color=DAYCOL[day], alpha=0.7, label=None)
    for day, lab in ((10, "day 10 (Initial)"), (24, "day 24 (Subclone)"), (45, "day 45 (mice)")):
        axb.scatter([], [], s=14, color=DAYCOL[day], label=lab)
    for r in tableB:
        axb.axhline(r["b_I_per_site_pct"], color=DAYCOL[r["day"]], lw=0.8, ls=":")
    axb.plot([], [], color=MUTED, lw=0.8, ls=":", label="interior junk rate b_I, per arm")
    axb.set_yscale("symlog", linthresh=0.1)
    axb.set_xlabel("mean called depth of edited entries (sites)", fontsize=9)
    axb.set_ylabel("terminal junk b_T (% of edited entries)", fontsize=9)
    axb.legend(fontsize=7.5, frameon=False, loc="upper left")
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.tick_params(labelsize=8)
    fig.text(0.55, 0.88, "b   Junk in the last filled site, per tape × arm (≥ 50 entries)", fontsize=10.5,
             weight="bold", color=INK)
    fig.text(0.06, 0.955, "Step 1N: do all tapes have 6 sites, and do tapes stop accepting edits?",
             fontsize=13, weight="bold", color=INK)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
