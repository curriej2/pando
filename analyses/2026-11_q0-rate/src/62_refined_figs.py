"""Q0 Step 1c, Stage 2 (approved by Justin 2026-11-17; notes/q0_draft.md "PROPOSAL (2026-11-17): Step 1c, Stages 1-2"):
figures and tables only, NO FITS, from src/61's refined tables.  Both reports are read on IDENTICAL entries (non-doublet cells).

(a) Composition: % of edited entries (states O+P / C / F / X / J / R) under Park's report vs the refined report, per arm;
    writable sites left r = mean(m - d) over O+P, 0 for C and F (J, R, X excluded), sites/tape.
(b) Mark check: for tape z, day a in {10, 24, 45 (mice pooled)}, depth j in 1..4: s = % of OPEN entries (O or P) at depth j that are
    short (m < 6).  Delta = s(day 45) - s(day 10) (pts), also s(24) - s(10).  Eligible (z, j): >= 30 open entries from >= 5 labelled
    clones in both arms.  CIs: 1,000 resamples of clones within each arm (unlabelled cells their own unit; a ClonalBC is ONE unit
    across the three mice, since all mice were seeded from one pool).  Computed on refined AND Park reports.
    Reading rule (refined): |median Delta45-10| < 5 pts at every j -> consistent; >= 15 pts at any j with >= 80% of eligible tapes on
    the median's side -> violated (decisive, STOP); else marginal.  Prediction: the pooled j = 4 gap seen on Park's rows shrinks.
(c) Junk bookkeeping per arm; flagged tapes = junk >= 20% of a tape's edited Park entries in any arm, construct-type if >= 50% of its
    junk is one (site, string) pair in a flagged arm.  Reading: B > 10% of junk entries -> flag; D1 or D2 >= 1% of a day's entries ->
    raise before Stage 3; < 0.5% -> closed.
Writes results/refined_stage2.json (aggregates), figures/q0_1c_a_composition.png, figures/q0_1c_b_marks.png.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G analyses/2026-11_q0-rate/src/62_refined_figs.py
"""
import json
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
DAY = {"Initial": 10, "Subclone": 24, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45}
COMP = [("open", ["O", "P"]), ("closed short", ["C"]), ("full", ["F"]), ("long (m ≥ 7)", ["X"]),
        ("junk-censored", ["J"]), ("read-through", ["R"])]
EDITED = ["O", "P", "C", "F", "X", "J", "R"]
JS = [1, 2, 3, 4]
NB, SEED = 1000, 17112026 + 62
MIN_OPEN, MIN_CLONES = 30, 5
C_PARK, C_REF = "#2a78d6", "#eb6834"          # reference palette slots 1-2 (validated all-pairs)
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
USE = ["TargetBC", "CellID", "clone", "dbl", "p_state", "p_d", "p_m", "r_src", "r_state", "r_d", "r_m", "r_cen", "rare7",
       "place", "D1", "D2"]


def load(arm):
    t = pd.read_csv(os.path.join(RES, f"refined_{arm}.tsv.gz"), sep="\t", usecols=USE, keep_default_na=False,
                    dtype={"r_cen": str, "place": str})
    t["arm"] = arm
    return t


def composition(t, who):
    st, d, m = t[f"{who}_state"].to_numpy(), t[f"{who}_d"].to_numpy(), t[f"{who}_m"].to_numpy()
    ed = np.isin(st, EDITED)
    n = int(ed.sum())
    row = {"edited_entries": n}
    for lab, ss in COMP:
        row[lab] = float(100 * np.isin(st, ss).sum() / max(n, 1))
    op = np.isin(st, ["O", "P"]); cf = np.isin(st, ["C", "F"])
    row["sites_left"] = float(np.where(op, m - d, 0)[op | cf].mean()) if (op | cf).any() else None
    return row


# ------------------------------------------------------------------------------------------------- (b) mark check
def counts(t, who, unit_of):
    """per (unit, z, j): open, short."""
    st, d = t[f"{who}_state"].to_numpy(), t[f"{who}_d"].to_numpy()
    op = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 4)
    f = pd.DataFrame({"unit": unit_of[op], "z": t["TargetBC"].to_numpy()[op], "j": d[op],
                      "short": (st[op] == "P").astype(int), "lab": t["clone"].to_numpy()[op]})
    g = f.groupby(["unit", "z", "j"]).agg(open=("short", "size"), short=("short", "sum")).reset_index()
    nclon = f[f["lab"] != "__none__"].groupby(["z", "j"])["lab"].nunique()
    return g, nclon


def boot_s(g, zj_index, rng):
    """observed s per (z, j) and NB bootstrap replicates (resampling units)."""
    units, ui = np.unique(g["unit"].to_numpy(), return_inverse=True)
    col = zj_index.get_indexer(pd.MultiIndex.from_arrays([g["z"], g["j"]]))
    keep = col >= 0
    A_open = sp.csr_matrix((g["open"].to_numpy()[keep], (ui[keep], col[keep])), shape=(len(units), len(zj_index)))
    A_short = sp.csr_matrix((g["short"].to_numpy()[keep], (ui[keep], col[keep])), shape=(len(units), len(zj_index)))
    o_obs = np.asarray(A_open.sum(axis=0)).ravel(); s_obs = np.asarray(A_short.sum(axis=0)).ravel()
    W = rng.multinomial(len(units), np.full(len(units), 1 / len(units)), size=NB).astype(float)   # NB x U
    o_b = np.asarray((sp.csr_matrix(W) @ A_open).todense()); s_b = np.asarray((sp.csr_matrix(W) @ A_short).todense())
    with np.errstate(invalid="ignore", divide="ignore"):
        return 100 * s_obs / o_obs, 100 * s_b / o_b, o_obs


def mark_check(T, who, rng):
    """returns per-j summaries for the 45-10 and 24-10 contrasts, plus per-tape points (no barcodes kept in output)."""
    groups = {10: ["Initial"], 24: ["Subclone"], 45: ["Mouse1", "Mouse2", "Mouse3"]}
    zs = sorted(set().union(*[set(T[a]["TargetBC"]) for a in ARMS]))
    zj = pd.MultiIndex.from_product([zs, JS], names=["z", "j"])
    res = {}
    for day, arms in groups.items():
        parts_g, parts_n = [], []
        for a in arms:
            t = T[a]
            lab = t["clone"].to_numpy(dtype=object)
            unit = np.where(lab == "__none__", a + ":" + t["CellID"].to_numpy(dtype=object), lab)
            g, nc = counts(t, who, unit)
            parts_g.append(g)
            parts_n.append(t.loc[np.isin(t[f"{who}_state"], ["O", "P"]) & t[f"{who}_d"].between(1, 4)
                                 & (t["clone"] != "__none__"), ["TargetBC", f"{who}_d", "clone"]]
                           .rename(columns={"TargetBC": "z", f"{who}_d": "j"}))
        g = pd.concat(parts_g).groupby(["unit", "z", "j"], as_index=False)[["open", "short"]].sum()
        nclon = pd.concat(parts_n).groupby(["z", "j"])["clone"].nunique().reindex(zj).fillna(0).to_numpy()
        s_obs, s_b, o_obs = boot_s(g, zj, rng)
        res[day] = {"s": s_obs, "sb": s_b, "open": o_obs, "nclon": nclon}
    out, pts = {}, {}
    zj_j = zj.get_level_values("j").to_numpy()
    pooled = {}
    for day in (10, 24, 45):
        r = res[day]
        pooled[str(day)] = {str(j): float(np.nansum(np.where(zj_j == j, r["s"] * r["open"] / 100, 0)) /
                                          max(np.nansum(np.where(zj_j == j, r["open"], 0)), 1) * 100) for j in JS}
    for later in (45, 24):
        a, b = res[later], res[10]
        elig = ((a["open"] >= MIN_OPEN) & (a["nclon"] >= MIN_CLONES) & (b["open"] >= MIN_OPEN) & (b["nclon"] >= MIN_CLONES))
        dl = a["s"] - b["s"]; dlb = a["sb"] - b["sb"]
        per = {}
        for j in JS:
            e = elig & (zj_j == j)
            if e.sum() == 0:
                per[str(j)] = {"eligible_tapes": 0}
                continue
            med = float(np.median(dl[e]))
            mb = np.nanmedian(dlb[:, e], axis=1)
            side = np.sign(dl[e]) == np.sign(med) if med != 0 else np.zeros(e.sum(), bool)
            per[str(j)] = {"eligible_tapes": int(e.sum()), "median_s_day10": float(np.median(b["s"][e])),
                           f"median_s_day{later}": float(np.median(a["s"][e])),
                           "median_delta": med, "ci": [float(np.nanpercentile(mb, 2.5)), float(np.nanpercentile(mb, 97.5))],
                           "pct_tapes_delta_lt0": float(100 * (dl[e] < 0).mean()), "pct_on_median_side": float(100 * side.mean())}
            if later == 45:
                pts[j] = (b["s"][e], a["s"][e])
        out[f"{later}-10"] = per
    return out, pts, pooled


def verdict(per):
    js = [k for k, v in per.items() if v.get("eligible_tapes", 0) > 0]
    if sum(per[k]["eligible_tapes"] for k in js) == 0 or all(per[k]["eligible_tapes"] < 50 for k in per):
        return "UNINFORMATIVE (fewer than 50 eligible tapes at every j)"
    if any(abs(per[k]["median_delta"]) >= 15 and per[k]["pct_on_median_side"] >= 80 for k in js):
        return "VIOLATED (decisive) -- stop before Stage 3"
    if all(abs(per[k]["median_delta"]) < 5 for k in js):
        return "CONSISTENT"
    return "MARGINAL"


# ------------------------------------------------------------------------------------------------- figures
def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)


def fig_a(comp):
    fig, axs = plt.subplots(1, 5, figsize=(16, 3.8), sharey=True)
    x = np.arange(len(COMP)); wdt = 0.38
    for ax, a in zip(axs, ARMS):
        p = [comp[a]["park"][l] for l, _ in COMP]; r = [comp[a]["refined"][l] for l, _ in COMP]
        ax.bar(x - wdt / 2 - 0.01, p, wdt, color=C_PARK, label="Park's report (Step5 winner)")
        ax.bar(x + wdt / 2 + 0.01, r, wdt, color=C_REF, label="refined report (rules + K6 + junk fallback)")
        ax.set_xticks(x); ax.set_xticklabels([l for l, _ in COMP], rotation=40, ha="right", fontsize=8, color=INK)
        ax.set_title(f"{a} (day {DAY[a]})\nsites left {comp[a]['park']['sites_left']:.2f} → {comp[a]['refined']['sites_left']:.2f}",
                     fontsize=9, color=INK)
        style(ax)
    axs[0].set_ylabel("% of edited entries", color=INK, fontsize=9)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, loc="upper left", ncol=2, bbox_to_anchor=(0.01, 0.93))
    fig.suptitle("Fig 1c-a. Tape states under Park's report vs the refined report (same entries; doublet cells excluded from both). "
                 "Sites left = mean writable sites per open/closed/full tape.", fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(os.path.join(FIG, "q0_1c_a_composition.png"), dpi=170); plt.close(fig)


def fig_b(pts_ref, pts_park, mc):
    fig, axs = plt.subplots(2, 4, figsize=(14, 7.2), sharex=True, sharey=True)
    for row, (pts, who, col) in enumerate(((pts_ref, "refined", C_REF), (pts_park, "park", C_PARK))):
        for k, j in enumerate(JS):
            ax = axs[row, k]
            ax.plot([0, 100], [0, 100], color=INK2, lw=1, ls="--", zorder=1)
            if j in pts:
                x, y = pts[j]
                ax.scatter(x, y, s=16, color=col, edgecolor="white", lw=0.5, zorder=2)
            v = mc[who]["45-10"][str(j)]
            if v.get("eligible_tapes", 0):
                ax.text(0.03, 0.97, f"n = {v['eligible_tapes']} tapes\nmedian Δ = {v['median_delta']:+.1f} pts\n"
                        f"95% CI [{v['ci'][0]:+.1f}, {v['ci'][1]:+.1f}]", transform=ax.transAxes, va="top", fontsize=8, color=INK)
            ax.set_xlim(0, 100); ax.set_ylim(0, 100)
            style(ax); ax.xaxis.grid(True, color=GRID, lw=0.6)
            if row == 0:
                ax.set_title(f"open at depth j = {j}", fontsize=9, color=INK)
            if row == 1:
                ax.set_xlabel("s at day 10 (%)", color=INK, fontsize=9)
            if k == 0:
                ax.set_ylabel(f"{'REFINED' if row == 0 else 'PARK'} report\ns at day 45, mice pooled (%)", color=INK, fontsize=9)
    fig.suptitle("Fig 1c-b. Mark check: s = % of open tapes at depth j that are short (m < 6); one point per eligible tape. "
                 "On the dashed line s is the same at both days (condition (b) of the F1 derivation).",
                 fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(FIG, "q0_1c_b_marks.png"), dpi=170); plt.close(fig)


# ------------------------------------------------------------------------------------------------- main
def main():
    rng = np.random.default_rng(SEED)
    T = {a: load(a) for a in ARMS}
    J = {a: json.load(open(os.path.join(RES, f"refined_{a}.json"))) for a in ARMS}
    for a in ARMS:
        assert J[a]["G1"]["pass"] and J[a]["G2"]["pass"], f"gate failed in {a}"
    nd = {a: T[a][~T[a]["dbl"]].reset_index(drop=True) for a in ARMS}
    out = {"gates": {a: {"G1": J[a]["G1"]["pass"], "G2": J[a]["G2"]["pass"]} for a in ARMS},
           "cells": {a: {"park": J[a]["cells_park"], "doublets": J[a]["doublet_cells"],
                         "doublet_pct": 100 * J[a]["doublet_cells"] / J[a]["cells_park"],
                         "retention_pct": J[a]["cell_retention_pct"]} for a in ARMS}}

    # (a)
    comp = {a: {"park": composition(nd[a], "p"), "refined": composition(nd[a], "r")} for a in ARMS}
    out["composition"] = comp
    fig_a(comp)

    # (b)
    mc_ref, pts_ref, pool_ref = mark_check(nd, "r", rng)
    mc_park, pts_park, pool_park = mark_check(nd, "p", rng)
    out["mark_check"] = {"refined": mc_ref, "park": mc_park, "pooled_s": {"refined": pool_ref, "park": pool_park},
                         "verdict_refined_45-10": verdict(mc_ref["45-10"]), "verdict_park_45-10": verdict(mc_park["45-10"]),
                         "verdict_refined_24-10": verdict(mc_ref["24-10"])}
    g4p = pool_park["10"]["4"] - pool_park["45"]["4"]; g4r = pool_ref["10"]["4"] - pool_ref["45"]["4"]
    out["mark_check"]["prediction_j4"] = {"pooled_gap_park_pts": g4p, "pooled_gap_refined_pts": g4r,
                                          "shrinks": bool(abs(g4r) < abs(g4p))}
    fig_b(pts_ref, pts_park, {"refined": mc_ref, "park": mc_park})

    # (c)
    tt = []
    for a in ARMS:
        x = pd.read_csv(os.path.join(RES, f"refined_tapes_{a}.tsv.gz"), sep="\t")
        x["arm"] = a; tt.append(x)
    tt = pd.concat(tt, ignore_index=True)
    tt["share"] = tt["junk_park"] / tt["edited_park"].clip(lower=1)
    tt["modal_share"] = tt["junk_modal_pair"] / tt["junk_park"].clip(lower=1)
    fl = tt[tt["share"] >= 0.20]
    flagged = sorted(set(fl["TargetBC"]))
    construct = sorted(set(fl.loc[fl["modal_share"] >= 0.5, "TargetBC"]))
    pd.DataFrame({"TargetBC": flagged, "kind": ["construct" if z in construct else "flagged" for z in flagged]}).to_csv(
        os.path.join(RES, "refined_flagged_tapes.tsv.gz"), sep="\t", index=False)          # GITIGNORED (TargetBC)
    junk = {}
    day_ent = {10: 0, 24: 0, 45: 0}; day_d = {10: [0, 0], 24: [0, 0], 45: [0, 0]}
    for a in ARMS:
        t = nd[a]; n = len(t)
        jf = J[a]["junk_fallback"]; cand = jf["candidates"]; pl = jf["placement"]
        d1, d2 = int(t["D1"].sum()), int(t["D2"].sum())
        day_ent[DAY[a]] += n; day_d[DAY[a]][0] += d1; day_d[DAY[a]][1] += d2
        junk[a] = {"entries_nondoublet": n, "junk_candidates_pct_entries": 100 * cand / n,
                   "placement_pct_of_junk": {k: 100 * pl.get(k, 0) / max(cand, 1) for k in ("A", "B", "C1", "C2", "D")},
                   "added_back_pct_entries": 100 * jf["added_back"] / n,
                   "hole_added": jf["hole_added"], "site1_junk_added": jf["site1_junk_added"],
                   "R_reported_pct_entries": 100 * float((t["r_state"] == "R").sum()) / n,
                   "rare7_reported_pct_entries": 100 * float(t["rare7"].sum()) / n,
                   "D1_pct_entries": 100 * d1 / n, "D2_pct_entries": 100 * d2 / n,
                   "C1_unlabelled_cell": int(((t["place"] == "C1") & (t["clone"] == "__none__")).sum()),
                   "C1_labelled_no_unit": int(((t["place"] == "C1") & (t["clone"] != "__none__")).sum()),
                   "flag_B_gt10": bool(100 * pl.get("B", 0) / max(cand, 1) > 10)}
    out["junk"] = junk
    out["junk_by_day"] = {str(dy): {"D1_pct": 100 * day_d[dy][0] / day_ent[dy], "D2_pct": 100 * day_d[dy][1] / day_ent[dy]}
                          for dy in day_ent}
    out["flagged_tapes"] = {"n_flagged": len(flagged), "n_construct": len(construct),
                            "max_share_by_arm": tt.groupby("arm")["share"].max().to_dict(),
                            "median_share_by_arm": tt.groupby("arm")["share"].median().to_dict()}
    json.dump(out, open(os.path.join(RES, "refined_stage2.json"), "w"), indent=1, default=float)

    # printed tables
    print("\n(A) composition, % of edited entries, Park -> refined (non-doublet entries)")
    for a in ARMS:
        p, r = comp[a]["park"], comp[a]["refined"]
        print(f"  {a:9s} n {p['edited_entries']:>9,}->{r['edited_entries']:>9,}  " +
              "  ".join(f"{l} {p[l]:.1f}->{r[l]:.1f}" for l, _ in COMP) + f"  sites_left {p['sites_left']:.2f}->{r['sites_left']:.2f}")
    print("\n(B) mark check, 45-10 (pts)")
    for who, mc in (("refined", mc_ref), ("park", mc_park)):
        for j in JS:
            v = mc["45-10"][str(j)]
            if v.get("eligible_tapes"):
                print(f"  {who:7s} j={j} tapes {v['eligible_tapes']:3d}  s10 {v['median_s_day10']:.1f}  s45 {v['median_s_day45']:.1f}  "
                      f"median d {v['median_delta']:+.1f} [{v['ci'][0]:+.1f},{v['ci'][1]:+.1f}]  on-side {v['pct_on_median_side']:.0f}%")
            else:
                print(f"  {who:7s} j={j} no eligible tapes")
    print("  verdicts:", out["mark_check"]["verdict_refined_45-10"], "| park:", out["mark_check"]["verdict_park_45-10"],
          "| refined 24-10:", out["mark_check"]["verdict_refined_24-10"])
    print("  j=4 pooled gap (day10 - day45, pts): park", round(g4p, 1), "refined", round(g4r, 1))
    print("\n(C) junk"); [print(" ", a, junk[a]) for a in ARMS]
    print(" by day", out["junk_by_day"], "\n flagged", out["flagged_tapes"])


if __name__ == "__main__":
    main()
