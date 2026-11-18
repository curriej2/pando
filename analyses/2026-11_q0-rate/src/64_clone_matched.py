"""Q0 Step C1 (approved by Justin 2026-11-17; notes/q0_draft.md "PROPOSAL (2026-11-17c)"): clone-matched S.  Did the lineages
harvested at day 45 (or 24) already edit more slowly at day 10?  Only the CELLS feeding the day-10 fit change; the clock is src/63's
(37's per-tape Poisson, zero-truncated; F1 own capacity primary, F0 hard wall alongside; refined table, non-doublet reported entries).
Sets, per later arm L (Mice pooled, Mouse1-3, Subclone):
  (a) all cells (= src/63 R4 / R3; GATE: point S and median mu reproduce capacity_refit_summary.json to 1e-9)
  (b) labelled cells only (ClonalBC known)            -- the reference
  (c) matched: clones seen at day 10 AND in L, both sides
  (d) matched + reweighted: each day-10 cell of clone C weighted w_C = q_C / p_C (shares of L's / day 10's matched cells),
      equivalently w_C proportional to n_L(C) / n_10(C) (a global constant cancels in the MLE).
Delta_comp = S(d) - S(b).  Paired clone bootstrap x1,000: ClonalBCs (union of day-10 and L labelled clones) resampled once; each draw
brings its cells in both arms; one draw matrix shared by all sets and both models.  ESS(d) = (sum w)^2 / sum w^2 over day-10 cells.
Coverage = share of L's labelled cells in shared clones with >= 5 day-10 cells.  Uninformative if ESS(d) < 500 or coverage < 50%.
Descriptive panel: per clone with >= 5 day-10 cells, day-10 tape-centred depth (mean over its edited O/P/C/F/X entries of d minus that
tape's day-10 mean, edits/tape) vs log10 share of day-45 (mice pooled) labelled cells; clones absent from the mice on a floor strip.
Writes results/clone_matched_summary.json, results/clone_matched_clones.tsv.gz (GITIGNORED: ClonalBC), figures/q0_C1_clone_matched.png.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G analyses/2026-11_q0-rate/src/64_clone_matched.py
"""
import importlib.util
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
_spec = importlib.util.spec_from_file_location("s63", os.path.join(HERE, "63_capacity_refit.py"))
S63 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S63)
T = S63.T
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
LATER = {"Mice": ["Mouse1", "Mouse2", "Mouse3"], "Mouse1": ["Mouse1"], "Mouse2": ["Mouse2"], "Mouse3": ["Mouse3"],
         "Subclone": ["Subclone"]}
DAYS = {"Mice": 45, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45, "Subclone": 24}
NB, CHUNK, SEED = 1000, 50, 17112026 + 64
NONE = "__none__"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
C_B, C_D = "#2a78d6", "#eb6834"


def idx_of(t, model):
    """src/63 `categories` mapping (who = refined), returned per entry; -1 = dropped."""
    st = t["r_state"].to_numpy(dtype=object)
    d = t["r_d"].to_numpy().astype(int)
    idx = np.full(len(t), -1)
    o = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 5); idx[o] = d[o] - 1
    idx[st == "F"] = 5
    c = (st == "C") & (d >= 1) & (d <= 5); idx[c] = (d[c] - 1) if model == "F0" else (5 + d[c])
    x = (st == "X") & (d >= 1); idx[x] = np.where(d[x] >= 6, 5, d[x] - 1)
    k = np.full(len(t), -1)
    j = st == "J"; k[j] = d[j] + 1
    r = st == "R"; k[r] = d[r]
    ce = k >= 2; idx[ce] = np.where(k[ce] >= 6, 5, 5 + k[ce])
    return idx


def counts(t, model, tapes, clones=None):
    idx = idx_of(t, model)
    keep = idx >= 0
    zi = tapes.get_indexer(t["TargetBC"].to_numpy(dtype=object))
    if clones is None:
        C = np.zeros((len(tapes), 11)); np.add.at(C, (zi[keep], idx[keep]), 1); return C
    lab = keep & (t["clone"].to_numpy(dtype=object) != NONE)
    ci = clones.get_indexer(t["clone"].to_numpy(dtype=object)[lab])
    C = np.zeros((len(clones), len(tapes), 11)); np.add.at(C, (ci, zi[lab], idx[lab]), 1)
    return C


def fit_many(X):
    """X (n, tapes*11) -> mu (n, tapes)."""
    out = []
    for s in range(0, X.shape[0], CHUNK):
        out.append(T.fit(X[s:s + CHUNK].reshape(-1, X.shape[1] // 11, 11))[0])
    return np.concatenate(out)


def S_of(mu10, muL, days):
    return np.median((muL / mu10 - 1.0) * 10.0 / (days - 10.0), axis=-1)


def main():
    rng = np.random.default_rng(SEED)
    D = {}
    for a in ARMS:
        t = pd.read_csv(os.path.join(RES, f"refined_{a}.tsv.gz"), sep="\t", keep_default_na=False,
                        usecols=["TargetBC", "CellID", "clone", "dbl", "r_src", "r_state", "r_d"])
        D[a] = t[(~t["dbl"]) & t["r_src"].isin(["k6", "nounit", "junk"])].reset_index(drop=True)
    tapes = pd.Index(sorted(set().union(*[set(D[a]["TargetBC"]) for a in ARMS])))
    assert len(tapes) == 166
    clones = pd.Index(sorted(set().union(*[set(D[a]["clone"]) for a in ARMS]) - {NONE}))
    ncell = {a: D[a][D[a]["clone"] != NONE].groupby("clone")["CellID"].nunique().reindex(clones).fillna(0).to_numpy()
             for a in ARMS}
    R63 = json.load(open(os.path.join(RES, "capacity_refit_summary.json")))
    out = {"note": "S = median over tapes of (later-window speed)/(day 0-10 speed); null 1. Delta_comp = S(d) - S(b) > 0 means the "
                   "later-harvested lineages were already slow at day 10. F1 rungs APPROXIMATE (mark check failed)."}
    K = None
    for model, rung in (("F1", "R4"), ("F0", "R3")):
        A = {a: counts(D[a], model, tapes) for a in ARMS}
        Cc = {a: counts(D[a], model, tapes, clones) for a in ARMS}
        # GATE: set (a) reproduces src/63
        mu10 = T.fit(A["Initial"])[0]; mu45 = T.fit(A["Mouse1"] + A["Mouse2"] + A["Mouse3"])[0]
        sA = float(S_of(mu10, mu45, 45))
        dev = max(abs(sA - R63[rung]["S3_Mice"]["S"]), abs(float(np.median(mu10)) - R63[rung]["median_mu"]["Initial"]),
                  abs(float(np.median(mu45)) - R63[rung]["median_mu"]["Mice"]))
        out[f"gate_{model}"] = {"max_abs_dev": dev, "pass": bool(dev < 1e-9)}
        print(f"[gate {model}] set (a) vs src/63 {rung}: max |dev| {dev:.1e}", flush=True)
        if dev >= 1e-9:
            json.dump(out, open(os.path.join(RES, "clone_matched_summary.json"), "w"), indent=1)
            raise SystemExit("gate failed -- stop")
        C10 = Cc["Initial"].reshape(len(clones), -1)
        n10 = ncell["Initial"]
        res = {}
        for L, members in LATER.items():
            CL = sum(Cc[m] for m in members).reshape(len(clones), -1)
            nL = sum(ncell[m] for m in members)
            uni = (n10 > 0) | (nL > 0)
            shared = (n10 > 0) & (nL > 0)
            wd = np.where(shared, nL / np.where(n10 > 0, n10, 1), 0.0)
            V = {"b": ((n10 > 0).astype(float), (nL > 0).astype(float)),
                 "c": (shared.astype(float), shared.astype(float)),
                 "d": (wd, shared.astype(float))}
            ui = np.where(uni)[0]
            Kl = rng.multinomial(len(ui), np.full(len(ui), 1 / len(ui)), size=NB).astype(float)
            Kfull = np.zeros((NB, len(clones))); Kfull[:, ui] = Kl
            r = {"clones_day10": int((n10 > 0).sum()), "clones_later": int((nL > 0).sum()), "clones_shared": int(shared.sum()),
                 "cells_day10_labelled": int(n10.sum()), "cells_later_labelled": int(nL.sum()),
                 "cells_day10_shared": int(n10[shared].sum()), "cells_later_shared": int(nL[shared].sum())}
            wcell = wd[shared]; nc = n10[shared]
            r["ESS_day10_d"] = float((nc * wcell).sum() ** 2 / (nc * wcell ** 2).sum())
            r["coverage_ge5"] = float(nL[shared & (n10 >= 5)].sum() / nL.sum())
            r["uninformative"] = bool(r["ESS_day10_d"] < 500 or r["coverage_ge5"] < 0.5)
            boots, pts = {}, {}
            for s, (v10, vL) in V.items():
                m10 = T.fit((v10 @ C10).reshape(len(tapes), 11))[0]
                mL = T.fit((vL @ CL).reshape(len(tapes), 11))[0]
                pts[s] = (m10, mL)
                b10 = fit_many((Kfull * v10) @ C10); bL = fit_many((Kfull * vL) @ CL)
                boots[s] = S_of(b10, bL, DAYS[L])
                Sp = float(S_of(m10, mL, DAYS[L]))
                lo, hi = np.percentile(boots[s], [2.5, 97.5])
                r[s] = {"S": Sp, "lo": float(lo), "hi": float(hi), "median_mu10": float(np.median(m10)),
                        "median_muL": float(np.median(mL))}
            dc = boots["d"] - boots["b"]
            r["delta_comp"] = {"point": r["d"]["S"] - r["b"]["S"], "lo": float(np.percentile(dc, 2.5)),
                               "hi": float(np.percentile(dc, 97.5))}
            r["a"] = {"S": R63[rung][("S2_Subclone" if L == "Subclone" else f"S3_{L}")]["S"],
                      "lo": R63[rung][("S2_Subclone" if L == "Subclone" else f"S3_{L}")]["lo"],
                      "hi": R63[rung][("S2_Subclone" if L == "Subclone" else f"S3_{L}")]["hi"]}
            res[L] = r
            if model == "F1" and L == "Mice":
                pts_mice = pts
            print(f"[{model} {L}] shared {r['clones_shared']} | ESS(d) {r['ESS_day10_d']:.0f} | cover {r['coverage_ge5']:.2f} | "
                  + " | ".join(f"{s} {r[s]['S']:.3f} [{r[s]['lo']:.3f},{r[s]['hi']:.3f}]" for s in ("b", "c", "d")) +
                  f" | dcomp {r['delta_comp']['point']:+.3f} [{r['delta_comp']['lo']:+.3f},{r['delta_comp']['hi']:+.3f}]", flush=True)
        out[model] = res

    # ---- descriptive panel: day-10 clone depth vs day-45 presence
    t = D["Initial"]
    e = t[t["r_state"].isin(["O", "P", "C", "F", "X"]) & (t["r_d"] >= 1) & (t["clone"] != NONE)].copy()
    e["dc"] = e["r_d"] - e.groupby("TargetBC")["r_d"].transform("mean")
    cd = e.groupby("clone").agg(depth=("dc", "mean"), cells=("CellID", "nunique"))
    cd = cd[cd["cells"] >= 5]
    nM = pd.Series(sum(ncell[m] for m in LATER["Mice"]), index=clones)
    cd["share45"] = nM.reindex(cd.index).fillna(0) / nM.sum()
    cd.to_csv(os.path.join(RES, "clone_matched_clones.tsv.gz"), sep="\t")
    pres = cd["share45"] > 0
    out["descriptive"] = {"clones_ge5_day10": int(len(cd)), "present_in_mice": int(pres.sum()),
                          "mean_depth_present": float(cd.loc[pres, "depth"].mean()),
                          "mean_depth_absent": float(cd.loc[~pres, "depth"].mean()),
                          "day45_share_weighted_depth": float((cd.loc[pres, "depth"] * cd.loc[pres, "share45"]).sum()
                                                              / cd.loc[pres, "share45"].sum()),
                          "day10_cell_weighted_depth_all": float((cd["depth"] * cd["cells"]).sum() / cd["cells"].sum()),
                          "spearman_present": float(pd.Series(cd.loc[pres, "depth"]).corr(np.log10(cd.loc[pres, "share45"]),
                                                                                         method="spearman"))}
    json.dump(out, open(os.path.join(RES, "clone_matched_summary.json"), "w"), indent=1)
    print(json.dumps(out["descriptive"], indent=1))

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.9))
    floor = np.log10(cd.loc[pres, "share45"].min()) - 0.6
    y = np.where(pres, np.log10(cd["share45"].where(pres, 1)), floor)
    yj = y + np.where(pres, 0, rng.uniform(-0.15, 0.15, len(y)))
    a1.scatter(cd["depth"], yj, s=np.clip(cd["cells"], 5, 200) / 4, color=np.where(pres, C_D, INK2), alpha=0.6, edgecolor="white", lw=0.4)
    a1.axvline(0, color=INK2, lw=1, ls="--")
    de = out["descriptive"]
    a1.text(0.02, 0.97, f"clones with ≥ 5 day-10 cells: {de['clones_ge5_day10']} ({de['present_in_mice']} reach a mouse)\n"
            f"mean centred depth: reach a mouse {de['mean_depth_present']:+.3f}, absent {de['mean_depth_absent']:+.3f}\n"
            f"weighted by day-45 share {de['day45_share_weighted_depth']:+.3f} edits/tape",
            transform=a1.transAxes, va="top", fontsize=8, color=INK)
    a1.set_xlabel("day-10 tape-centred depth of the clone (edits/tape; 0 = average day-10 cell)", color=INK, fontsize=9)
    a1.set_ylabel("log₁₀ share of day-45 mouse cells\n(grey strip = clone absent from all mice)", color=INK, fontsize=9)
    a1.set_title("A. Were the lineages that reach the mice slow editors at day 10?", fontsize=9, color=INK)
    S63.style(a1); a1.xaxis.grid(True, color=GRID, lw=0.6)
    m10b, m45b = None, None
    rb = None
    # panel B: per-tape R3/R1 under (b) vs (d), F1, mice pooled
    p = pts_mice
    r_b = (p["b"][1] / p["b"][0] - 1) * 10 / 35
    r_d = (p["d"][1] / p["d"][0] - 1) * 10 / 35
    a2.plot([0, 1.2], [0, 1.2], color=INK2, lw=1, ls="--")
    a2.scatter(r_b, r_d, s=16, color=C_D, edgecolor="white", lw=0.5)
    rm = out["F1"]["Mice"]
    a2.text(0.03, 0.97, f"S₃ (b) labelled {rm['b']['S']:.3f}  →  (d) matched + reweighted {rm['d']['S']:.3f}\n"
            f"Δ_comp {rm['delta_comp']['point']:+.3f} [{rm['delta_comp']['lo']:+.3f}, {rm['delta_comp']['hi']:+.3f}]",
            transform=a2.transAxes, va="top", fontsize=8, color=INK)
    a2.set_xlim(0, 1.2); a2.set_ylim(0, 1.2)
    a2.set_xlabel("per-tape R₃/R₁, (b) labelled cells", color=INK, fontsize=9)
    a2.set_ylabel("per-tape R₃/R₁, (d) day 10 reweighted to the day-45 lineages", color=INK, fontsize=9)
    a2.set_title("B. Per-tape slowdown, own capacity (F1), mice pooled\n(on the dashed line, composition changes nothing)", fontsize=9, color=INK)
    S63.style(a2); a2.xaxis.grid(True, color=GRID, lw=0.6)
    fig.suptitle("Fig C1. Clone-matched S: is part of the slowdown a change in which lineages are sampled? (F1 approximate)",
                 fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(FIG, "q0_C1_clone_matched.png"), dpi=170); plt.close(fig)


if __name__ == "__main__":
    main()
