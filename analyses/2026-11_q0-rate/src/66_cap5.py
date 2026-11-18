"""Q0 Step 6C (approved by Justin 2026-11-18; notes/q0_draft.md "PROPOSAL (2026-11-18): Step 6C"): capacity capped at 5.  Does what
happens at site 6 drive the measured slowdown?  37's per-tape Poisson clock (zero-truncated) on the refined table, as src/63, with the
capacity cut to c = min(m, 5) (own capacity, F1) or c = 5 (hard wall, F0).  The only information removed: whether a tape that reached 5
went on to 6.
Entry terms at cap 5 (37's categories): open below the cap (d < c) -> P(X = d) | at/above the cap -> P(X >= c) | closed short m = d <= 4:
F1 P(X >= d), F0 P(X = d) | junk P(X >= min(d+1, 5)) | read-through P(X >= min(d, 5)) | m >= 7 as an m = 6 tape.  Cap 6 = src/63 exactly.
Delta6 = S(cap 5) - S(cap 6), per model; paired clone bootstrap x1,000 (the same draws feed both caps; units as src/63: ClonalBC within
arm, unlabelled cells their own unit, mice pooled by stacking per-mouse units).
Null calibration (x100): per arm and tape, entries simulated from the hard-wall cap-6 fit (zero-truncated Poisson at the tape's mu-hat,
D = min(X, 6), the observed number of informative entries per tape); refit at cap 6 and cap 5; Delta6 distribution under the model.
GATE: cap-6 point S2, S3 (pooled + per mouse) and median mu reproduce capacity_refit_summary.json R3 / R4 to 1e-9.
Writes results/cap5_summary.json, results/cap5_pertape.tsv.gz (GITIGNORED: TargetBC), figures/q0_6C_cap5.png.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G analyses/2026-11_q0-rate/src/66_cap5.py
"""
import importlib.util
import json
import os

import numpy as np
import pandas as pd
from scipy import stats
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
MICE = ["Mouse1", "Mouse2", "Mouse3"]
DAYS = {"Subclone": 24, "Mice": 45, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45}
COMPS = [("S2", "Subclone"), ("S3", "Mice"), ("S3", "Mouse1"), ("S3", "Mouse2"), ("S3", "Mouse3")]
NB, NSIM, CHUNK, SEED = 1000, 100, 50, 18112026 + 66
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"


def atleast(k):
    return np.where(k >= 6, 5, 5 + k)


def idx_of(t, model, cap):
    st = t["r_state"].to_numpy(dtype=object)
    d = t["r_d"].to_numpy().astype(int)
    m = t["r_m"].to_numpy().astype(int)
    idx = np.full(len(t), -1)
    if cap == 6:                                                      # = src/63 categories, verbatim in logic
        o = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 5); idx[o] = d[o] - 1
        idx[st == "F"] = 5
        c = (st == "C") & (d >= 1) & (d <= 5); idx[c] = (d[c] - 1) if model == "F0" else (5 + d[c])
        x = (st == "X") & (d >= 1); idx[x] = np.where(d[x] >= 6, 5, d[x] - 1)
        k = np.full(len(t), -1)
        j = st == "J"; k[j] = d[j] + 1
        r = st == "R"; k[r] = d[r]
    else:                                                             # cap 5
        o = np.isin(st, ["O", "P"]) & (d >= 1)
        cc = np.minimum(m, 5) if model == "F1" else np.full(len(t), 5)
        below = o & (d < cc); idx[below] = d[below] - 1
        at = o & (d >= cc); idx[at] = atleast(cc[at])
        idx[st == "F"] = atleast(np.array(5))
        c = (st == "C") & (d >= 1) & (d <= 5)
        if model == "F1":
            idx[c] = atleast(d[c])
        else:
            c4 = c & (d <= 4); idx[c4] = d[c4] - 1
            idx[c & (d == 5)] = atleast(np.array(5))
        x = (st == "X") & (d >= 1); idx[x] = np.where(d[x] >= 5, atleast(np.array(5)), d[x] - 1)
        k = np.full(len(t), -1)
        j = st == "J"; k[j] = np.minimum(d[j] + 1, 5)
        r = st == "R"; k[r] = np.minimum(d[r], 5)
    ce = k >= 2
    idx[ce] = atleast(k[ce])
    return idx


def unit_counts(t, idx, tapes):
    keep = idx >= 0
    lab = t["clone"].to_numpy(dtype=object)
    unit = np.where(lab == "__none__", "cell:" + t["CellID"].to_numpy(dtype=object), lab)
    uu, ui = np.unique(unit[keep], return_inverse=True)
    zi = tapes.get_indexer(t["TargetBC"].to_numpy(dtype=object)[keep])
    C = np.zeros((len(uu), len(tapes), 11), np.float64)
    np.add.at(C, (ui, zi, idx[keep]), 1)
    return C


def fit_many(X3):
    out = []
    for s in range(0, X3.shape[0], CHUNK):
        out.append(T.fit(X3[s:s + CHUNK]))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


def S_of(mu10, muL, days):
    return np.median((muL / mu10 - 1.0) * 10.0 / (days - 10.0), axis=-1)


def main():
    rng = np.random.default_rng(SEED)
    D = {}
    for a in ARMS:
        t = pd.read_csv(os.path.join(RES, f"refined_{a}.tsv.gz"), sep="\t", keep_default_na=False,
                        usecols=["TargetBC", "CellID", "clone", "dbl", "r_src", "r_state", "r_d", "r_m"])
        D[a] = t[(~t["dbl"]) & t["r_src"].isin(["k6", "nounit", "junk"])].reset_index(drop=True)
    tapes = pd.Index(sorted(set().union(*[set(D[a]["TargetBC"]) for a in ARMS])))
    assert len(tapes) == 166
    R63 = json.load(open(os.path.join(RES, "capacity_refit_summary.json")))
    out = {"note": "S = median over tapes of (later-window speed)/(day 0-10 speed); null 1. Delta6 = S(cap 5) - S(cap 6); > 0 means "
                   "site 6 makes the slowdown look larger. Own capacity APPROXIMATE (mark check failed)."}
    # per-arm draw matrices, shared by both caps and both models (paired)
    Cnt = {}
    for model in ("F0", "F1"):
        for cap in (6, 5):
            Cnt[(model, cap)] = {a: unit_counts(D[a], idx_of(D[a], model, cap), tapes) for a in ARMS}
    U = {a: Cnt[("F0", 6)][a].shape[0] for a in ARMS}
    for key in Cnt:
        assert all(Cnt[key][a].shape[0] == U[a] for a in ARMS), "unit sets differ between fits"
    W = {a: rng.multinomial(U[a], np.full(U[a], 1 / U[a]), size=NB).astype(np.float64) for a in ARMS}
    point, boot = {}, {}
    for key, C in Cnt.items():
        P, B = {}, {}
        for a in ARMS:
            P[a] = T.fit(C[a].sum(0))
            B[a] = fit_many((W[a] @ C[a].reshape(U[a], -1)).reshape(NB, len(tapes), 11))
        P["Mice"] = T.fit(sum(C[m].sum(0) for m in MICE))
        # pooled-mice bootstrap: stacked units, one draw per mouse's units = concatenated draw (mouse-wise draws are independent)
        B["Mice"] = fit_many(sum((W[m] @ C[m].reshape(U[m], -1)) for m in MICE).reshape(NB, len(tapes), 11))
        point[key], boot[key] = P, B
    # gate
    dev = 0.0
    for model, rung in (("F0", "R3"), ("F1", "R4")):
        P = point[(model, 6)]
        for skey, arm in COMPS:
            Sp = float(S_of(P["Initial"][0], P[arm][0], DAYS[arm]))
            dev = max(dev, abs(Sp - R63[rung][f"{skey}_{arm}"]["S"]))
        for arm in ("Initial", "Subclone", "Mice"):
            dev = max(dev, abs(float(np.median(P[arm][0])) - R63[rung]["median_mu"][arm]))
    out["gate"] = {"max_abs_dev": dev, "pass": bool(dev < 1e-9)}
    print(f"[gate] cap-6 vs src/63 R3/R4: max |dev| {dev:.1e}", flush=True)
    if dev >= 1e-9:
        json.dump(out, open(os.path.join(RES, "cap5_summary.json"), "w"), indent=1)
        raise SystemExit("gate failed -- stop")
    # results
    for model in ("F0", "F1"):
        res = {}
        for cap in (6, 5):
            P, B = point[(model, cap)], boot[(model, cap)]
            r = {"median_mu": {a: float(np.median(P[a][0])) for a in ("Initial", "Subclone", "Mice")},
                 "grid_top": {a: int(P[a][1].sum()) for a in ("Initial", "Subclone", "Mice", *MICE)}}
            for skey, arm in COMPS:
                bs = S_of(B["Initial"][0], B[arm][0], DAYS[arm])
                lo, hi = np.percentile(bs, [2.5, 97.5])
                r[f"{skey}_{arm}"] = {"S": float(S_of(P["Initial"][0], P[arm][0], DAYS[arm])), "lo": float(lo), "hi": float(hi)}
            res[f"cap{cap}"] = r
        res["delta6"] = {}
        for skey, arm in COMPS:
            b5 = S_of(boot[(model, 5)]["Initial"][0], boot[(model, 5)][arm][0], DAYS[arm])
            b6 = S_of(boot[(model, 6)]["Initial"][0], boot[(model, 6)][arm][0], DAYS[arm])
            res["delta6"][f"{skey}_{arm}"] = {"point": res["cap5"][f"{skey}_{arm}"]["S"] - res["cap6"][f"{skey}_{arm}"]["S"],
                                              "lo": float(np.percentile(b5 - b6, 2.5)), "hi": float(np.percentile(b5 - b6, 97.5))}
        out[model] = res
        print(f"[{model}] " + " | ".join(
            f"{k}: cap6 {res['cap6'][k]['S']:.3f} cap5 {res['cap5'][k]['S']:.3f} [{res['cap5'][k]['lo']:.3f},{res['cap5'][k]['hi']:.3f}] "
            f"d6 {res['delta6'][k]['point']:+.3f} [{res['delta6'][k]['lo']:+.3f},{res['delta6'][k]['hi']:+.3f}]"
            for k in ("S2_Subclone", "S3_Mice")) + f" | grid top cap5 d45 {res['cap5']['grid_top']['Mice']}", flush=True)
    # null calibration from the hard-wall cap-6 fit
    P6 = point[("F0", 6)]
    n_inf = {a: Cnt[("F0", 6)][a].sum((0, 2)) for a in ARMS}
    sims = {f"{s}_{a}": [] for s, a in COMPS}
    for _ in range(NSIM):
        mu6, mu5 = {}, {}
        for a in ARMS:
            mu = P6[a][0]
            p = np.stack([stats.poisson.pmf(k, mu) for k in range(1, 6)] + [stats.poisson.sf(5, mu)], 1)
            p = p / p.sum(1, keepdims=True)
            cnt = np.stack([rng.multinomial(int(n), pp) for n, pp in zip(n_inf[a], p)])     # (166, 6): D = 1..5, >= 6
            c6 = np.zeros((len(tapes), 11)); c6[:, :5] = cnt[:, :5]; c6[:, 5] = cnt[:, 5]
            c5 = np.zeros((len(tapes), 11)); c5[:, :4] = cnt[:, :4]; c5[:, 10] = cnt[:, 4] + cnt[:, 5]
            mu6[a], mu5[a] = c6, c5
        f6 = {a: T.fit(mu6[a])[0] for a in ARMS}; f5 = {a: T.fit(mu5[a])[0] for a in ARMS}
        f6["Mice"] = T.fit(sum(mu6[m] for m in MICE))[0]; f5["Mice"] = T.fit(sum(mu5[m] for m in MICE))[0]
        for s, a in COMPS:
            sims[f"{s}_{a}"].append(float(S_of(f5["Initial"], f5[a], DAYS[a]) - S_of(f6["Initial"], f6[a], DAYS[a])))
    out["null_delta6"] = {k: {"median": float(np.median(v)), "lo": float(np.percentile(v, 2.5)), "hi": float(np.percentile(v, 97.5))}
                          for k, v in sims.items()}
    print("[null] " + " | ".join(f"{k} {v['median']:+.3f} [{v['lo']:+.3f},{v['hi']:+.3f}]" for k, v in out["null_delta6"].items()),
          flush=True)
    json.dump(out, open(os.path.join(RES, "cap5_summary.json"), "w"), indent=1)
    pt = pd.DataFrame({"TargetBC": tapes})
    for (model, cap), P in point.items():
        for a in ("Initial", "Subclone", "Mice"):
            pt[f"{model}_cap{cap}_mu_{a}"] = P[a][0]
            pt[f"{model}_cap{cap}_top_{a}"] = P[a][1].astype(int)
    pt.to_csv(os.path.join(RES, "cap5_pertape.tsv.gz"), sep="\t", index=False)
    figure(out)


def figure(out):
    """T2 style (as src/65): own capacity at cap 6 vs cap 5."""
    models = [("cap6", "own capacity, all 6 sites used (as Stage 3)", "#eb6834"),
              ("cap5", "own capacity, capped at 5 sites (site 6 ignored)", "#1baf7a")]
    fig = plt.figure(figsize=(17, 7.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.015, 0.965, "Does site 6 drive the slowdown? Capacity capped at 5", fontsize=15, weight="bold", color=INK, va="top")
    fig.text(0.015, 0.92, "Median tape, refined table, own capacity (APPROXIMATE: the mark check failed). Capping at 5 removes only one "
             "piece of information: whether a tape that reached 5 sites went on to 6.\nS₂ = day-24 colonies vs day 10; S₃ = day-45 mice "
             "vs day 10 (separate windows from day 10). S = 1 means no slowdown.", fontsize=9.5, color=MUTED, va="top")
    ax = fig.add_axes([0.05, 0.11, 0.33, 0.64]); axb = fig.add_axes([0.47, 0.11, 0.5, 0.64])
    t0 = np.linspace(0, 10, 50)
    R = out["F1"]
    for key, lab, col in models:
        r = R[key]; mu10 = r["median_mu"]["Initial"]; r1 = mu10 / 10
        s2, s3 = r["S2_Subclone"], r["S3_Mice"]
        ax.plot([0, 10], [r1, r1], color=col, lw=2.6)
        for S, end, ls in ((s2, 24, (0, (4, 2))), (s3, 45, "-")):
            ax.plot([10, 10, end], [r1, S["S"] * r1, S["S"] * r1], color=col, lw=2.6, ls=ls)
            ax.fill_between([10, end], S["lo"] * r1, S["hi"] * r1, color=col, alpha=0.13, lw=0)
            ax.text(end + 0.6, S["S"] * r1 + (0.006 if key == "cap6" else -0.006), f"{'S₂' if end == 24 else 'S₃'} = {S['S']:.2f}", fontsize=8, va="center",
                    color=col, weight="bold")
        axb.plot(t0, r1 * t0, color=col, lw=2.6)
        for S, end, ls in ((s2, 24, (0, (4, 2))), (s3, 45, "-")):
            tt = np.linspace(10, end, 50)
            axb.plot(tt, mu10 + S["S"] * r1 * (tt - 10), color=col, lw=2.6, ls=ls)
        tt = np.linspace(10, 45, 50)
        axb.plot(tt, r1 * tt, color=col, lw=1.1, ls=":")
        for d, arm in ((10, "Initial"), (24, "Subclone"), (45, "Mice")):
            axb.plot(d, r["median_mu"][arm], "o", ms=9, mfc="none", mec=col, mew=2, zorder=6)
        axb.text(45.6, r["median_mu"]["Mice"] + (0.3 if key == "cap6" else -0.3), f"S₃ = {s3['S']:.2f}", fontsize=8, va="center", color=col, weight="bold")
        axb.plot([], [], color=col, lw=2.6, label=lab)
    axb.plot([], [], color=MUTED, lw=2.0, ls=(0, (4, 2)), label="days 10–24, day-24 in-vitro colonies (S₂)")
    axb.plot([], [], color=MUTED, lw=2.0, ls="-", label="days 10–45, day-45 mice (S₃)")
    axb.plot([], [], color=MUTED, lw=1.1, ls=":", label="day 0–10 speed held (S = 1, no slowdown)")
    axb.plot([], [], "o", ms=9, mfc="none", mec=MUTED, mew=2, label="fitted median μ̂ at days 10, 24, 45")
    d6 = R["delta6"]["S3_Mice"]; nl = out["null_delta6"]["S3_Mice"]
    axb.text(0.98, 0.04, f"Δ₆ (S₃, cap 5 − cap 6) = {d6['point']:+.3f} [{d6['lo']:+.3f}, {d6['hi']:+.3f}]\n"
             f"under the model (null): {nl['median']:+.3f} [{nl['lo']:+.3f}, {nl['hi']:+.3f}]",
             transform=axb.transAxes, ha="right", va="bottom", fontsize=8.5, color=INK)
    for a_ in (ax, axb):
        a_.axvline(10, color=FAINT, lw=0.9)
        for s in ("top", "right"):
            a_.spines[s].set_visible(False)
        a_.tick_params(labelsize=8); a_.set_xticks([0, 10, 24, 45]); a_.set_xlabel("day", fontsize=9)
    ax.set_xlim(0, 45); ax.set_ylim(0, 0.36); ax.set_ylabel("write speed (attempts per tape per day)", fontsize=9)
    ax.text(0.6, 0.335, "shaded: 95% clone-bootstrap band of S × the day 0–10 speed", fontsize=7.8, color=MUTED)
    axb.set_xlim(0, 55); axb.set_ylim(0, 15); axb.set_ylabel("clock reading μ: write attempts per tape (median tape)", fontsize=9)
    axb.legend(fontsize=7.8, frameon=False, loc="upper left")
    fig.text(0.05, 0.795, "a   The speed schedules (median tape)", fontsize=11, weight="bold", color=INK)
    fig.text(0.47, 0.795, "b   The clock readings they produce, and the fitted values", fontsize=11, weight="bold", color=INK)
    fig.savefig(os.path.join(FIG, "q0_6C_cap5.png"), dpi=200, facecolor=SURF)


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "--fig-only":            # redraw from the saved summary, no refit
        figure(json.load(open(os.path.join(RES, "cap5_summary.json"))))
    else:
        main()
