"""Q0 Step 1c, Stage 3 as a FIRST ESTIMATE (approved by Justin 2026-11-17; notes/q0_draft.md "PROPOSAL (2026-11-17b)" + "MATH,
expanded"): the per-tape Poisson clock of analyses/2026-10_likelihood-engine/src/37 refitted with each closed-short tape read at its
OWN capacity (F1).  APPROXIMATE: the Stage 2 mark check failed, so F1's model error (unknown sign) is not in the intervals.

Model (= `37`): per tape z and arm a, X ~ Pois(mu_z(a)) write attempts, entries zero-truncated (each term / P(X >= 1)), MLE of mu on
`37`'s log grid [0.02, 20] with `37`'s 11 categories: 0-4 exact d = 1..5  P(X = d) | 5  P(X >= 6) | 6-10  P(X >= d), d = 1..5.
Entry -> category, by state (src/61): open O/P -> exact d | F -> P(X >= 6) | closed-short C: F0 exact d, F1 P(X >= d) |
long X (m >= 7): hard wall (d < 6 exact, d = 6 -> P(X >= 6)) | junk J -> P(X >= d+1) | read-through R -> P(X >= d) | U, d = 0 junk -> dropped.
R1 = mu(10)/10, R2 = [mu(24) - mu(10)]/14, R3 = [mu(45) - mu(10)]/35; S2 = median_z R2/R1, S3 = median_z R3/R1 (null 1).
Clone bootstrap x1,000 within arm (unlabelled cells their own unit; mice pooled by stacking units, as `37`).
Rungs: R0 `37` recorded | R1 `37` re-run through its own code (GATE: S, CI and median mu within 0.005) | R2 Park's winner rows, F0,
new censoring | R3 refined, F0 | R4 refined, F1 | R2' Park rows, F1 (order check) | R4s = R4 with the flagged junk tapes at P(X >= d).
Fit check: open entries observed vs predicted at the point mu (F1: sum over capacity-known entries of P(1 <= X < m)/P(X >= 1);
F0: m = 6 for all).
Writes results/capacity_refit_summary.json, results/capacity_refit_pertape.tsv.gz (GITIGNORED: TargetBC), figures/q0_1c_stage3_refit.png.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G analyses/2026-11_q0-rate/src/63_capacity_refit.py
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
ENG = os.path.join(HERE, "..", "..", "2026-10_likelihood-engine")
_spec = importlib.util.spec_from_file_location("t37", os.path.join(ENG, "src", "37_tape_clock.py"))
T = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(T)
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
MICE = ["Mouse1", "Mouse2", "Mouse3"]
DAYS = {"Initial": 10, "Subclone": 24, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45, "Mice": 45}
NB, SEED, CHUNK = 1000, 17112026 + 63, 50
USE = ["TargetBC", "CellID", "clone", "dbl", "p_state", "p_d", "p_m", "r_src", "r_state", "r_d", "r_m"]
COMPS = [("S2", "Subclone"), ("S3", "Mice"), ("S3", "Mouse1"), ("S3", "Mouse2"), ("S3", "Mouse3")]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
COL = {"R0": INK2, "R3": "#2a78d6", "R4": "#eb6834"}


# ------------------------------------------------------------------------------------------------ R1: `37` through its own code
def rerun_37():
    data = {a: T.categories(a) for a in ARMS}
    tapes = data["Initial"][1]
    data["Mice"] = (np.concatenate([data[m][0] for m in MICE]), tapes, sum(data[m][2] for m in MICE))
    point = {a: T.fit(data[a][0].sum(0)) for a in data}
    rng = np.random.default_rng(T.SEED)
    boot = {a: [] for a in data}
    for b in range(T.NB):                                   # `37`'s exact loop order (the RNG stream depends on it)
        for a in data:
            C = data[a][0]
            w = rng.multinomial(C.shape[0], np.full(C.shape[0], 1.0 / C.shape[0]))
            boot[a].append(T.fit(np.tensordot(w, C, axes=(0, 0))))
    out = {"median_mu": {a: float(np.median(point[a][0])) for a in data}}
    for key, arm in COMPS:
        r, _ = T.ratios(point["Initial"][0], point[arm][0], point[arm][1], DAYS[arm])
        bs = [np.median(T.ratios(boot["Initial"][b][0], boot[arm][b][0], boot[arm][b][1], DAYS[arm])[0]) for b in range(T.NB)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        out[f"{key}_{arm}"] = {"S": float(np.median(r)), "lo": float(lo), "hi": float(hi)}
    return out


# ------------------------------------------------------------------------------------------------ new rungs
def categories(t, who, model, tapes, flagged=None):
    """counts[unit, tape, 11] and the unit labels; plus capacity tables for the fit check."""
    st = t[f"{who}_state"].to_numpy(dtype=object)
    d = t[f"{who}_d"].to_numpy().astype(int)
    m = t[f"{who}_m"].to_numpy().astype(int)
    idx = np.full(len(t), -1)
    o = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 5)
    idx[o] = d[o] - 1
    idx[st == "F"] = 5
    c = (st == "C") & (d >= 1) & (d <= 5)
    idx[c] = (d[c] - 1) if model == "F0" else (5 + d[c])
    x = (st == "X") & (d >= 1)
    idx[x] = np.where(d[x] >= 6, 5, d[x] - 1)
    k = np.full(len(t), -1)
    j = st == "J"
    k[j] = d[j] + 1
    if flagged is not None:                                    # sensitivity: flagged tapes' junk at P(X >= d)
        fj = j & np.isin(t["TargetBC"].to_numpy(dtype=object), list(flagged))
        k[fj] = d[fj]
    r = st == "R"
    k[r] = d[r]
    ce = (k >= 2)
    idx[ce] = np.where(k[ce] >= 6, 5, 5 + k[ce])
    keep = idx >= 0
    lab = t["clone"].to_numpy(dtype=object)
    unit = np.where(lab == "__none__", "cell:" + t["CellID"].to_numpy(dtype=object), lab)
    uu, ui = np.unique(unit[keep], return_inverse=True)
    zi = pd.Index(tapes).get_indexer(t["TargetBC"].to_numpy(dtype=object)[keep])
    assert (zi >= 0).all()
    C = np.zeros((len(uu), len(tapes), 11), np.int32)
    np.add.at(C, (ui, zi, idx[keep]), 1)
    # fit-check tables, per tape: F1 -> counts by capacity m (2..6) and observed open; F0 -> entries with d <= 6 (capacity 6)
    capk = np.isin(st, ["O", "P", "C", "F"]) & (d >= 1)
    zc = pd.Index(tapes).get_indexer(t["TargetBC"].to_numpy(dtype=object)[capk])
    ncap = np.zeros((len(tapes), 7)); np.add.at(ncap, (zc, np.clip(m[capk], 0, 6)), 1)
    nopen = np.bincount(zc, weights=np.isin(st[capk], ["O", "P"]).astype(float), minlength=len(tapes))
    f0k = (np.isin(st, ["O", "P", "C", "F"]) | ((st == "X"))) & (d >= 1)
    z0 = pd.Index(tapes).get_indexer(t["TargetBC"].to_numpy(dtype=object)[f0k])
    n0 = np.bincount(z0, minlength=len(tapes)).astype(float)
    below = np.bincount(z0, weights=(d[f0k] < 6).astype(float), minlength=len(tapes))
    return C, {"ncap": ncap, "nopen": nopen, "n0": n0, "below6": below}


def boot_fit(C, rng):
    U = C.shape[0]
    W = rng.multinomial(U, np.full(U, 1.0 / U), size=NB).astype(np.float64)
    flat = C.reshape(U, -1).astype(np.float64)
    mus = []
    for s in range(0, NB, CHUNK):
        Cb = (W[s:s + CHUNK] @ flat).reshape(-1, C.shape[1], 11)
        mus.append(T.fit(Cb)[0])
    return np.concatenate(mus)


def fitcheck(mu, tab, model):
    p0 = np.exp(-mu); trunc = 1 - p0
    if model == "F1":
        pred = sum(tab["ncap"][:, mm] * (stats.poisson.cdf(mm - 1, mu) - p0) / trunc for mm in range(2, 7))
        obs = tab["nopen"]
    else:
        pred = tab["n0"] * (stats.poisson.cdf(5, mu) - p0) / trunc
        obs = tab["below6"]
    return float(obs.sum()), float(pred.sum())


def run_rung(D, who, model, tapes, rng, flagged=None):
    cats, tabs = {}, {}
    for a in ARMS:
        cats[a], tabs[a] = categories(D[who][a], who, model, tapes, flagged)
    cats["Mice"] = np.concatenate([cats[mm] for mm in MICE])
    tabs["Mice"] = {k: sum(tabs[mm][k] for mm in MICE) for k in tabs["Mouse1"]}
    point = {a: T.fit(cats[a].sum(0)) for a in cats}
    empty = {a: int((cats[a].sum((0, 2)) == 0).sum()) for a in cats}
    bmu = {a: boot_fit(cats[a], rng) for a in cats}
    res = {"median_mu": {a: float(np.median(point[a][0])) for a in cats},
           "grid_top": {a: int(point[a][1].sum()) for a in cats}, "empty_tapes": empty,
           "units": {a: int(cats[a].shape[0]) for a in cats},
           "entries_used": {a: int(cats[a].sum()) for a in cats}}
    for key, arm in COMPS:
        r, cens = T.ratios(point["Initial"][0], point[arm][0], point[arm][1], DAYS[arm])
        rb = (bmu[arm] / bmu["Initial"] - 1.0) * 10.0 / (DAYS[arm] - 10.0)
        bs = np.median(rb, axis=1)
        lo, hi = np.percentile(bs, [2.5, 97.5])
        res[f"{key}_{arm}"] = {"S": float(np.median(r)), "lo": float(lo), "hi": float(hi), "censored_tapes": int(cens.sum())}
    res["fit_check_open_obs_pred"] = {}
    for a in ("Initial", "Subclone", "Mice"):
        o, p = fitcheck(point[a][0], tabs[a], model)
        res["fit_check_open_obs_pred"][a] = {"obs": o, "pred": p, "ratio": o / p if p > 0 else None}
    return res, point


def main():
    rng = np.random.default_rng(SEED)
    out = {"note": "S = median over tapes of (later-window write speed)/(day 0-10 speed); null 1 = constant speed. APPROXIMATE for F1 "
                   "rungs: the mark check failed (Stage 2), so F1's model error is not in the intervals."}
    # R0
    J0 = json.load(open(os.path.join(ENG, "results", "tape_clock_summary.json")))
    r0 = {"median_mu": {a: J0["mu_quantiles"][a][2] for a in J0["mu_quantiles"]}}
    for c in J0["comparisons"]:
        key = "S2" if c["arm"] == "Subclone" else "S3"
        r0[f"{key}_{c['arm']}"] = {"S": c["S"], "lo": c["lo"], "hi": c["hi"], "censored_tapes": c["censored"]}
    out["R0"] = r0
    # R1 gate
    r1 = rerun_37()
    dev = max([abs(r1[k][q] - r0[k][q]) for k in r1 if k != "median_mu" for q in ("S", "lo", "hi")] +
              [abs(r1["median_mu"][a] - r0["median_mu"][a]) for a in r1["median_mu"]])
    out["R1"] = r1
    out["R1_gate"] = {"max_abs_dev": dev, "pass": bool(dev <= 0.005)}
    print(f"[R1 gate] max |dev| vs recorded = {dev:.2e} -> {'PASS' if dev <= 0.005 else 'FAIL'}", flush=True)
    if dev > 0.005:
        json.dump(out, open(os.path.join(RES, "capacity_refit_summary.json"), "w"), indent=1)
        raise SystemExit("R1 gate failed -- stop")
    # data
    D = {"p": {}, "r": {}}
    for a in ARMS:
        t = pd.read_csv(os.path.join(RES, f"refined_{a}.tsv.gz"), sep="\t", usecols=USE, keep_default_na=False)
        D["p"][a] = t[t["p_state"] != "NA"].reset_index(drop=True)
        D["r"][a] = t[(~t["dbl"]) & t["r_src"].isin(["k6", "nounit", "junk"])].reset_index(drop=True)
    tapes = sorted(set().union(*[set(D["p"][a]["TargetBC"]) for a in ARMS]))
    assert len(tapes) == 166, len(tapes)
    flagged = set(pd.read_csv(os.path.join(RES, "refined_flagged_tapes.tsv.gz"), sep="\t")["TargetBC"])
    points = {}
    for name, who, model, fl in (("R2", "p", "F0", None), ("R3", "r", "F0", None), ("R4", "r", "F1", None),
                                 ("R2p", "p", "F1", None), ("R4s", "r", "F1", flagged)):
        out[name], points[name] = run_rung(D, who, model, tapes, rng, fl)
        print(f"[{name}] median mu " + " / ".join(f"{out[name]['median_mu'][a]:.2f}" for a in ("Initial", "Subclone", "Mice")) +
              f" | S2 {out[name]['S2_Subclone']['S']:.3f} [{out[name]['S2_Subclone']['lo']:.3f}, {out[name]['S2_Subclone']['hi']:.3f}]"
              f" | S3 {out[name]['S3_Mice']['S']:.3f} [{out[name]['S3_Mice']['lo']:.3f}, {out[name]['S3_Mice']['hi']:.3f}]"
              f" | per mouse " + "/".join(f"{out[name][f'S3_{mm}']['S']:.3f}" for mm in MICE) +
              f" | grid top d45 {out[name]['grid_top']['Mice']} | open obs/pred d45 {out[name]['fit_check_open_obs_pred']['Mice']['ratio']:.2f}",
              flush=True)
    out["explained_share_truncation"] = {
        k: (out["R4"][k]["S"] - out["R3"][k]["S"]) / (1 - out["R3"][k]["S"]) for k in ("S2_Subclone", "S3_Mice")}
    out["n_flagged_tapes"] = len(flagged)
    json.dump(out, open(os.path.join(RES, "capacity_refit_summary.json"), "w"), indent=1)
    pt = pd.DataFrame({"TargetBC": tapes})
    for name in points:
        for a in ("Initial", "Subclone", "Mice"):
            pt[f"{name}_mu_{a}"] = points[name][a][0]
            pt[f"{name}_top_{a}"] = points[name][a][1].astype(int)
    pt.to_csv(os.path.join(RES, "capacity_refit_pertape.tsv.gz"), sep="\t", index=False)
    # figure: drawn by src/65_fig_stage3.py from the summary JSON (T2 style, Justin 2026-11-17); figure() below kept for the record
    print(json.dumps({"explained_share_truncation": out["explained_share_truncation"],
                      "fit_check": {n: out[n]["fit_check_open_obs_pred"] for n in ("R2", "R3", "R4", "R2p")}}, indent=1))


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)


def figure(out, points):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1.1, 1]})
    x = np.array([10, 24, 45])
    xx = np.linspace(0, 45, 50)
    for name, lab in (("R0", "R0  `37` as recorded (hard wall)"), ("R3", "R3  refined table, hard wall (F0)"),
                      ("R4", "R4  refined table, own capacity (F1)")):
        mu = out[name]["median_mu"]
        y = [mu["Initial"], mu["Subclone"], mu["Mice"]]
        a1.plot(np.r_[0, x], np.r_[0, y], color=COL[name], lw=2, marker="o", ms=5, label=lab, zorder=3)
    m10 = out["R4"]["median_mu"]["Initial"]
    a1.plot(xx, m10 * xx / 10, color=COL["R4"], lw=1.2, ls="--", label="R4's day-10 speed held constant (S = 1)", zorder=2)
    for name in ("R0", "R4"):
        a1.annotate(f"S₃ = {out[name]['S3_Mice']['S']:.2f}", (45, out[name]["median_mu"]["Mice"]), xytext=(6, 0),
                    textcoords="offset points", va="center", fontsize=8, color=INK)
    a1.set_xlabel("harvest day", color=INK, fontsize=9); a1.set_ylabel("median per-tape μ̂ (write attempts per tape)", color=INK, fontsize=9)
    a1.set_xticks([0, 10, 24, 45]); a1.set_xlim(0, 52); style(a1)
    a1.legend(frameon=False, fontsize=8, loc="upper left")
    a1.set_title("How far own capacity moves the clock (median tape; days 0, 10, 24, 45)", fontsize=9, color=INK)
    bins = np.linspace(0, 1.4, 57)
    for name, lab in (("R3", "R3 hard wall"), ("R4", "R4 own capacity")):
        r = (points[name]["Mice"][0] / points[name]["Initial"][0] - 1) * 10 / 35
        a2.hist(np.clip(r, 0, 1.4), bins=bins, color=COL[name], alpha=0.55, label=f"{lab}: median {np.median(r):.2f}")
    a2.axvline(1, color=INK2, lw=1, ls="--"); a2.text(1.01, a2.get_ylim()[1] * 0.92, "no slowdown (1)", fontsize=8, color=INK2)
    a2.set_xlabel("per-tape R₃/R₁ = (days 10–45 speed) ÷ (days 0–10 speed); values > 1.4 drawn at 1.4", color=INK, fontsize=9)
    a2.set_ylabel("tapes", color=INK, fontsize=9); style(a2); a2.legend(frameon=False, fontsize=8)
    a2.set_title("Per-tape slowdown, mice pooled (166 tapes)", fontsize=9, color=INK)
    fig.suptitle("Fig 1c-S3. First estimate: closed-short tapes read at their own capacity (F1). APPROXIMATE — the mark check failed, "
                 "so F1's model error is not in the intervals.", fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(FIG, "q0_1c_stage3_refit.png"), dpi=170); plt.close(fig)


if __name__ == "__main__":
    main()
