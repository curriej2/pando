"""Q0 K6-T (approved by Justin 2026-11-14; notes/q0_draft.md "PROPOSAL (2026-11-14): K6-T"): choose tau on a copy-vs-deletion
trade-off.  Reads results/k6s_<arm>.json + k6s_units_<arm>.tsv.gz (src/45, K6-T scoring) and k6_<arm>.json + k6_pairs_<arm>.tsv.gz
(src/43, extended tau grid).  Aggregates only are written.
Per arm and setting: FC (units whose larger clone has >= 20 cells), x = genuine entries deleted (lost entries in units where the cross pair
was a conflict / all unit entries), y = co-held cells resolved (1 - sum R1 / sum R0), K4-shaped outcome Se (caught <=> R1 <= 0.1 R0; re-scored 2026-11-14
after the '< 2 cells' rule failed the pre-set check).  95% intervals: bootstrap over whole clone pairs (Test G) and whole clones (Test C), B = 1,000.
Choice: the SMALLEST tau such that in every arm FC(>= 20) <= 1% and K4-shaped outcome Se >= 0.95; ties -> w_min 2, then the tie rule
with the highest minimum y.  Decisive iff it exists and Subclone's FC upper bound <= 2%; marginal iff only arm-specific or Subclone's
interval crosses 2%; none -> knee + an explicit flip-vs-missing weight (Justin's call).
Writes figures/q0_k6t_map.png, figures/q0_k6t_choice.png, results/k6t_summary.json.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
TIES = {"gt": 0.0, "half": 0.5, "ge": 1.0}
TIE_LAB = {"gt": ">", "half": "½", "ge": "≥"}
ARM_COL = dict(zip(ARMS, ["#7b3294", "#d7301f", "#2c7fb8", "#41ab5d", "#fe9929"]))
B, SEED = 1000, 14112026 + 47
rng = np.random.default_rng(SEED)

J = {a: json.load(open(os.path.join(RES, f"k6s_{a}.json"))) for a in ARMS}
SETS = [tuple([s[0], float(s[1]), int(s[2])]) for s in J[ARMS[0]]["settings"]]
TAUS = sorted({s[1] for s in SETS})
U = {a: pd.read_csv(os.path.join(RES, f"k6s_units_{a}.tsv.gz"), sep="\t", low_memory=False) for a in ARMS}


def boolcol(df, c):
    return df[c].astype(str).isin(["True", "1", "1.0"]).to_numpy()


def boot(cluster, num, den):
    """num, den: (units, settings) arrays; cluster: unit -> cluster id.  Returns (point, lo, hi) per setting of sum(num)/sum(den)."""
    cl, inv = np.unique(cluster, return_inverse=True)
    Nc = np.zeros((len(cl), num.shape[1])); Dc = np.zeros((len(cl), den.shape[1]))
    np.add.at(Nc, inv, num); np.add.at(Dc, inv, den)
    pt = Nc.sum(0) / np.maximum(Dc.sum(0), 1e-12)
    draws = np.empty((B, num.shape[1]))
    for b in range(B):
        w = np.bincount(rng.integers(len(cl), size=len(cl)), minlength=len(cl))
        draws[b] = (w @ Nc) / np.maximum(w @ Dc, 1e-12)
    return pt, np.percentile(draws, 2.5, axis=0), np.percentile(draws, 97.5, axis=0)


res = {}
for a in ARMS:
    u = U[a]
    for c in ("host_n", "host_rec", "donor_rec", "nA", "nB", "f0", "ents"):
        if c in u:
            u[c] = pd.to_numeric(u[c], errors="coerce")
    sc = boolcol(u, "scored")
    C = u[(u["test"] == "C") & sc]
    G = u[(u["test"] == "G") & sc]
    k4 = C[(C["host_n"] >= 20) & (C["host_rec"] >= 0.5) & (C["donor_rec"] >= 0.5)]
    nS = len(SETS)
    # Test G
    ge = (G[["nA", "nB"]].max(axis=1) >= 20).to_numpy()
    Gge = G[ge]
    conf = np.stack([boolcol(Gge, f"conf_{j}") for j in range(nS)], 1).astype(float)
    fc = boot((Gge["A"] + "|" + Gge["B"]).to_numpy(), conf, np.ones_like(conf))
    lost = np.stack([pd.to_numeric(G[f"lostc_{j}"]).to_numpy() for j in range(nS)], 1).astype(float)
    ent = np.repeat(G["ents"].to_numpy()[:, None], nS, 1).astype(float)
    xd = boot((G["A"] + "|" + G["B"]).to_numpy(), lost, ent)
    # Test C (re-scored 2026-11-14, approved): y = 1 - sum R1 / sum R0; caught <=> R1 <= 0.1 R0
    R0 = pd.to_numeric(C["R0"]).to_numpy(float)
    R1 = np.stack([pd.to_numeric(C[f"R1_{j}"]).to_numpy() for j in range(nS)], 1).astype(float)
    R0m = np.repeat(R0[:, None], nS, 1)
    yp = boot(C["clone"].to_numpy(), R0m - R1, R0m)
    k4m = ((C["host_n"] >= 20) & (C["host_rec"] >= 0.5) & (C["donor_rec"] >= 0.5)).to_numpy()
    cok = (R1[k4m] <= 0.1 * R0m[k4m]).astype(float)
    se4 = boot(C["clone"].to_numpy()[k4m], cok, np.ones_like(cok))
    dom = np.stack([boolcol(k4, f"k1_{j}") != boolcol(k4, f"k2_{j}") for j in range(nS)], 1).astype(float)
    oneway_ = ((cok == 1) & (dom == 0)).mean(0)
    res[a] = {"FC": fc, "x": xd, "y": yp, "Se4": se4, "Se4_dom": dom.mean(0), "oneway": oneway_, "n_k4": len(k4), "n_G_ge20_units": int(ge.sum()),
              "n_G_ge20_pairs": int((Gge["A"] + "|" + Gge["B"]).nunique()),
              }

# ---- (Justin 2026-11-14, option a) the pre-set stop check is RETIRED (its premise was wrong: the dominant score is blind to minor branches
# of the losing copy).  Reported instead (chosen AFTER seeing the data, disclosed): one-way sanity -- K4-shaped units caught by the outcome
# score but MISSED by the dominant score, as a share of K4-shaped units; expected small.
stop = {a: float(np.max(np.abs(res[a]["Se4"][0] - res[a]["Se4_dom"]))) for a in ARMS}
oneway = {a: float(np.max(res[a]["oneway"])) for a in ARMS}

# ---- choice
rows = []
for j, s in enumerate(SETS):
    ok = all(res[a]["FC"][0][j] <= 0.01 and res[a]["Se4"][0][j] >= 0.95 for a in ARMS)
    rows.append({"setting": [s[0], s[1], s[2]], "ok_all": ok,
                 "ok_arms": [a for a in ARMS if res[a]["FC"][0][j] <= 0.01 and res[a]["Se4"][0][j] >= 0.95],
                 "min_y": float(min(res[a]["y"][0][j] for a in ARMS)),
                 "per_arm": {a: {k: [float(res[a][k][0][j]), float(res[a][k][1][j]), float(res[a][k][2][j])] for k in ("FC", "x", "y", "Se4")} for a in ARMS}})
cand = sorted([r for r in rows if r["ok_all"]], key=lambda r: (r["setting"][1], r["setting"][2], -r["min_y"]))
choice = cand[0] if cand else None
verdict = None
if choice:
    verdict = "decisive" if choice["per_arm"]["Subclone"]["FC"][2] <= 0.02 else "marginal (Subclone FC interval crosses 2%)"
else:
    arm_specific = {a: next((r["setting"] for r in sorted(rows, key=lambda r: (r["setting"][1], r["setting"][2], -r["min_y"])) if a in r["ok_arms"]), None) for a in ARMS}
    verdict = "none common; arm-specific: " + json.dumps(arm_specific)
summary = {"choice": choice, "verdict": verdict, "n_settings_ok_all": len(cand),
           "counts": {a: {k: res[a][k] for k in ("n_k4", "n_G_ge20_units", "n_G_ge20_pairs")} for a in ARMS},
           "stop_check_retired": {"rule": "mice |outcome - dominant| K4-shaped Se <= 0.05 (retired: premise wrong)", "maxdiff": stop},
           "oneway_sanity": {"rule": "outcome-caught but dominant-missed <= 2% of K4-shaped units (chosen after seeing data)", "max_share": oneway,
                             "pass": all(v <= 0.02 for v in oneway.values())},
           "table": rows}
json.dump(summary, open(os.path.join(RES, "k6t_summary.json"), "w"), indent=1)
TIE = choice["setting"][0] if choice else "half"
WCH = choice["setting"][2] if choice else 2
jch = SETS.index(tuple(choice["setting"])) if choice else SETS.index(("half", 0.1, 2))


def stronger(g1, g2, t, n1, n2, h, w):
    """Direction 1: cells of branch 1 where 2 is at least as strong (k21 / n1); direction 2 the mirror.  Prefer a direction passing the
    count floor (k >= w) with the larger p; else the larger p."""
    k21, k12 = g2 + h * t, g1 + h * t
    p21, p12 = k21 / np.maximum(n1, 1), k12 / np.maximum(n2, 1)
    pass21, pass12 = k21 >= w, k12 >= w
    s21 = np.where(pass21, p21 + 2, p21); s12 = np.where(pass12, p12 + 2, p12)
    use21 = s21 >= s12
    return np.where(use21, n1, n2), np.where(use21, p21, p12)


# ---- Fig 1: the decision map
h = TIES[TIE]
fig, axes = plt.subplots(1, len(ARMS), figsize=(4.3 * len(ARMS), 4.6), sharey=True)
for ax, a in zip(axes, ARMS):
    rp = pd.read_csv(os.path.join(RES, f"k6_pairs_{a}.tsv.gz"), sep="\t", usecols=["gx", "gy", "t", "n_x", "n_y"])
    n_r, p_r = stronger(rp["gx"].to_numpy(float), rp["gy"].to_numpy(float), rp["t"].to_numpy(float), rp["n_x"].to_numpy(float),
                        rp["n_y"].to_numpy(float), h, WCH)
    keep = n_r >= 1
    ax.hexbin(np.log10(n_r[keep]), p_r[keep], gridsize=40, extent=(0, 4.2, 0, 1), bins="log", cmap="Greys", mincnt=1, alpha=0.55, linewidths=0)
    u = U[a]; sc = boolcol(u, "scored")
    for test in ("G", "C"):
        d = u[(u["test"] == test) & sc].copy()
        for c in ("g1", "g2", "pt", "n1", "n2", "codet"):
            if c in d:
                d[c] = pd.to_numeric(d[c], errors="coerce")
        n_, p_ = stronger(d["g1"].to_numpy(), d["g2"].to_numpy(), d["pt"].to_numpy(), d["n1"].to_numpy(), d["n2"].to_numpy(), h, WCH)
        jit = rng.uniform(-0.008, 0.008, len(p_))
        x_ = np.log10(np.maximum(n_, 1)) + rng.uniform(-0.03, 0.03, len(n_))
        if test == "G":
            cf = boolcol(d, f"conf_{jch}")
            sub = np.where(~cf)[0]
            sub = rng.choice(sub, min(1500, len(sub)), replace=False) if len(sub) else sub
            ax.scatter(x_[sub], p_[sub] + jit[sub], s=9, facecolor="none", edgecolor="#e6a23c", lw=0.5, alpha=0.6)
            ax.scatter(x_[cf], p_[cf] + jit[cf], s=22, facecolor="none", edgecolor="#c0392b", lw=1.1)
            nG, nGf = len(d), int(cf.sum())
        else:
            R0d = pd.to_numeric(d["R0"]).to_numpy(float); R1d = pd.to_numeric(d[f"R1_{jch}"]).to_numpy(float)
            co = R1d <= 0.1 * R0d
            called = boolcol(d, f"k1_{jch}") != boolcol(d, f"k2_{jch}")
            resid = ~co & called                         # dominant pair resolved, minor branches of the losing copy left (>10% co-held)
            miss = ~co & ~called
            sz = 6 + 30 * d["codet"].fillna(0).to_numpy()
            ax.scatter(x_[co], p_[co] + jit[co], s=sz[co], c="#1f5fae", alpha=0.55, lw=0)
            ax.scatter(x_[resid], p_[resid] + jit[resid], s=sz[resid], c="#9ecae1", edgecolor="#1f5fae", lw=0.5, alpha=0.8)
            ax.scatter(x_[miss], p_[miss] + jit[miss], s=sz[miss], facecolor="none", edgecolor="#1f5fae", lw=0.8)
            nC, nCm, nCr = len(d), int(miss.sum()), int(resid.sum())
    nn = np.logspace(0, 4.2, 200)
    for tau, al in ((0.1, 0.9), (0.2, 0.7), (0.3, 0.5), (0.5, 0.35)):
        for w, ls in ((2, "-"), (3, "--")):
            ax.plot(np.log10(nn), np.maximum(tau, w / nn), color="k", ls=ls, lw=1, alpha=al)
        ax.text(4.15, tau + 0.01, f"τ={tau}", fontsize=7, ha="right")
    ax.set_title(f"{a}\ncopies {nC}: {nC - nCm - nCr} resolved, {nCr} minor branches left, {nCm} not called\nlineage pairs {nG}: {nGf} falsely called", fontsize=8)
    ax.set_xticks(range(5)); ax.set_xticklabels(["1", "10", "100", "1k", "10k"])
    ax.set_xlabel("n = cells in the branch (log)", fontsize=8); ax.set_ylim(-0.03, 1.03); ax.tick_params(labelsize=7)
axes[0].set_ylabel("p = share of the branch's cells where\nthe other symbol is at least as strong", fontsize=8)
hd = [plt.Line2D([], [], marker="o", ls="", color="#1f5fae", label="copy resolved (≥ 90% of co-held cells; size = co-detection)"),
      plt.Line2D([], [], marker="o", ls="", mfc="#9ecae1", color="#1f5fae", label="copy called, minor branches of the losing copy left"),
      plt.Line2D([], [], marker="o", ls="", mfc="none", color="#1f5fae", label="copy not called"),
      plt.Line2D([], [], marker="o", ls="", mfc="none", color="#e6a23c", label="distinct-lineage pair, kept (subsample)"),
      plt.Line2D([], [], marker="o", ls="", mfc="none", color="#c0392b", label="distinct-lineage pair, falsely called"),
      plt.Line2D([], [], color="k", ls="-", label="boundary p = max(τ, 2/n)"), plt.Line2D([], [], color="k", ls="--", label="w_min = 3")]
fig.legend(handles=hd, loc="upper center", ncol=4, fontsize=7.5, frameon=False)
fig.text(0.5, 0.005, f"A pair is called a copy (conflict) when its point lies ABOVE the boundary. Points drawn at ties {TIE_LAB[TIE]}, "
         f"w_min {WCH}, coloured by the call at τ {SETS[jch][1]}. Grey = all real sibling pairs (density). Pairs never seen together sit at p = 0.",
         ha="center", fontsize=7.5)
fig.tight_layout(rect=(0, 0.03, 1, 0.88))
fig.savefig(os.path.join(FIG, "q0_k6t_map.png"), dpi=150)
plt.close(fig)

# ---- Fig 2: the choice curve + the real edit table
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 5.6))
for a in ARMS:
    R6 = json.load(open(os.path.join(RES, f"k6_{a}.json")))["settings"]
    for w, ls in ((2, "-"), (3, "--")):
        js = [SETS.index((TIE, t, w)) for t in TAUS]
        x = 100 * res[a]["x"][0][js]; y = 100 * res[a]["y"][0][js]
        ax1.plot(x, y, ls=ls, marker="o", ms=4, color=ARM_COL[a], label=a if w == 2 else None)
        if w == WCH:
            ax1.errorbar(x, y, xerr=[x - 100 * res[a]["x"][1][js], 100 * res[a]["x"][2][js] - x],
                         yerr=[y - 100 * res[a]["y"][1][js], 100 * res[a]["y"][2][js] - y], fmt="none", ecolor=ARM_COL[a], alpha=0.35, lw=0.8)
            for t, xi, yi in zip(TAUS, x, y):
                ax1.annotate(f"{t:g}", (xi, yi), fontsize=6, color=ARM_COL[a], xytext=(3, 2), textcoords="offset points")
        rr = sorted([r for r in R6 if r["tie"] == TIE and r["w_min"] == w], key=lambda r: r["tau"])
        ax2.plot([r["tau"] for r in rr], [r["changed_pct_all"] for r in rr], ls=ls, marker="o", ms=3, color=ARM_COL[a])
        ax3.plot([r["tau"] for r in rr], [r["missing_added_pct_all"] for r in rr], ls=ls, marker="o", ms=3, color=ARM_COL[a])
ax1.set_xlabel("genuine entries deleted by false conflicts\n[% of merged-lineage entries; 0 = none]", fontsize=9)
ax1.set_ylabel("co-held cells resolved\n[% of cells holding both copies; 100 = all]", fontsize=9)
ax1.set_title(f"A. Synthetic trade-off (ties {TIE_LAB[TIE]}); labels = τ\nsolid w_min 2, dashed 3; bars = 95% CI (whole clones / pairs)", fontsize=9)
ax1.set_xlim(-0.01, 0.42)
ax2.set_xlabel("τ"); ax2.set_ylabel("entries whose reported sequence changes [% of entries]", fontsize=9)
ax2.set_title("B. Real edit table: changed (≈ flips fixed)", fontsize=9)
ax3.set_xlabel("τ"); ax3.set_ylabel("entries made missing [% of entries]", fontsize=9)
ax3.set_title("C. Real edit table: missing added", fontsize=9)
for ax in (ax1, ax2, ax3):
    ax.grid(alpha=0.25)
if choice:
    for ax in (ax2, ax3):
        ax.axvline(choice["setting"][1], color="k", ls=":", lw=1)
ax1.legend(fontsize=8, frameon=False)
fig.suptitle("K6-T: choosing τ" + (f" — rule picks {choice['setting']}" if choice else " — no setting meets both targets in any arm; read the knee"), fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(os.path.join(FIG, "q0_k6t_choice.png"), dpi=150)
plt.close(fig)
print(json.dumps({"choice": choice["setting"] if choice else None, "verdict": verdict, "n_ok_all": len(cand),
                  "oneway_sanity": summary["oneway_sanity"]}, indent=1))
