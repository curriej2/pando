"""Q0 K6-M read-out (approved by Justin 2026-11-14; notes "PROPOSAL (2026-11-14, rewritten): K6-M").
Reads results/k6s_<arm>.json + k6s_units_<arm>.tsv.gz (src/45, K6-M columns) and results/k6m_real_<arm>.json (src/49).
Budget per arm, per 1,000 unit entries, K6 alone (ties 1/2, tau 0.05, w_min 2) vs each K6-M variant (c, eps):
  copy flips F_C = fl1 (UMI-rule reports from the copy winning fewer cells, majority recomputed); copy missing M_C = mc_all;
  contamination flips F_G = fg1; contamination missing M_G = mgx (genuine entries changed or vanished where the cross pair conflicted --
  counts K6-M's minor-branch drops, which K6-E's lostc cannot see; used for K6 alone too, so the comparison is like for like).
  E_lambda = (F_C + lambda M_C) + (F_G + lambda M_G); Delta E = E(K6-M) - E(K6), paired cluster bootstrap (clones for C, clone pairs for G),
  B = 1,000.
Reading rule (as approved): no-effect = Delta E = 0.  c* = point-estimate minimum of E at lambda 0.5 -- computed per arm AND as one common c
(minimum of the across-arm mean Delta E); the verdict is read at the common c* for eps = 0.02 (eps = 0.05 = sensitivity).
Decisive: Delta E(c*) < 0 with its 95% interval below 0 in every arm, and real-table extra missing <= 1 point of entries.  Marginal: below 0
beyond the interval in some arms and above 0 beyond it in none (=> adopt, stated per arm).  Otherwise do not adopt.
Writes figures/q0_k6m_assign.png, figures/q0_k6m_budget.png, results/k6m_summary.json.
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
ARMS = [a for a in (sys.argv[1:] or ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]) if os.path.exists(os.path.join(RES, f"k6s_{a}.json"))
        and "k6m" in json.load(open(os.path.join(RES, f"k6s_{a}.json")))]
LAMS = [0.25, 0.5, 1.0]
B = 1000
rng = np.random.default_rng(20261114 + 50)
CLAB = {0.0: "c = 0", round(float(np.log(3)), 6): "c = ln 3", round(float(np.log(10)), 6): "c = ln 10"}
CCOL = {0.0: "#9ecae1", round(float(np.log(3)), 6): "#4292c6", round(float(np.log(10)), 6): "#08306b"}


def boolcol(df, c):
    return df[c].astype(str).isin(["True", "1", "1.0"]).to_numpy()


def num(df, c):
    return pd.to_numeric(df[c], errors="coerce").fillna(0).to_numpy(float)


def clus(cluster, mat):
    cl, inv = np.unique(cluster, return_inverse=True)
    out = np.zeros((len(cl), mat.shape[1])); np.add.at(out, inv, mat)
    return out


summary = {"arms": ARMS, "lambdas": LAMS, "B": B, "per_arm": {}}
for a in ARMS:
    J = json.load(open(os.path.join(RES, f"k6s_{a}.json")))
    K = J["k6m"]; off, jb = K["j_offset"], K["base_j"]
    vs = [(float(s[3]), float(s[4])) for s in K["msettings"]]
    js = [jb] + [off + i for i in range(len(vs))]                         # column 0 = K6 alone
    u = pd.read_csv(os.path.join(RES, f"k6s_units_{a}.tsv.gz"), sep="\t", low_memory=False)
    sc = boolcol(u, "scored")
    C, G = u[(u["test"] == "C") & sc], u[(u["test"] == "G") & sc]
    T = len(js)
    bC = np.stack([num(C, "ents")] + [num(C, f"fl1_{j}") for j in js] + [num(C, f"mc_all_{j}") for j in js], 1)
    bG = np.stack([num(G, "ents")] + [num(G, f"fg1_{j}") for j in js] + [num(G, f"mgx_{j}") for j in js], 1)
    cC = clus(C["clone"].astype(str).to_numpy(), bC)
    cG = clus((G["A"].astype(str) + "|" + G["B"].astype(str)).to_numpy(), bG)
    WC = np.stack([np.bincount(rng.integers(len(cC), size=len(cC)), minlength=len(cC)) for _ in range(B)])
    WG = np.stack([np.bincount(rng.integers(len(cG), size=len(cG)), minlength=len(cG)) for _ in range(B)])

    def rates(tot):
        r = 1000 * tot / np.maximum(tot[..., :1], 1e-12)
        return r[..., 1:1 + T], r[..., 1 + T:1 + 2 * T]
    fC, mC = rates(cC.sum(0)); fG, mG = rates(cG.sum(0))
    dfC, dmC = rates(WC @ cC); dfG, dmG = rates(WG @ cG)
    real = json.load(open(os.path.join(RES, f"k6m_real_{a}.json"))) if os.path.exists(os.path.join(RES, f"k6m_real_{a}.json")) else None
    rmap = {}
    if real:
        for r in real["per_setting"]:
            key = "K6" if len(r["setting"]) == 3 else f"{float(r['setting'][3]):.6f}|{float(r['setting'][4])}"
            rmap[key] = r
    out = {"variants": [{"c": c, "eps": e} for c, e in vs], "n_C_clones": int(len(cC)), "n_G_pairs": int(len(cG)),
           "K6": {"copy_flips": fC[0], "copy_missing": mC[0], "contam_flips": fG[0], "contam_missing": mG[0],
                  "real_missing_added_pct": rmap.get("K6", {}).get("missing_added_pct_all"),
                  "real_changed_pct": rmap.get("K6", {}).get("changed_pct_all")},
           "real_gate": real["gate_vs_src43"] if real else None, "K6M": []}
    for i, (c, e) in enumerate(vs, start=1):
        rr = rmap.get(f"{c:.6f}|{e}", {})
        v = {"c": c, "eps": e, "copy_flips": fC[i], "copy_missing": mC[i], "contam_flips": fG[i], "contam_missing": mG[i],
             "copy_flips_ci": np.percentile(dfC[:, i], [2.5, 97.5]).tolist(),
             "real_missing_added_pct": rr.get("missing_added_pct_all"), "real_changed_pct": rr.get("changed_pct_all"),
             "real_extra_missing_pts": (rr["missing_added_pct_all"] - out["K6"]["real_missing_added_pct"]) if rr and out["K6"]["real_missing_added_pct"] is not None else None,
             "real_extra_missing_pts_ge20": (rr["missing_added_pct_>=20"] - rmap["K6"]["missing_added_pct_>=20"]) if rr else None,
             "real_extra_missing_pts_2_19": (rr["missing_added_pct_2-19"] - rmap["K6"]["missing_added_pct_2-19"]) if rr else None,
             "real_branches_dropped": rr.get("k6m_branches_dropped_beyond_k6"), "lam": {}}
        for lam in LAMS:
            E = fC + lam * mC + fG + lam * mG
            dE = dfC + lam * dmC + dfG + lam * dmG
            d = dE[:, i] - dE[:, 0]
            v["lam"][str(lam)] = {"E": float(E[i]), "E_K6": float(E[0]), "dE": float(E[i] - E[0]), "dE_ci": np.percentile(d, [2.5, 97.5]).tolist()}
        out["K6M"].append(v)
    out["assignment"] = K["assignment"]; out["abandon_check"] = K["abandon_check"]
    summary["per_arm"][a] = out

# ---- verdict (eps 0.02 primary, 0.05 sensitivity)
verd = {}
for e in (0.02, 0.05):
    cs = sorted({v["c"] for v in summary["per_arm"][ARMS[0]]["K6M"] if v["eps"] == e})
    per_arm = {a: min(cs, key=lambda c: next(v for v in summary["per_arm"][a]["K6M"] if v["eps"] == e and v["c"] == c)["lam"]["0.5"]["E"]) for a in ARMS}
    rel = {c: np.mean([next(v for v in summary["per_arm"][a]["K6M"] if v["eps"] == e and v["c"] == c)["lam"]["0.5"]["dE"]
                       / summary["per_arm"][a]["K6"]["copy_flips"] for a in ARMS]) for c in cs}
    cstar = min(cs, key=lambda c: rel[c])
    rows = {a: next(v for v in summary["per_arm"][a]["K6M"] if v["eps"] == e and v["c"] == cstar) for a in ARMS}
    below = {a: rows[a]["lam"]["0.5"]["dE_ci"][1] < 0 for a in ARMS}
    above = {a: rows[a]["lam"]["0.5"]["dE_ci"][0] > 0 for a in ARMS}
    realok = all((rows[a]["real_extra_missing_pts"] or 0) <= 1.0 for a in ARMS)
    if all(below.values()) and realok:
        vd = "decisive"
    elif any(below.values()) and not any(above.values()):
        vd = "marginal"
    else:
        vd = "do not adopt"
    verd[str(e)] = {"c_star_common": cstar, "c_star_per_arm": per_arm, "beyond_interval_below0": below, "beyond_interval_above0": above,
                    "real_extra_missing_le_1pt": realok, "abandon_any_arm": any(summary["per_arm"][a]["abandon_check"]["ABANDON"] for a in ARMS),
                    "verdict": vd}
summary["verdict"] = verd
json.dump(summary, open(os.path.join(RES, "k6m_summary.json"), "w"), indent=1, default=float)

# ---- figure 1: assignment check (eps 0.02)
nA = len(ARMS)
NB = ["1", "2", "3-4", "5-9", ">=10"]
fig, axes = plt.subplots(1, nA, figsize=(3.6 * nA, 3.6), squeeze=False)
for ax, a in zip(axes[0], ARMS):
    A = pd.DataFrame(summary["per_arm"][a]["assignment"])
    if not len(A):
        continue
    A = A[A["eps"] == 0.02]
    for c in sorted(A["c"].unique()):
        ck = round(float(c), 6)
        for cp, ls, mk in (("lose", "-", "o"), ("keep", "--", "s")):
            g = A[(A["c"] == c) & (A["copy"] == cp)].set_index("n_bin").reindex(NB)
            ax.plot(range(len(NB)), 100 * g["dropped_share"], ls=ls, marker=mk, ms=4, color=CCOL[ck], lw=1.4)
    tot = A[(A["c"] == A["c"].min())].groupby("copy")["branches"].sum().to_dict()
    ax.set_title(f"{a}  (branches: losing {tot.get('lose', 0)}, kept {tot.get('keep', 0)})", fontsize=9)
    ax.set_xticks(range(len(NB))); ax.set_xticklabels(NB, fontsize=7)
    ax.set_xlabel("leftover branch size [cells]", fontsize=8); ax.set_ylim(-3, 103); ax.grid(alpha=0.25); ax.tick_params(labelsize=7)
axes[0][0].set_ylabel("branches dropped by K6-M [%]", fontsize=8)
h = [plt.Line2D([], [], color="#444", ls="-", marker="o", label="losing copy's branch (should be dropped)"),
     plt.Line2D([], [], color="#444", ls="--", marker="s", label="kept copy's own branch (should be kept)")] + \
    [plt.Line2D([], [], color=CCOL[k], lw=3, label=CLAB[k]) for k in CCOL]
fig.legend(handles=h, loc="upper center", ncol=5, fontsize=8, frameon=False)
fig.text(0.5, 0.005, "Test C, leftover branches at the transplant's divergence node in units where K6 called the copy; true copy known by construction. "
         "ε = 0.02. Good separation = solid lines high, dashed lines low.", ha="center", fontsize=7.5)
fig.tight_layout(rect=(0, 0.03, 1, 0.9))
fig.savefig(os.path.join(FIG, "q0_k6m_assign.png"), dpi=150)
plt.close(fig)

# ---- figure 2: budget (eps 0.02), K6 alone -> K6-M per c
fig, axes = plt.subplots(1, nA, figsize=(3.6 * nA, 3.7), squeeze=False)
for ax, a in zip(axes[0], ARMS):
    d = summary["per_arm"][a]
    x0 = d["K6"]["copy_missing"] + d["K6"]["contam_missing"]; y0 = d["K6"]["copy_flips"] + d["K6"]["contam_flips"]
    ax.scatter([x0], [y0], s=70, color="k", zorder=5, label="K6 alone (τ 0.05)")
    for v in d["K6M"]:
        if v["eps"] != 0.02:
            continue
        ck = round(v["c"], 6)
        x1 = v["copy_missing"] + v["contam_missing"]; y1 = v["copy_flips"] + v["contam_flips"]
        ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="->", color=CCOL[ck], lw=1.2))
        ax.scatter([x1], [y1], s=45, color=CCOL[ck], zorder=6, edgecolor="k", lw=0.4)
    xs = np.array(ax.get_xlim())
    for lam, ls in ((0.5, "--"),):
        ax.plot(xs, y0 + lam * x0 - lam * xs, ls=ls, color="#888", lw=0.8)
    ax.set_xlim(*xs)
    ax.set_title(a, fontsize=10)
    ax.set_xlabel("missing entries added [per 1,000 unit entries]", fontsize=8)
    ax.grid(alpha=0.25); ax.tick_params(labelsize=7)
axes[0][0].set_ylabel("flipped entries [per 1,000 unit entries]\n(copies + contamination)", fontsize=8)
h = [plt.Line2D([], [], color="k", marker="o", ls="", label="K6 alone (τ 0.05, ties ½, w_min 2)")] + \
    [plt.Line2D([], [], color=CCOL[k], marker="o", ls="", label=f"K6-M, {CLAB[k]}") for k in CCOL] + \
    [plt.Line2D([], [], color="#888", ls="--", label="iso-cost through K6, λ = 0.5 (below = better)")]
fig.legend(handles=h, loc="upper center", ncol=5, fontsize=8, frameon=False)
fig.text(0.5, 0.005, "ε = 0.02. Contamination missing counts any genuine entry changed or vanished where the cross pair conflicted (both K6 and K6-M).",
         ha="center", fontsize=7.5)
fig.tight_layout(rect=(0, 0.03, 1, 0.9))
fig.savefig(os.path.join(FIG, "q0_k6m_budget.png"), dpi=150)
plt.close(fig)
print(json.dumps(verd, indent=1, default=float))
