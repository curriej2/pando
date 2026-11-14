"""Q0 K6-E (approved by Justin 2026-11-14; notes/q0_draft.md "PROPOSAL (2026-11-14): K6-E" + the flip-rule amendment of the same day):
an error budget, flipped vs missing entries, to fix tau.  Reads results/k6s_units_<arm>.tsv.gz written by src/45 (K6-E columns).

Per synthetic unit (truth known), counts of ENTRIES (cell x tape):
  Test C (copies)       F_C = cells whose UMI-rule report comes from the copy that wins FEWER cells (Justin's rule; majority recomputed
                        in the state scored: before = unfiltered reports, after = filtered reports).  Before: fl0, after: fl1_j.
                        M_C = cells with a report before filtering and none after, whole unit (mc_all_j, as proposed); the version
                        restricted to cells whose baseline report lies inside the transplanted pair (mc_j) is reported alongside.
  Test G (contamination) F_G = recipient cells whose UMI-rule report passes through the OTHER clone's dominant symbol (fg0 / fg1_j).
                        M_G = genuine entries whose report went through a dropped dominant symbol and changed or vanished, counted only
                        where the cross pair was a conflict (lostc_j, as proposed); vanished-only (mg_j) alongside.
Rates per 1,000 unit entries: f = 1000 sum F / sum entries, m = 1000 sum M / sum entries.  E_lambda = f + lambda m;  E = E_C + E_G.
95% intervals: bootstrap over whole clones (C) and clone pairs (G), B = 1,000, C and G resampled independently in the same draw.
Reading rule (as approved): no-effect = the before point.  Decisive: one tau* (+- one grid step) for all lambda <= 0.5 in every arm, AND E at
tau* below the neighbouring grid steps beyond their intervals -- implemented as the paired bootstrap difference E(neighbour) - E(tau*) having
a 95% interval above 0.  Marginal: tau* differs by arm, or E is flat (paired difference to the minimum includes 0) across >= 3 grid steps;
then take the lowest tau in the flat region.
Writes figures/q0_k6e_budget.png and results/k6e_summary.json.  Seconds.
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
ARMS = [a for a in (sys.argv[1:] or ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"])
        if os.path.exists(os.path.join(RES, f"k6s_units_{a}.tsv.gz"))]
LAMS = [0.25, 0.5, 1.0]
MAIN = ("half", 2)                     # figure family (ties 1/2, w_min 2); every family is in the JSON
B = 1000
rng = np.random.default_rng(20261114)

J = {a: json.load(open(os.path.join(RES, f"k6s_{a}.json"))) for a in ARMS}
SETS = [(s[0], float(s[1]), int(s[2])) for s in J[ARMS[0]]["settings"]]
FAMS = sorted({(s[0], s[2]) for s in SETS})


def boolcol(df, c):
    return df[c].astype(str).isin(["True", "1", "1.0"]).to_numpy()


def num(df, c):
    return pd.to_numeric(df[c], errors="coerce").fillna(0).to_numpy(float)


def clus(cluster, mat):
    cl, inv = np.unique(cluster, return_inverse=True)
    out = np.zeros((len(cl), mat.shape[1])); np.add.at(out, inv, mat)
    return out


def draws(Cc, nC):
    """Cc: (clusters, cols) summed counts.  Returns point (cols,) and bootstrap totals (B, cols)."""
    W = np.stack([np.bincount(rng.integers(nC, size=nC), minlength=nC) for _ in range(B)])
    return Cc.sum(0), W @ Cc


summary = {"arms": ARMS, "lambdas": LAMS, "B": B, "families": {}}
plotdat = {}
for a in ARMS:
    u = pd.read_csv(os.path.join(RES, f"k6s_units_{a}.tsv.gz"), sep="\t", low_memory=False)
    sc = boolcol(u, "scored")
    C = u[(u["test"] == "C") & sc]
    G = u[(u["test"] == "G") & sc]
    for fam in FAMS:
        idx = [j for j, s in enumerate(SETS) if (s[0], s[2]) == fam]
        taus = [SETS[j][1] for j in idx]
        # columns: [entries, F_before, F_after x T, M x T, M_alt x T]
        def block(D, F0, F1p, Mp, Malt):
            cols = [num(D, "ents"), num(D, F0)] + [num(D, f"{F1p}_{j}") for j in idx] + \
                   [num(D, f"{Mp}_{j}") for j in idx] + [num(D, f"{Malt}_{j}") for j in idx]
            return np.stack(cols, 1)
        bC = block(C, "fl0", "fl1", "mc_all", "mc")
        bG = block(G, "fg0", "fg1", "lostc", "mg")
        cC = clus(C["clone"].astype(str).to_numpy(), bC)
        cG = clus((G["A"].astype(str) + "|" + G["B"].astype(str)).to_numpy(), bG)
        pC, dC = draws(cC, len(cC))
        pG, dG = draws(cG, len(cG))
        T = len(idx)

        def rates(tot):          # tot (..., cols) -> f0, f (T), m (T), malt (T) per 1,000 entries
            e = np.maximum(tot[..., :1], 1e-12)
            r = 1000 * tot / e
            return r[..., 1], r[..., 2:2 + T], r[..., 2 + T:2 + 2 * T], r[..., 2 + 2 * T:2 + 3 * T]
        fC0, fC, mC, mCa = rates(pC); dfC0, dfC, dmC, _ = rates(dC)
        fG0, fG, mG, mGa = rates(pG); dfG0, dfG, dmG, _ = rates(dG)
        keepmin = float(np.mean([boolcol(C, f"keepmin_{j}").mean() for j in idx])) if len(C) else None
        kmc = [float(boolcol(C, f"keepmin_{j}").sum() / max(1, (boolcol(C, f"k1_{j}") != boolcol(C, f"k2_{j}")).sum())) for j in idx]
        out = {"tau": taus, "n_C_units": int(len(C)), "n_C_clones": int(len(cC)), "n_G_units": int(len(G)), "n_G_pairs": int(len(cG)),
               "C": {"flipped_before": fC0, "flipped": fC.tolist(), "missing": mC.tolist(), "missing_pair_only": mCa.tolist(),
                     "flipped_ci": np.percentile(dfC, [2.5, 97.5], 0).T.tolist(), "missing_ci": np.percentile(dmC, [2.5, 97.5], 0).T.tolist(),
                     "kept_copy_winning_fewer_cells_share_of_calls": kmc},
               "G": {"flipped_before": fG0, "flipped": fG.tolist(), "missing": mG.tolist(), "missing_vanished_only": mGa.tolist(),
                     "flipped_ci": np.percentile(dfG, [2.5, 97.5], 0).T.tolist(), "missing_ci": np.percentile(dmG, [2.5, 97.5], 0).T.tolist()},
               "lam": {}}
        for lam in LAMS:
            E = (fC + lam * mC) + (fG + lam * mG)
            dE = (dfC + lam * dmC) + (dfG + lam * dmG)                     # (B, T)
            E0 = fC0 + fG0
            k = int(np.argmin(E))
            diff = dE - dE[:, [k]]                                         # paired: E(tau) - E(tau*)
            lo, hi = np.percentile(diff, [2.5, 97.5], 0)
            flat = [i for i in range(T) if lo[i] <= 0]                     # indistinguishable from the minimum (includes tau*)
            nb = [i for i in (k - 1, k + 1) if 0 <= i < T]
            sharp = all(lo[i] > 0 for i in nb)
            out["lam"][str(lam)] = {"E": E.tolist(), "E_ci": np.percentile(dE, [2.5, 97.5], 0).T.tolist(), "E_before": E0,
                                    "E_C": (fC + lam * mC).tolist(), "E_G": (fG + lam * mG).tolist(),
                                    "tau_star": taus[k], "sharp_vs_neighbours": bool(sharp),
                                    "flat_taus": [taus[i] for i in flat], "lowest_flat_tau": taus[min(flat)],
                                    "diff_to_star_ci": np.stack([lo, hi], 1).tolist()}
        summary["families"].setdefault(f"{fam[0]}|wmin{fam[1]}", {})[a] = out
        if fam == MAIN:
            plotdat[a] = out

# ---- verdicts per family
verd = {}
for fk, arms in summary["families"].items():
    taus = arms[ARMS[0]]["tau"]
    stars = {a: {l: arms[a]["lam"][str(l)]["tau_star"] for l in LAMS} for a in ARMS}
    lowflat = {a: {l: arms[a]["lam"][str(l)]["lowest_flat_tau"] for l in LAMS} for a in ARMS}
    sel = [stars[a][l] for a in ARMS for l in (0.25, 0.5)]
    ii = [taus.index(t) for t in sel]
    one = max(ii) - min(ii) <= 1
    sharp = all(arms[a]["lam"][str(l)]["sharp_vs_neighbours"] for a in ARMS for l in (0.25, 0.5))
    flat3 = any(len(arms[a]["lam"][str(l)]["flat_taus"]) >= 3 for a in ARMS for l in (0.25, 0.5))
    v = "decisive" if (one and sharp) else "marginal"
    rec = (min(lowflat[a][l] for a in ARMS for l in (0.25, 0.5)) if v == "marginal" else taus[min(ii)])
    verd[fk] = {"tau_star": stars, "lowest_flat_tau": lowflat, "one_tau_within_one_step": one, "all_sharp": sharp,
                "flat_ge3_somewhere": flat3, "verdict": v, "tau_by_rule": rec}
summary["verdicts"] = verd
json.dump(summary, open(os.path.join(RES, "k6e_summary.json"), "w"), indent=1, default=float)

# ---- figure: main family
LC = {0.25: "#9aa5b1", 0.5: "#5b6b7c", 1.0: "#1f2a36"}
COL = {"C": "#2a6fdb", "G": "#e07b39", "tot": "#222222"}
nA = len(ARMS)
fig, axes = plt.subplots(2, nA, figsize=(3.9 * nA, 7.2), gridspec_kw={"height_ratios": [3, 1.4]}, squeeze=False)
for col, a in enumerate(ARMS):
    d = plotdat[a]; taus = d["tau"]; ax = axes[0][col]
    for t, lab in (("C", "copies (Test C)"), ("G", "contamination (Test G)")):
        x, y = np.array(d[t]["missing"]), np.array(d[t]["flipped"])
        ax.plot(x, y, "-o", color=COL[t], ms=4, lw=1.5, label=lab)
        ax.scatter([0], [d[t]["flipped_before"]], marker="*", s=110, color=COL[t], edgecolor="k", lw=0.5, zorder=5)
        for i, tau in enumerate(taus):
            if tau in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5):
                ax.annotate(f"{tau:g}", (x[i], y[i]), textcoords="offset points", xytext=(4, 3), fontsize=6.5, color=COL[t])
    xt = np.array(d["C"]["missing"]) + np.array(d["G"]["missing"]); yt = np.array(d["C"]["flipped"]) + np.array(d["G"]["flipped"])
    ax.plot(xt, yt, "-s", color=COL["tot"], ms=3.5, lw=1.2, label="sum (decision)")
    ax.scatter([0], [d["C"]["flipped_before"] + d["G"]["flipped_before"]], marker="*", s=150, color="k", zorder=6, label="before filtering")
    xmax = max(xt.max(), 1e-3) * 1.25
    for lam in LAMS:
        k = taus.index(d["lam"][str(lam)]["tau_star"])
        c0 = yt[k] + lam * xt[k]
        xs = np.linspace(0, xmax, 50)
        ax.plot(xs, c0 - lam * xs, ls="--", lw=0.8, color=LC[lam], label=f"iso-cost λ={lam:g} through τ*={taus[k]:g}")
    ax.set_xlim(0, xmax); ax.set_ylim(0, None)
    ax.set_title(a, fontsize=10)
    ax.set_xlabel("missing entries added [per 1,000 unit entries]", fontsize=8)
    if col == 0:
        ax.set_ylabel("flipped entries [per 1,000 unit entries]\n(UMI-rule reports of the wrong copy / lineage)", fontsize=8)
    ax.grid(alpha=0.25); ax.tick_params(labelsize=7)
    ax2 = axes[1][col]
    for lam in LAMS:
        L = d["lam"][str(lam)]; E = np.array(L["E"]); ci = np.array(L["E_ci"])
        ax2.plot(taus, E, "-o", ms=3, color=LC[lam], label=f"λ={lam:g}")
        ax2.fill_between(taus, ci[:, 0], ci[:, 1], color=LC[lam], alpha=0.15, lw=0)
    ax2.set_xlabel("τ (copy threshold on p = w / n)", fontsize=8)
    if col == 0:
        ax2.set_ylabel("E = flipped + λ·missing\n[per 1,000 entries, C + G]", fontsize=8)
    ax2.grid(alpha=0.25); ax2.tick_params(labelsize=7)
h, l = axes[0][0].get_legend_handles_labels()
keep = [i for i, s in enumerate(l) if not s.startswith("iso-cost")]
h2 = [plt.Line2D([], [], ls="--", color=LC[x], label=f"iso-cost line, λ = {x:g}") for x in LAMS]
fig.legend([h[i] for i in keep] + h2, [l[i] for i in keep] + [x.get_label() for x in h2], loc="upper center", ncol=7, fontsize=8, frameon=False)
fig.text(0.5, 0.005, "Stars at x = 0 = before filtering (the no-effect point). Lower-left is better. Iso-cost lines pass through the τ minimising "
         "E for that λ (λ = cost of a missing entry relative to a flipped one). Ties ½, w_min 2. Bands = 95% bootstrap over clones / clone pairs.",
         ha="center", fontsize=7.5)
fig.tight_layout(rect=(0, 0.025, 1, 0.94))
fig.savefig(os.path.join(FIG, "q0_k6e_budget.png"), dpi=150)
plt.close(fig)
print(json.dumps({k: {"verdict": v["verdict"], "tau_by_rule": v["tau_by_rule"], "tau_star": v["tau_star"]} for k, v in verd.items()}, indent=0))
