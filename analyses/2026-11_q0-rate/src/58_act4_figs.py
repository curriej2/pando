"""Q0 copies figure set, ACT IV figures (approved by Justin 2026-11-16).  Setting ties 1/2, tau 0.05, w_min 2.
Reads results/k6e_summary.json (half|wmin2), k6_<arm>.json, k6s_units_<arm>.tsv.gz, act4_detail_Mouse1.json + act4_gate.json (src/57).  Writes:
  figures/act4_fig1_budget.png      error budget per arm: Copy Test curve over tau, before-filtering star, tau 0.05 ringed; Contamination Test curve
  figures/act4_fig2_real.png        (a) the Act I example before / after K6 (pairwise shared prefix); (b) real-table cost per arm
  figures/act4_fig3_residuals.png   (a) what is left, (b) Copy Test catch rate vs co-detection, (c) missing by source; caveat box
  results/act4_summary.json
Gates (assert): IV-3a segments sum to the recorded K6-E flips after filtering at tau 0.05 (both tests); IV-2a gate from src/57 passed.
"""
import importlib.util
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
_spec = importlib.util.spec_from_file_location("k6s", os.path.join(HERE, "45_k6_synth.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
JB = S.ALL.index(S.M_BASE)
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
TAU = 0.05
INK, MUTED, GRID, RED = "#222222", "#666666", "#dddddd", "#c0392b"
CC, CG = "#2a6fdb", "#e07b39"           # Copy Test / Contamination Test
CA, CB, COTH = "#2a6fdb", "#e07b39", "#9a9a9a"
ACOL = {"Initial": "#1f3b73", "Subclone": "#d62728", "Mouse1": "#3a9d5d", "Mouse2": "#9467bd", "Mouse3": "#e07b39"}
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
SUM = {"setting": ["half", TAU, 2]}
K6E = json.load(open(os.path.join(RES, "k6e_summary.json")))["families"]["half|wmin2"]


def tb(u, c):
    return u[c].astype(str).eq("True")


# ================================================================ IV-1
def fig1():
    fig, axes = plt.subplots(1, 5, figsize=(18, 4.9))
    s1 = {}
    for ax, a in zip(axes, ARMS):
        d = K6E[a]; taus = d["tau"]; i5 = taus.index(TAU)
        for test, col, lab in (("C", CC, "Copy Test"), ("G", CG, "Contamination Test")):
            f, m = np.array(d[test]["flipped"]), np.array(d[test]["missing"]); f0 = d[test]["flipped_before"]
            ax.plot(m, f, "-o", color=col, ms=3.2, lw=1.4, label=f"{lab} (τ 0.01 → 0.50)")
            ax.scatter([0], [f0], marker="*", s=150, color=col, edgecolor="white", lw=0.6, zorder=4)
            ax.scatter([m[i5]], [f[i5]], s=110, facecolor="none", edgecolor=INK, lw=1.3, zorder=5)
            if test == "C":
                for t in (0.01, 0.2, 0.5):
                    j = taus.index(t)
                    ax.annotate(f"{t:g}", (m[j], f[j]), xytext=(4, 3), textcoords="offset points", fontsize=6.3, color=col)
                ax.annotate("τ 0.05", (m[i5], f[i5]), xytext=(8, -12), textcoords="offset points", fontsize=7, color=INK, weight="bold")
                s1[a] = {"copy_before": f0, "copy_after": float(f[i5]), "copy_removed_pct": 100 * (1 - f[i5] / f0), "copy_missing": float(m[i5]),
                         "contam_before": d["G"]["flipped_before"], "contam_after": d["G"]["flipped"][i5], "contam_missing": d["G"]["missing"][i5]}
        r = s1[a]
        ax.set_title(f"{a}\ncopy flips {r['copy_before']:.0f} → {r['copy_after']:.0f} per 1,000 ({r['copy_removed_pct']:.0f}% removed),"
                     f"\n{r['copy_missing']:.0f} missing per 1,000 at τ 0.05", fontsize=8, loc="left")
        ax.set_xlabel("missing entries per 1,000 unit entries"); ax.set_xlim(left=-3); ax.set_ylim(bottom=-3)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("flipped entries per 1,000 unit entries")
    axes[0].legend(fontsize=6.6, frameon=False, loc="center right")
    fig.text(0.01, 0.99, "Choosing τ: what K6 buys (flips removed) and costs (entries made missing) on the synthetic tests.  ★ = before filtering; "
             "ring = τ 0.05 (the adopted setting); the curve traces τ from 0.50 (upper left) down to 0.01.",
             fontsize=8.5, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(FIG, "act4_fig1_budget.png"), dpi=170)
    plt.close(fig)
    SUM["fig1"] = s1


# ================================================================ IV-2
def lcp(a, b):
    k = 0
    for x, y in zip(a, b):
        if x != y:
            break
        k += 1
    return k


def fig2():
    D = json.load(open(os.path.join(RES, "act4_detail_Mouse1.json")))
    G = json.load(open(os.path.join(RES, "act4_gate.json")))
    assert G["gate_site1_node_equals_act2_case1"], "src/57 gate failed"
    C = D["cells"]
    order0 = sorted(range(len(C)), key=lambda i: ({0: 0, 1: 1}.get(C[i]["copy_before"], 2), C[i]["before"]))
    def grp_after(i):
        ca = C[i]["copy_after"]
        return 3 if ca is None else {1: 0, 0: 1}.get(ca, 2)
    order1 = sorted(range(len(C)), key=lambda i: (grp_after(i), C[i]["after"] or []))
    n = len(C)
    fig = plt.figure(figsize=(17, 7.2))
    cmap = plt.cm.viridis.copy(); cmap.set_bad("#e9e9e9")
    ims = []
    for k, (key, order, ttl) in enumerate((("before", order0, "BEFORE K6: cells grouped by the copy they report"),
                                            ("after", order1, "AFTER K6: same cells, regrouped"))):
        ax = fig.add_axes([0.04 + k * 0.29, 0.12, 0.24, 0.72])
        Mx = np.full((n, n), np.nan)
        for ii, i in enumerate(order):
            for jj, j in enumerate(order):
                a_, b_ = C[i][key], C[j][key]
                if a_ is not None and b_ is not None:
                    Mx[ii, jj] = lcp(a_, b_)
        ims.append(ax.imshow(Mx, cmap=cmap, vmin=0, vmax=6, interpolation="nearest"))
        # group strip
        for ii, i in enumerate(order):
            cp = C[i]["copy_before"] if key == "before" else C[i]["copy_after"]
            col = None if cp is None else {0: CA, 1: CB}.get(cp, COTH)
            ax.add_patch(Rectangle((-3.2, ii - 0.5), 2.2, 1, color=col if col else "white", ec="#999999" if col is None else None, lw=0.4, clip_on=False))
        ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(-3.4, n - 0.5)
        ax.set_title(ttl, fontsize=8.5, loc="left")
        ax.set_xlabel("cell j (same order as rows)", fontsize=7.5); ax.set_ylabel("cell i", fontsize=7.5)
    cax = fig.add_axes([0.575, 0.12, 0.007, 0.72])
    cb = fig.colorbar(ims[0], cax=cax)
    cb.set_label("inserts shared from site 1 until the two reported histories first differ\n(0 = differ at site 1 → look unrelated; 6 = identical; grey = no report)", fontsize=6.8)
    bc, ac = G["before_by_copy_k6_umi_rule"], G["after_by_copy"]
    fig.text(0.04, 0.95, "(a) The Act I clone × tape (Mouse1, " + f"{n} cells) through K6", fontsize=9.5, weight="bold")
    fig.text(0.04, 0.905, f"strip = reported copy: blue A ({bc.get('A', 0)} cells before → {ac.get('A', 0)} after, dropped), orange B ({bc.get('B', 0)} → "
             f"{ac.get('B', 0)}, kept), grey other ({bc.get('other', 0)} → {ac.get('other', 0)}), white = no report after ({ac.get('missing', 0)})",
             fontsize=7.2)
    # (b) real tables
    ax = fig.add_axes([0.67, 0.14, 0.31, 0.62])
    fig.text(0.65, 0.95, "(b) On the real edit tables (τ 0.05), % of ALL entries of the arm", fontsize=9.5, weight="bold")
    s2 = {}
    for i, a in enumerate(ARMS):
        d = json.load(open(os.path.join(RES, f"k6_{a}.json")))
        r = [s for s in d["settings"] if s["tie"] == "half" and abs(s["tau"] - TAU) < 1e-9 and s["w_min"] == 2][0]
        vals = [(r["changed_pct_all"], r["changed_pct_2-19"], r["changed_pct_>=20"]), (r["missing_added_pct_all"], r["missing_added_pct_2-19"], r["missing_added_pct_>=20"])]
        for k, (v, col) in enumerate(zip(vals, ("#5b6b7c", RED))):
            x = i + (k - 0.5) * 0.36
            ax.bar(x, v[0], width=0.34, color=col, alpha=0.85)
            ax.scatter([x - 0.08], [v[1]], marker="v", s=18, color=INK, zorder=3); ax.scatter([x + 0.08], [v[2]], marker="^", s=18, color=INK, zorder=3)
            ax.text(x, max(v) + 0.04, f"{v[0]:.2f}", ha="center", fontsize=6.5, weight="bold")
        ax.text(i, -0.17, f"copies caught\n{r['K4_caught']}/{r['K4_total']}", ha="center", fontsize=6.3, color=MUTED, transform=ax.get_xaxis_transform())
        s2[a] = {"entries": d["entries"], "changed_pct": r["changed_pct_all"], "missing_pct": r["missing_added_pct_all"],
                 "changed_pct_lt20": r["changed_pct_2-19"], "changed_pct_ge20": r["changed_pct_>=20"],
                 "missing_pct_lt20": r["missing_added_pct_2-19"], "missing_pct_ge20": r["missing_added_pct_>=20"], "K4_caught": [r["K4_caught"], r["K4_total"]]}
    ax.set_xticks(range(len(ARMS))); ax.set_xticklabels(ARMS); ax.set_ylabel("% of all entries (cell × tape) in the arm")
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    hh = [Patch(color="#5b6b7c", label="reported history changed"), Patch(color=RED, label="made missing (no report after)"),
          Line2D([], [], marker="v", ls="", color=INK, label="rate within clone × tapes of < 20 cells"),
          Line2D([], [], marker="^", ls="", color=INK, label="rate within clone × tapes of ≥ 20 cells")]
    ax.legend(handles=hh, fontsize=6.6, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
    ax.set_ylim(0, 1.5); ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.65, 0.905, "real-table rates, NOT the per-1,000 synthetic rates of Fig IV-1 (different denominators)", fontsize=7.2, color=MUTED)
    fig.savefig(os.path.join(FIG, "act4_fig2_real.png"), dpi=170)
    plt.close(fig)
    SUM["fig2"] = {"example": {k: G[k] for k in ("n_cells_k6", "n_cells_act1", "before_by_copy_k6_umi_rule", "after_by_copy", "act1_park_winner_by_copy")},
                   "real": s2}


# ================================================================ IV-3
COD = [0, 0.1, 0.2, 0.3, 0.5, 1.0001]
COD_LAB = ["< 0.1", "0.1–0.2", "0.2–0.3", "0.3–0.5", "≥ 0.5"]


def fig3():
    fig = plt.figure(figsize=(18, 6.6))
    axA = fig.add_axes([0.04, 0.14, 0.27, 0.68]); axB = fig.add_axes([0.37, 0.40, 0.25, 0.42]); axB2 = fig.add_axes([0.37, 0.14, 0.25, 0.19]); axC = fig.add_axes([0.68, 0.36, 0.16, 0.46])
    s3 = {}
    for i, a in enumerate(ARMS):
        u = pd.read_csv(os.path.join(RES, f"k6s_units_{a}.tsv.gz"), sep="\t", low_memory=False)
        sc = tb(u, "scored")
        C = u[(u["test"] == "C") & sc]; Gd = u[(u["test"] == "G") & sc]
        called = tb(C, f"conf_{JB}") & (tb(C, f"k1_{JB}") != tb(C, f"k2_{JB}"))
        eC, eG = C["ents"].sum(), Gd["ents"].sum()
        fcall = 1000 * C.loc[called, f"fl1_{JB}"].sum() / eC
        fun = 1000 * C.loc[~called, f"fl1_{JB}"].sum() / eC
        fg = 1000 * Gd[f"fg1_{JB}"].sum() / eG
        mc = 1000 * C[f"mc_all_{JB}"].sum() / eC; mg = 1000 * Gd[f"lostc_{JB}"].sum() / eG
        d = K6E[a]; i5 = d["tau"].index(TAU)
        assert np.isclose(fcall + fun, d["C"]["flipped"][i5]) and np.isclose(fg, d["G"]["flipped"][i5]), a
        assert np.isclose(mc, d["C"]["missing"][i5]) and np.isclose(mg, d["G"]["missing"][i5]), a
        bot = 0
        for v, col, lab in ((fcall, CC, "copy, called — leak through small untested branches"), (fun, "#9ec1f2", "copy, not called — too weak to call"),
                            (fg, CG, "contamination — out of K6's reach")):
            axA.bar(i, v, bottom=bot, color=col, width=0.6, label=lab if i == 0 else None, edgecolor="white", lw=0.6)
            if v >= 3:
                axA.text(i, bot + v / 2, f"{v:.0f}", ha="center", va="center", fontsize=6.6, color="white" if col != "#9ec1f2" else INK)
            bot += v
        axA.text(i, bot + 2, f"{bot:.0f}", ha="center", fontsize=7, weight="bold")
        axA.text(i, -0.13, f"before: {d['C']['flipped_before']:.0f} | {d['G']['flipped_before']:.1f}", ha="center", fontsize=6.3, color=MUTED,
                 transform=axA.get_xaxis_transform())
        # (b) RE-PROPOSAL (approved 2026-11-16): share of copy flips removed by K6 within each co-detection bin, 1 - sum fl1 / sum fl0,
        #     and missing added per 1,000 unit entries in the bin; flip-weighted over bins = IV-1's "% removed" (gate)
        cb = pd.cut(C["codet"], COD, right=False, labels=COD_LAB)
        assert cb.notna().all(), a
        g0 = C[f"fl0"].groupby(cb, observed=False).sum(); g1 = C[f"fl1_{JB}"].groupby(cb, observed=False).sum()
        gm = C[f"mc_all_{JB}"].groupby(cb, observed=False).sum(); ge = C["ents"].groupby(cb, observed=False).sum()
        nn = C["fl0"].groupby(cb, observed=False).size()
        rem = 1 - g1 / g0.where(g0 > 0)
        assert np.isclose(1 - g1.sum() / g0.sum(), 1 - d["C"]["flipped"][i5] / d["C"]["flipped_before"]), a
        xo = (i - 2) * 0.06
        axB.plot(np.arange(len(COD_LAB)) + xo, rem.to_numpy(), "-o", color=ACOL[a], ms=4, lw=1.5, label=a)
        axB2.plot(np.arange(len(COD_LAB)) + xo, (1000 * gm / ge).to_numpy(), "-o", color=ACOL[a], ms=3, lw=1.1)
        catch = {k: [float(r_), int(f0_), int(n_), float(1000 * m_ / e_)] for k, r_, f0_, n_, m_, e_ in
                 zip(COD_LAB, rem.to_numpy(), g0.to_numpy(), nn.to_numpy(), gm.to_numpy(), ge.to_numpy())}
        # (c) cost by source
        axC.bar(i - 0.18, mc, width=0.34, color=CC, label="Copy Test: cells left without a report" if i == 0 else None)
        axC.bar(i + 0.18, mg, width=0.34, color=CG, label="Contamination Test: false-conflict deletions" if i == 0 else None)
        axC.text(i + 0.18, mg + 1.5, f"{mg:.1f}", ha="center", fontsize=6.2)
        s3[a] = {"copy_called_flips": fcall, "copy_uncalled_flips": fun, "contam_flips": fg, "called_share_of_copy_flips": fcall / (fcall + fun),
                 "copy_missing": mc, "contam_deleted": mg, "by_codet_removed_flips0_units_missing": catch}
    axA.set_xticks(range(len(ARMS))); axA.set_xticklabels(ARMS); axA.set_ylabel("flipped entries left after K6, per 1,000 unit entries")
    axA.legend(fontsize=6.6, frameon=False, loc="upper right"); axA.spines[["top", "right"]].set_visible(False)
    axA.set_title("(a) What is left after K6 (τ 0.05)", fontsize=9.5, weight="bold", loc="left")
    axA.text(-0.45, -0.2, "before filtering: copy | contamination", fontsize=6.3, color=MUTED, transform=axA.get_xaxis_transform())
    axB.set_xticks(range(len(COD_LAB))); axB.set_xticklabels([]); axB.set_ylim(0, 1.02)
    axB.set_ylabel("share of copy flips removed by K6\n(0 = none, 1 = all)")
    axB.legend(fontsize=6.8, frameon=False, loc="lower right", ncol=2); axB.spines[["top", "right"]].set_visible(False)
    axB.set_title("(b) Copy Test, by how often both copies are seen in the same cell", fontsize=9.5, weight="bold", loc="left")
    axB2.set_xticks(range(len(COD_LAB))); axB2.set_xticklabels(COD_LAB)
    axB2.set_xlabel("co-detection of the planted copy = cells holding both copies / cells holding either")
    axB2.set_ylabel("missing added\nper 1,000 entries"); axB2.spines[["top", "right"]].set_visible(False)
    axC.set_xticks(range(len(ARMS))); axC.set_xticklabels(ARMS, rotation=30, fontsize=7); axC.set_ylabel("missing entries per 1,000 unit entries")
    axC.legend(fontsize=6.4, frameon=False, loc="upper left", bbox_to_anchor=(0, 1.0)); axC.spines[["top", "right"]].set_visible(False)
    axC.set_title("(c) The cost, by source", fontsize=9.5, weight="bold", loc="left")
    axT = fig.add_axes([0.855, 0.14, 0.14, 0.7]); axT.axis("off")
    axT.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0.02", fc="#fff8e6", ec="#e0b860", transform=axT.transAxes))
    axT.text(0.05, 0.96, "Caveats", fontsize=9, weight="bold", va="top", transform=axT.transAxes)
    axT.text(0.05, 0.88, "• Initial: planted copies are less\n  balanced than its real ones\n  (minority UMI share 0.39 vs 0.51),\n"
             "  so its Copy Test numbers are\n  the least realistic.\n\n"
             "• Subclone: the false conflicts\n  may not be stray molecules —\n  in the Act III example the other\n  clone's history was often as\n"
             "  strong as the cell's own\n  (untested).\n\n"
             "• 'Too weak to call' includes\n  copies left untested by the\n  2-cell floor (w_min question\n  parked).\n\n"
             "• All rates here are conditional\n  on a copy / contaminant being\n  present: they are not edit-table\n  prevalences.",
             fontsize=6.9, va="top", transform=axT.transAxes)
    fig.text(0.04, 0.95, "What is left: per 1,000 entries of the synthetic units, adopted setting (ties ½, τ 0.05, w_min 2)", fontsize=8.5, color=MUTED)
    fig.savefig(os.path.join(FIG, "act4_fig3_residuals.png"), dpi=170)
    plt.close(fig)
    SUM["fig3"] = s3
    SUM["gate_fig3"] = ("PASS: called + uncalled copy flips, contamination flips and both missing counts equal k6e_summary (half|wmin2, tau 0.05); "
                        "IV-3b flip-weighted share removed equals IV-1's share removed in every arm")


if __name__ == "__main__":
    fig1(); fig3(); fig2()
    json.dump(SUM, open(os.path.join(RES, "act4_summary.json"), "w"), indent=1, default=float)
    print(json.dumps({k: SUM[k] for k in ("fig1", "fig3")}, indent=0, default=lambda x: round(float(x), 2))[:4000])
