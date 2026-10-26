#!/usr/bin/env python3
r"""
09_showcase.py -- presentation examples "what a posterior gives you" (Justin's go 2026-10-26; proposal in the session record,
benchmark README "Showcase"). Truth shown, Park's estimates NOT shown (a Park version comes later, on request).

  check     the gate, AMENDED 2026-10-26 (Justin): split R-hat (<= 1.01) and bulk / tail ESS (>= 400), chains' second halves
            truncated to a common length, on what each figure REPORTS plus the log posterior (S0603: indicator k = m^F;
            dating clones: liver-MRCA day and its parent's day). The 8 stored parameter scalars are diagnosed and recorded as
            caveats, not gating (the dropout hyper-level mu fails in 17 of 22 converged clones: the toy's known slow direction,
            engine CLAUDE.md section 10). S0603 is kept by Justin's choice as a declared exception if its indicator falls short
            (ESS 361 at the first check); its P(k) is shown with Monte Carlo error. Writes results/showcase_check.json.
  figures   A1 the three orders of the two big liver groups and the lung group between them, each seeding marked (S0603;
            shown FIRST); A2 P(k) posterior + prior statement (S0603); B liver-MRCA day and seeding window, early vs late (S0363, S0403; S0361 / S0401 swapped out by the original gate); C the same under the
            tree prior with rho x10 / x0.1. D is 38_posterior_views.py --bench S0363 --final. (The S0603 consensus was dropped
            from the set 2026-10-26: it collapses the unresolved order into a polytomy and its layout places the two liver
            groups side by side, which reads as one seeding.)

Definitions (as in the proposal):
  P(k = j)       share of posterior draws whose Fitch count of lung->liver changes (lung root) equals j; draws = second halves of
                 every chain, pooled.
  prior P(k = j) the same count on topologies from the tree prior alone (uniform ranked trees = random pair merges; the
                 sampler's topology prior given heights, Yule-Harding marginally), same organ labels.
  MRCA day       45 x (1 - h) of the most recent common ancestor of all liver cells on a draw (day 0 = Cre, 45 = harvest).
  seeding window parent-of-MRCA day -> MRCA day on a draw (the founder sits somewhere on that branch).
  E (edits)      expected new slots filled on a branch, summed over the k tapes: sum_z E[min(X_z(t1),N)] - E[min(X_z(t0),N)],
                 X_z(t) ~ Pois(r_z Lam_T W(t)), at the simulation's TRUE r_z, Lam_T, W; before dropout.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import pathlib
from collections import Counter

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
OURS, SIMS, FIG = ROOT / "results" / "ours", ROOT / "results" / "sims", ROOT / "figures"
PD = ROOT / "results" / "park_dating"
LIVER_C, LUNG_C, POST_C, PRIOR_C = "#c2410c", "#1f4e8c", "#1f4e8c", "#9ca3af"
SCALARS = ["logdensity", "loglik", "Lam", "sigma_r", "gm_absrate", "Hbar", "mu", "sigma_a", "sigma_b", "mean_logit"]
COUNT_CLONE, EARLY, LATE = "S0603", "S0363", "S0403"
ARMS = (("tree prior as simulated", ""), ("rho x10", "_rho10x"), ("rho x0.1", "_rho0.1x"))
plt.rcParams.update({"font.size": 12})


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


DR = load_mod("dating_report", ROOT / "src" / "07_dating_report.py")


def chains(clone, suffix=""):
    out = []
    for f in sorted(OURS.glob(f"{clone}_ch[0-3]{suffix}.npz")):
        if suffix == "" and "rho" in f.name:
            continue
        with np.load(f) as z:                         # load every array once: indexing an NpzFile re-decompresses per access
            out.append((json.loads(f.with_suffix(".json").read_text()), {k: z[k] for k in z.files}))
    return out


def halves(runs, key):
    """(chains, draws) second halves truncated to a common length."""
    m = min(len(z["k"]) - len(z["k"]) // 2 for _, z in runs)
    return np.stack([np.asarray(z[key][len(z["k"]) // 2:][:m], float) for _, z in runs])


def full_h(h, n):
    return np.concatenate([np.zeros(n), np.asarray(h, float)])


def masks(parent, h, n):
    m = [0] * len(parent)
    for v in range(n):
        m[v] = 1 << v
    for v in np.argsort(h, kind="stable"):
        if parent[v] >= 0:
            m[parent[v]] |= m[v]
    return m


def mrca_series(runs, liver, n):
    """(chains, draws) liver-MRCA day and parent day, second halves truncated to a common length."""
    m = min(len(z["k"]) - len(z["k"]) // 2 for _, z in runs)
    md, pd = np.zeros((len(runs), m)), np.zeros((len(runs), m))
    for c, (_, z) in enumerate(runs):
        P, H = z["parent"], z["h"]
        s = len(P) // 2
        for j in range(m):
            md[c, j], pd[c, j] = DR.mrca_days(P[s + j].astype(np.int64), H[s + j].astype(float), liver, n)
    return md, pd


def diag(x):
    import arviz_stats as az
    x = x[..., None]
    return dict(rhat=float(np.atleast_1d(az.rhat(x))[0]), ess_bulk=float(np.atleast_1d(az.ess(x))[0]),
                ess_tail=float(np.atleast_1d(az.ess(x, method="tail", prob=(0.05, 0.95)))[0]))


def truth(clone):
    return json.loads((SIMS / f"{clone}.json").read_text()), np.load(SIMS / f"{clone}.npz")


# ---------------------------------------------------------------------------------------------------------------
# gate
# ---------------------------------------------------------------------------------------------------------------

def check():
    res = {}
    todo = [(COUNT_CLONE, "")] + [(c, s) for c in (EARLY, LATE) for _, s in ARMS]
    for clone, suf in todo:
        runs = chains(clone, suf)
        meta, arr = truth(clone)
        n = meta["n"]
        q = {k: halves(runs, k) for k in SCALARS}
        if clone == COUNT_CLONE:
            q["k_equals_mF"] = (halves(runs, "k") == meta["mF"]).astype(float)
        else:
            liver = np.nonzero(arr["organ"] == 1)[0]
            q["liver_MRCA_day"], q["parent_day"] = mrca_series(runs, liver, n)
        rows = {k: diag(v) for k, v in q.items()}
        bad = {k: v for k, v in rows.items() if v["rhat"] > 1.01 or v["ess_bulk"] < 400 or v["ess_tail"] < 400}
        gating = [k for k in bad if k not in SCALARS[1:]]
        key = clone + (suf or "")
        res[key] = dict(chains=len(runs), draws_per_chain=int(q["loglik"].shape[1]), quantities=rows,
                        gate_failing=sorted(gating), caveat_failing=sorted(set(bad) - set(gating)))
        fmt = lambda ks: ", ".join(f"{k} (R {bad[k]['rhat']:.3f}, bulk {bad[k]['ess_bulk']:.0f}, tail {bad[k]['ess_tail']:.0f})"
                                   for k in ks) or "none"
        print(f"{key:16s} chains {len(runs)} x {q['loglik'].shape[1]} draws; GATE failing: {fmt(gating)}; "
              f"caveats: {fmt(sorted(set(bad) - set(gating)))}", flush=True)
    (ROOT / "results" / "showcase_check.json").write_text(json.dumps(res, indent=1))


# ---------------------------------------------------------------------------------------------------------------
# A: how many seedings (S0603)
# ---------------------------------------------------------------------------------------------------------------

def fitch_k(parent, organ, n):
    kids = [[] for _ in parent]
    for v, p in enumerate(parent):
        if p >= 0:
            kids[p].append(v)
    INF = 10 ** 9
    cost = np.zeros((len(parent), 2), np.int64)
    order = []
    stack = [len(parent) - 1]
    while stack:
        v = stack.pop()
        order.append(v)
        stack += kids[v]
    for v in reversed(order):
        if v < n:
            cost[v] = (0, INF) if organ[v] == 0 else (INF, 0)
        else:
            for s in (0, 1):
                cost[v, s] = sum(min(cost[c, s], cost[c, 1 - s] + 1) for c in kids[v])
    return int(cost[len(parent) - 1, 0])


def prior_k(organ, n, draws, rng):
    out = []
    for _ in range(draws):
        parent = -np.ones(2 * n - 1, np.int64)
        live = list(range(n))
        for v in range(n, 2 * n - 1):
            i, j = rng.choice(len(live), 2, replace=False)
            parent[live[i]] = parent[live[j]] = v
            live = [x for t, x in enumerate(live) if t not in (i, j)] + [v]
        out.append(fitch_k(parent, organ, n))
    return np.array(out)


def expected_edits(meta, t0, t1):
    from scipy import stats as st
    r = np.asarray(meta["tape_r"], float)
    kap, om = np.asarray(meta["rate_knots"], float), np.asarray(meta["rate_levels"], float)
    om = om / np.sum(om * np.diff(kap))
    W = lambda t: np.interp(t, kap, np.concatenate([[0.0], np.cumsum(om * np.diff(kap))]))
    fill = lambda t: sum(st.poisson.sf(j, r * meta["Lam_T"] * W(t)) for j in range(6)).sum()
    return float(fill(t1) - fill(t0)), float((r * meta["Lam_T"] * (W(t1) - W(t0))).sum())


def figure_A(out):
    meta, arr = truth(COUNT_CLONE)
    n, organ = meta["n"], arr["organ"]
    L = sum(1 << int(v) for v in np.nonzero(organ == 1)[0])
    P0, h0 = arr["parent"].astype(np.int64), 1 - arr["t"]
    m0 = masks(P0, h0, n)
    groups = sorted([m0[v] for v in range(len(P0)) if m0[v] & ~L == 0 and (P0[v] < 0 or m0[P0[v]] & ~L != 0)], key=int.bit_count)
    small, g53, g91 = groups                                          # sizes 5, 53, 91 (checked below)
    mrca = lambda m, P, h, X: min((v for v in range(len(P)) if m[v] & X == X), key=lambda v: h[v])
    top = mrca(m0, P0, h0, g53 | g91)
    kids = [v for v in range(len(P0)) if P0[v] == top]
    inner = next(v for v in kids if m0[v] != g91 and m0[v] != g53)   # the node joining g53 with the lung group
    # the third group = g53's sister subtree under `inner`: lung cells AND the late small liver group, which sits inside that
    # lung lineage (the 35 lung cells alone are not a clade -- the first version used them and found no arrangement)
    lung = next(m0[v] for v in range(len(P0)) if P0[v] == inner and m0[v] != g53)
    d_top, d_inner = 45 * (1 - h0[top]), 45 * (1 - h0[inner])
    E_fill, E_raw = expected_edits(meta, 1 - h0[top], 1 - h0[inner])
    # posterior: k, and which arrangement of (g53, lung, g91)
    runs = chains(COUNT_CLONE)
    ks, arr_cnt = [], Counter()
    names = {g53: "L53", lung: "U35", g91: "L91"}
    for _, z in runs:
        for i in range(len(z["k"]) // 2, len(z["k"])):
            ks.append(int(z["k"][i]))
            P, h = z["parent"][i].astype(np.int64), full_h(z["h"][i], n)
            m = set(masks(P, h, n))
            mono = all(x in m for x in (g53, lung, g91))
            pair = [names[a] + "+" + names[b] for a, b in ((g53, lung), (g53, g91), (lung, g91)) if (a | b) in m]
            arr_cnt["other" if not mono or len(pair) != 1 else pair[0]] += 1
            arr_cnt["_small_together"] += small in m
    ks = np.array(ks)
    N = ks.size
    pk = {j: float(np.mean(np.minimum(ks, 4) == j)) for j in (1, 2, 3, 4)}
    kh = np.minimum(halves(runs, "k"), 4)
    mcse = {}
    for j in (1, 2, 3, 4):
        x = (kh == j).astype(float)
        mcse[j] = 0.0 if x.std() == 0 else float(np.sqrt(x.mean() * (1 - x.mean()) / diag(x)["ess_bulk"]))
    pri = prior_k(organ, n, 4000, np.random.default_rng(2610))
    arrp = {k: v / N for k, v in arr_cnt.items()}
    small_together = arrp.pop("_small_together", 0.0)
    out["A"] = dict(clone=COUNT_CLONE, draws=int(N), chains=len(runs), mF=meta["mF"], P_k=pk, P_k_mcse=mcse,
                    prior_k=dict(draws=4000, median=float(np.median(pri)), q025=float(np.quantile(pri, 0.025)),
                                 q975=float(np.quantile(pri, 0.975)), P_le4=float(np.mean(pri <= 4))),
                    groups=dict(liver_small=small.bit_count(), liver_a=g53.bit_count(), lung_group=lung.bit_count(),
                                lung_group_lung_cells=(lung & ~L).bit_count(), small_inside_lung_group=bool(small & lung == small),
                                liver_b=g91.bit_count()),
                    split_days=[float(d_top), float(d_inner)], split_hours=float(24 * (d_inner - d_top)),
                    E_edits_inner_branch=dict(slots_filled=E_fill, uncapped=E_raw, tapes=len(meta["tape_r"])),
                    arrangements=arrp, small_group_monophyletic=small_together, migration_days=meta["migration_days"])
    # A2
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    j = np.arange(1, 5)
    ax.bar(j, [pk[x] for x in j], color=POST_C, width=0.6)
    ax.errorbar(j, [pk[x] for x in j], yerr=[2 * mcse[x] for x in j], fmt="none", ecolor="black", capsize=4, lw=1.2)
    for x in j:
        if pk[x] > 0.005:
            ax.text(x + 0.33, pk[x] + 0.015, f"{pk[x]:.2f}", ha="left", fontsize=12)
    ax.set_xticks(j, [f"{x}\n(true)" if x == meta["mF"] else ("4 or more" if x == 4 else str(x)) for x in j])
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("number of lung → liver seedings")
    ax.set_ylabel("posterior probability")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"How many times was the liver seeded?\nsimulated clone, {n} cells ({int(organ.sum())} liver), 166 tapes",
                 fontsize=12)
    ax.text(0.02, 0.97, f"tree prior alone (no data): median {np.median(pri):.0f} seedings;\n"
            f"4 or fewer in {int(np.sum(pri <= 4))} of {pri.size:,} prior draws", transform=ax.transAxes, va="top", fontsize=9.5, color="#4b5563")
    ax.text(0.02, 0.80, f"error bars: ±2 Monte Carlo standard errors\n({N:,} posterior trees, {len(runs)} chains)",
            transform=ax.transAxes, va="top", fontsize=8.5, color="#4b5563")
    fig.tight_layout()
    fig.savefig(FIG / "fig_show_A2_count.png", dpi=200)
    plt.close(fig)
    # A1 (was A3): the three orders, each seeding marked on its branch, so the count can be read off the picture
    LIN = "#374151"
    order = [("L53+U35", True, ("L53", "U35", "L91")), ("L53+L91", False, ("L53", "L91", "U35")),
             ("U35+L91", False, ("U35", "L91", "L53"))]
    txt = {"L53": f"liver group A\n({g53.bit_count()} cells)", "L91": f"liver group B\n({g91.bit_count()} cells)",
           "U35": f"lung group ({(lung & ~L).bit_count()} cells)\nwith a late liver\ngroup ({(lung & L).bit_count()}) inside"}
    TOP, N1, N2 = (1.25, 1.35), (1.25, 1.1), (0.5, 0.55)
    leaf = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]

    def branch(ax, p, q, seeded):
        """lung colour above a seeding, liver colour below it; a diamond where the seeding happens"""
        mid = ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)
        if seeded:
            ax.plot([p[0], mid[0]], [p[1], mid[1]], color=LIN, lw=2.6, solid_capstyle="round")
            ax.plot([mid[0], q[0]], [mid[1], q[1]], color=LIVER_C, lw=2.6, solid_capstyle="round")
            ax.plot(*mid, "D", color=LIVER_C, ms=11, mec="white", mew=1.5, zorder=5)
        else:
            ax.plot([p[0], q[0]], [p[1], q[1]], color=seeded_color.get((p, q), LIN), lw=2.6, solid_capstyle="round")

    fig, axes = plt.subplots(1, 3, figsize=(12.5, 5.2))
    for ax, (key, is_true, (a, b, c)) in zip(axes, order):
        liver_pair = a != "U35" and b != "U35"                       # the two liver groups are sisters -> one shared seeding
        seeded_color = {(N2, leaf[0]): LIVER_C, (N2, leaf[1]): LIVER_C} if liver_pair else {}
        branch(ax, TOP, N1, False)
        branch(ax, N1, N2, liver_pair)
        branch(ax, N2, leaf[0], (not liver_pair) and a != "U35")
        branch(ax, N2, leaf[1], (not liver_pair) and b != "U35")
        branch(ax, N1, leaf[2], c != "U35")
        nseed = 1
        for g, (x, y) in zip((a, b, c), leaf):
            if g == "U35":
                ax.add_patch(plt.Polygon([(x, y), (x - 0.32, y - 0.45), (x + 0.32, y - 0.45)], color=LUNG_C, alpha=0.85, lw=0))
                ax.add_patch(plt.Polygon([(x + 0.14, y - 0.27), (x + 0.07, y - 0.45), (x + 0.21, y - 0.45)], color=LIVER_C, lw=0))
                ax.plot(x + 0.14, y - 0.27, "D", color=LIVER_C, ms=8, mec="white", mew=1.2, zorder=5)
            else:
                ax.add_patch(plt.Polygon([(x, y), (x - 0.32, y - 0.45), (x + 0.32, y - 0.45)], color=LIVER_C, alpha=0.85, lw=0))
            ax.text(x, -0.55, txt[g], ha="center", va="top", fontsize=9.5)
        nseed += 1 if liver_pair else 2
        ax.text(1.0, 1.66, f"{arrp.get(key, 0):.0%}", ha="center", fontsize=22, weight="bold", color=POST_C)
        ax.text(1.0, 1.5, f"of posterior trees  ·  {nseed} seedings (◆)", ha="center", fontsize=10.5)
        if is_true:
            ax.text(1.0, -1.32, "★ true order", ha="center", fontsize=11, weight="bold")
        ax.set_xlim(-0.6, 2.6)
        ax.set_ylim(-1.45, 1.9)
        ax.axis("off")
    fig.suptitle(f"The data cannot tell these three orders apart.\nThe three lineages split {24 * (d_inner - d_top):.1f} hours "
                 f"apart around day {d_top:.1f}; about {E_fill:.0f} edits across all 166 tapes could have recorded which split "
                 f"came first (before dropout).", fontsize=12)
    fig.text(0.5, 0.015, f"◆ = a lung → liver seeding. Orders other than these three: {arrp.get('other', 0):.1%} of trees. "
             f"The late liver group stays one clade in {small_together:.0%} of trees.", ha="center", fontsize=9, color="#4b5563")
    fig.tight_layout(rect=(0, 0.04, 1, 0.88))
    fig.savefig(FIG / "fig_show_A1_orders.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------
# B, C: dating
# ---------------------------------------------------------------------------------------------------------------

def dating_draws(clone, suffix):
    meta, arr = truth(clone)
    liver = np.nonzero(arr["organ"] == 1)[0]
    runs = chains(clone, suffix)
    md, pd = [], []
    for _, z in runs:
        for i in range(len(z["k"]) // 2, len(z["k"])):
            a, b = DR.mrca_days(z["parent"][i].astype(np.int64), z["h"][i].astype(float), liver, meta["n"])
            md.append(a)
            pd.append(b)
    tr = json.loads((PD / f"{clone}.json").read_text())
    return meta, np.array(md), np.array(pd), tr["true_seeding_day"], tr["true_liver_mrca_day"], len(runs)


def summ(md, pd):
    lo, hi = np.quantile(md, [0.025, 0.975])
    return dict(mrca_median=float(np.median(md)), mrca_95=[float(lo), float(hi)], mrca_width=float(hi - lo),
                window_95=[float(np.quantile(pd, 0.025)), float(hi)])


def figure_B(out):
    fig = plt.figure(figsize=(10, 6.2))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.32, 1, 1], hspace=0.25)
    axr = fig.add_subplot(gs[0])
    meta, *_ = truth(EARLY)
    kap, om = np.asarray(meta["rate_knots"]), np.asarray(meta["rate_levels"])
    for a, b, lv in zip(kap[:-1] * 45, kap[1:] * 45, om):
        axr.fill_between([a, b], 0, lv, color="#6b7280", alpha=0.55, lw=0, step="pre")
    axr.set_xlim(0, 45)
    axr.set_ylim(0, 1.15)
    axr.set_yticks([0, 1])
    axr.set_ylabel("editing\nrate", fontsize=10)
    axr.set_xticks([])
    axr.spines[["top", "right"]].set_visible(False)
    axr.set_title("When was the liver seeded? The liver cells' ancestor is dated to a few days;\n"
                  "the seeding itself can only be placed on the branch above it", fontsize=13)
    out["B"] = {}
    bins = np.arange(0, 45.25, 0.25)
    for row, (clone, lab) in enumerate(((EARLY, "early seeding"), (LATE, "late seeding"))):
        ax = fig.add_subplot(gs[row + 1])
        meta, md, pd, sd, mt, nch = dating_draws(clone, "")
        s = summ(md, pd)
        out["B"][clone] = dict(s, true_seeding=sd, true_mrca=mt, draws=int(md.size), chains=nch, pattern=meta["pattern"])
        ax.hist(pd, bins=bins, density=True, color=PRIOR_C, alpha=0.75, label="window opens (parent of the liver ancestor)")
        ax.hist(md, bins=bins, density=True, color=POST_C, alpha=0.85, label="window closes (common ancestor of the liver cells)")
        ax.axvline(sd, color="black", lw=2.2, label="true seeding day")
        ax.axvline(mt, color="black", lw=1.2, ls="--", label="true day of the liver cells' common ancestor")
        lo, hi = s["mrca_95"]
        ax.set_xlim(0, 45)
        ax.set_yticks([])
        ax.spines[["top", "right", "left"]].set_visible(False)
        wlo, whi = s["window_95"]
        ax.text(0.55 if row == 0 else 0.01, 0.95, f"{lab}\nliver cells' ancestor: day {lo:.1f}–{hi:.1f} ({hi - lo:.1f} days)\n"
                f"seeding window: day {wlo:.1f}–{whi:.1f} ({whi - wlo:.1f} days)", transform=ax.transAxes, va="top",
                fontsize=10.5)
        if row == 0:
            ax.legend(fontsize=8.5, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
        else:
            ax.set_xlabel("day (0 = recorder switched on, 10 = transplant, 45 = harvest)")
    fig.savefig(FIG / "fig_show_B_dating.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def figure_C(out):
    fig, axes = plt.subplots(2, 1, figsize=(9, 5.2), sharex=True)
    out["C"] = {}
    for ax, (clone, lab) in zip(axes, ((EARLY, "early seeding"), (LATE, "late seeding"))):
        out["C"][clone] = {}
        for i, (arm, suf) in enumerate(ARMS):
            meta, md, pd, sd, mt, nch = dating_draws(clone, suf)
            s = summ(md, pd)
            out["C"][clone][arm] = dict(s, draws=int(md.size), chains=nch)
            y = 2 - i
            ax.plot(s["window_95"], [y - 0.18] * 2, color=PRIOR_C, lw=5, solid_capstyle="butt")
            ax.plot(s["mrca_95"], [y + 0.05] * 2, color=POST_C, lw=3)
            ax.plot(s["mrca_median"], y + 0.05, "o", color=POST_C, ms=7)
        base = out["C"][clone]["tree prior as simulated"]
        for arm in ("rho x10", "rho x0.1"):
            s = out["C"][clone][arm]
            s["shift_vs_simulated_d"] = s["mrca_median"] - base["mrca_median"]
            s["half_width_simulated_d"] = base["mrca_width"] / 2
        ax.axvline(sd, color="black", lw=2)
        ax.axvline(mt, color="black", lw=1, ls="--")
        ax.set_yticks([2, 1, 0], ["capture as simulated", "capture assumed 10× higher", "capture assumed 10× lower"],
                      fontsize=10)
        ax.set_ylim(-0.6, 2.6)
        ax.set_title(lab, fontsize=11, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xlim(0, 45)
    axes[-1].set_xlabel("day")
    fig.suptitle("Does the date depend on what we assume about sampling?\n"
                 "dark: 95% interval and median for the liver cells' common ancestor · grey: seeding window · "
                 "lines: truth", fontsize=11)
    fig.text(0.01, 0.005, "Wrong-capture arms: 2 chains each, shorter runs (about 700–3,000 draws per chain). The dates pass "
             "convergence checks;\nthe overall fit of the ×0.1 arm does not yet.", fontsize=8, color="#4b5563")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(FIG / "fig_show_C_robustness.png", dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["check", "figures", "A"])
    a = ap.parse_args()
    if a.mode == "check":
        check()
        return
    FIG.mkdir(exist_ok=True)
    out = json.loads((ROOT / "results" / "showcase.json").read_text()) if a.mode == "A" else {}
    figure_A(out)
    if a.mode == "A":
        (ROOT / "results" / "showcase.json").write_text(json.dumps(out, indent=1, default=float))
        print(json.dumps(out["A"], indent=1))
        return
    print(json.dumps(out["A"], indent=1), flush=True)
    figure_B(out)
    figure_C(out)
    print(json.dumps({k: out[k] for k in ("B", "C")}, indent=1))
    (ROOT / "results" / "showcase.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
