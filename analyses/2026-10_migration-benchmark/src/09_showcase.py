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
# A3: the edits that define a split -- a general property, not a seeding one (Justin's go 2026-10-26)
# ---------------------------------------------------------------------------------------------------------------
GROUP_C = ("#7c3aed", "#0d9488", "#ca8a04")


def lcp(*seqs):
    m = 0
    for col in zip(*seqs):
        if any(c != col[0] for c in col):
            break
        m += 1
    return seqs[0][:m]


def node_readings(parent, n, sym, D, ok):
    """per node, per tape: the longest common prefix of the tapes of its cells with ok (None if none) -- the group reading"""
    k = sym.shape[1]
    kids = [[] for _ in parent]
    for v, pv in enumerate(parent):
        if pv >= 0:
            kids[pv].append(v)
    R = [None] * len(parent)
    for c in range(n):
        R[c] = [tuple(int(x) for x in sym[c, z, :D[c, z]]) if ok[c, z] else None for z in range(k)]
    order, stack = [], [len(parent) - 1]
    while stack:
        v = stack.pop()
        order.append(v)
        stack += kids[v]
    for v in reversed(order):
        if v >= n:
            R[v] = []
            for z in range(k):
                ch = [R[c][z] for c in kids[v] if R[c][z] is not None]
                R[v].append(lcp(*ch) if ch else None)
    return R, kids


def shared(rx, ry, rz):
    """S_XY: symbols X and Y share beyond what all three share, summed over tapes where all three have a reading"""
    tot, tapes = 0, []
    for z, (a, b, c) in enumerate(zip(rx, ry, rz)):
        if a is None or b is None or c is None:
            continue
        d = len(lcp(a, b)) - len(lcp(a, b, c))
        if d:
            tot += d
            tapes.append(z)
    return tot, tapes


MID_SEARCH = ["S0603", "S0361", "S0363", "S0401", "S0403", "S0441", "S0449", "S0481", "S0483", "S0521", "S0523", "S0561",
              "S0563", "S0567", "S0641", "S0643", "S0681", "S0683", "S0901", "S0921", "S1261", "S1281"]   # converged, n <= 210


TABLE_CACHE = pathlib.Path("/data1/choij10/justin/tmp_probe/split_tables")      # speed-only cache, outside the repo


def split_table(clone, thin_draws=2000):
    import pickle
    cf = TABLE_CACHE / f"{clone}_{thin_draws}.pkl"
    if cf.exists():
        return pickle.loads(cf.read_bytes())
    out = _split_table(clone, thin_draws)
    TABLE_CACHE.mkdir(parents=True, exist_ok=True)
    cf.write_bytes(pickle.dumps(out))
    return out


def _split_table(clone, thin_draws=2000):
    """every internal branch v of the true tree: X, Y = v's children, Z = v's sister; shared-edit counts (written / observed)
    for the three pairings, and the posterior over the three orders (thinned second-half draws, all chains)"""
    meta, arr = truth(clone)
    n = meta["n"]
    P0, h0 = arr["parent"].astype(np.int64), 1 - arr["t"]
    m0 = masks(P0, h0, n)
    Rw, kids = node_readings(P0, n, arr["sym"], arr["D"], np.ones_like(arr["Y"]))      # written: true tapes, no dropout
    Ro, _ = node_readings(P0, n, arr["sym"], arr["D"], arr["Y"])                        # observed: the reads we have
    runs = chains(clone)
    sets = []
    for _, z in runs:
        idx = np.arange(len(z["k"]) // 2, len(z["k"]))
        for i in idx[np.linspace(0, len(idx) - 1, thin_draws // len(runs)).round().astype(int)]:
            sets.append(set(masks(z["parent"][i].astype(np.int64), full_h(z["h"][i], n), n)))
    rows = []
    for v in range(n, len(P0) - 1):
        pv = P0[v]
        x, y = kids[v]
        zsib = next(c for c in kids[pv] if c != v)
        X, Y, Z = m0[x], m0[y], m0[zsib]
        S = {}
        for lab, R in (("w", Rw), ("o", Ro)):
            for key, (a, b, c) in (("XY", (x, y, zsib)), ("XZ", (x, zsib, y)), ("YZ", (y, zsib, x))):
                S[f"{lab}_{key}"] = list(shared(R[a], R[b], R[c]))
        cnt = Counter()
        for st in sets:
            if X in st and Y in st and Z in st:
                cnt["XY" if X | Y in st else "XZ" if X | Z in st else "YZ" if Y | Z in st else "other"] += 1
            else:
                cnt["other"] += 1
        E_fill, _ = expected_edits(meta, 1 - h0[pv], 1 - h0[v])
        rows.append(dict(clone=clone, node=int(v), groups=[int(x), int(y), int(zsib)],
                         sizes=[X.bit_count(), Y.bit_count(), Z.bit_count()],
                         p_clade=float(np.mean([X | Y in st for st in sets])),
                         orders={k: c / len(sets) for k, c in cnt.items()}, S=S, E_fill=E_fill,
                         branch_days=float(45 * (h0[pv] - h0[v])), day=float(45 * (1 - h0[pv]))))
    return dict(rows=rows, Ro=Ro, draws=len(sets))


def figure_evidence(out, min_group=5, mid_min_group=3):
    so = lambda r, k: r["S"][k][0]
    tabs = {COUNT_CLONE: split_table(COUNT_CLONE)}
    rows = tabs[COUNT_CLONE]["rows"]
    cand = [r for r in rows if min(r["sizes"]) >= min_group and r["orders"].get("other", 0) < 0.2]
    low = min(cand, key=lambda r: max(r["orders"].get(k, 0) for k in ("XY", "XZ", "YZ")))
    conf = sorted([r for r in cand if r["p_clade"] >= 0.99], key=lambda r: so(r, "o_XY"))
    high = conf[len(conf) // 2]
    # intermediate (Justin 2026-10-26: the true order a little over 0.6). Rule AMENDED after seeing the candidate list (disclosed):
    # as first stated (groups >= 5, 'other' < 0.2, true order closest to 0.65 in [0.60, 0.75]) it picks S0561 node 412 (0.65)
    # with 0 edits written or visible -- a caveat (no-edit splits can reach ~0.6), not an illustration of "a few edits". Final:
    # groups >= 3 cells; 'other' < 0.2; true order in [0.60, 0.75]; >= 1 visible edit for the true pairing and none for the
    # others; closest to 0.65. Searched over every converged n <= 210 clone (MID_SEARCH).
    pool, zero_edit = [], []
    for c in MID_SEARCH:
        if c not in tabs:
            tabs[c] = split_table(c)
            print("  searched", c, flush=True)
        base = [r for r in tabs[c]["rows"] if min(r["sizes"]) >= mid_min_group and r["orders"].get("other", 0) < 0.2
                and 0.60 <= r["orders"].get("XY", 0) <= 0.75]
        pool += [r for r in base if so(r, "o_XY") >= 1 and so(r, "o_XZ") == 0 and so(r, "o_YZ") == 0]
        zero_edit += [dict(clone=r["clone"], node=r["node"], sizes=r["sizes"], p_true=r["orders"]["XY"]) for r in base
                      if so(r, "o_XY") == 0 and so(r, "o_XZ") == 0 and so(r, "o_YZ") == 0]
    mid = min(pool, key=lambda r: abs(r["orders"]["XY"] - 0.65)) if pool else None
    mid_rule = dict(min_group=mid_min_group, pool=[(r["clone"], r["node"], round(r["orders"]["XY"], 3)) for r in pool],
                    zero_edit_splits_in_range=zero_edit)
    out["A3"] = dict(clone=COUNT_CLONE, draws=tabs[COUNT_CLONE]["draws"], candidates=len(cand), confident_candidates=len(conf),
                     low=low, high=high, mid=mid, mid_rule=mid_rule, clones_searched=sorted(tabs),
                     spearman_obs_vs_p=float(stats.spearmanr([so(r, "o_XY") for r in rows], [r["p_clade"] for r in rows])[0]),
                     branches=len(rows))
    exs = [(low, "LOW confidence"), (mid, "INTERMEDIATE confidence"), (high, "HIGH confidence")]
    exs = [e for e in exs if e[0] is not None]
    # --- figure 1: one row per example -- cartoons with the edits marked | shared-edit bars | the tapes themselves
    fig = plt.figure(figsize=(19, 4.1 * len(exs) + 1.0))
    gs = fig.add_gridspec(len(exs), 3, width_ratios=[1.55, 0.62, 1.05], hspace=0.55, wspace=0.12)
    PAIRS = (("XY", (0, 1), 2), ("XZ", (0, 2), 1), ("YZ", (1, 2), 0))

    def dots(ax, p, q, k, **kw):
        """k markers spread along the middle of segment p->q (at most 7, then '+N')"""
        shown = min(k, 7)
        for i_ in range(shown):
            f = 0.2 + 0.6 * (i_ + 0.5) / max(shown, 1)
            ax.plot(p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1]), zorder=6, **kw)
        if k > shown:
            ax.text((p[0] + q[0]) / 2 + 0.05, (p[1] + q[1]) / 2, f"+{k - shown}", fontsize=8, color=kw.get("color", "black"))

    notes_rows = []
    for row, (r, ttl) in enumerate(exs):
        x, y, zs = r["groups"]
        Ro = tabs[r["clone"]]["Ro"]
        ax = fig.add_subplot(gs[row, 0])
        ax.axis("off")
        ax.set_xlim(0, 3)
        ax.set_ylim(-0.62, 1.25)
        branch_txt = (f"{24 * r['branch_days']:.1f} hours" if r["branch_days"] < 1 else f"{r['branch_days']:.1f} days")
        ax.set_title(ttl, fontsize=14, weight="bold", loc="left")
        notes_rows.append(f"{ttl}: inner branch {branch_txt} (day {r['day']:.1f}); edits on it across 166 tapes: about "
                          f"{r['E_fill']:.0f} expected, {so(r, 'w_XY')} written, {so(r, 'o_XY')} visible; groups of "
                          f"{r['sizes'][0]}, {r['sizes'][1]} and {r['sizes'][2]} cells"
                          + ("." if r["clone"] == COUNT_CLONE else f"; another simulated clone ({r['clone']})."))
        for j, (key, pair, third) in enumerate(PAIRS):
            cx = 0.5 + j
            pos = {pair[0]: cx - 0.3, pair[1]: cx, third: cx + 0.3}
            inner, top = (cx - 0.15, 0.35), (cx + 0.075, 0.65)
            ax.plot([cx - 0.3, inner[0], cx], [0, inner[1], 0], color="#374151", lw=2)
            ax.plot([inner[0], top[0], cx + 0.3], [inner[1], top[1], 0], color="#374151", lw=2)
            ax.plot([top[0], top[0]], [top[1], 0.8], color="#374151", lw=2)
            for g, gx in pos.items():
                ax.add_patch(plt.Polygon([(gx, 0), (gx - 0.11, -0.2), (gx + 0.11, -0.2)], color=GROUP_C[g], lw=0))
                ax.text(gx, -0.24, str(g + 1), ha="center", va="top", fontsize=9)
            # this order's own pairing: its shared edits sit on the inner branch, written once
            vis, wr = so(r, "o_" + key), so(r, "w_" + key)
            seq = ["v"] * vis + ["h"] * max(wr - vis, 0)          # one sequence along the branch: visible first, then hidden
            shown = seq[:7]
            for i_, kind in enumerate(shown):
                f = 0.2 + 0.6 * (i_ + 0.5) / len(shown)
                ax.plot(top[0] + f * (inner[0] - top[0]), top[1] + f * (inner[1] - top[1]), "o", ms=6, zorder=6,
                        color="black", mfc="black" if kind == "v" else "white", mew=1.2)
            if len(seq) > 7:
                ax.text((top[0] + inner[0]) / 2 + 0.05, (top[1] + inner[1]) / 2, f"+{len(seq) - 7}", fontsize=8)
            # the other pairings' VISIBLE shared edits must be written twice here, once on each group's own branch
            for key2, pair2, _ in PAIRS:
                if key2 == key or so(r, "o_" + key2) == 0:
                    continue
                for g in pair2:
                    parent_pt = inner if g in pair else top
                    dots(ax, parent_pt, (pos[g], 0), so(r, "o_" + key2), marker="x", ms=7, mew=2, color="#dc2626")
            ax.text(cx, 0.98, f"{r['orders'].get(key, 0):.0%}", ha="center", fontsize=17, weight="bold", color=POST_C)
            if key == "XY":
                ax.text(cx, -0.5, "★ true", ha="center", fontsize=9.5, weight="bold")
        # bars
        ax = fig.add_subplot(gs[row, 1])
        w = [so(r, "w_" + k) for k, _, _ in PAIRS]
        o = [so(r, "o_" + k) for k, _, _ in PAIRS]
        xx = np.arange(3)
        ax.bar(xx - 0.18, w, width=0.34, color="#cbd5e1", label="written (truth, before dropout)")
        ax.bar(xx + 0.18, o, width=0.34, color=POST_C, label="visible in the reads")
        top_ = max(max(w + o) * 1.3, 4)
        for i_ in range(3):
            ax.text(xx[i_] - 0.18, w[i_] + top_ * 0.02, str(w[i_]), ha="center", fontsize=10)
            ax.text(xx[i_] + 0.18, o[i_] + top_ * 0.02, str(o[i_]), ha="center", fontsize=10)
        ax.set_xticks(xx, ["1 + 2\n(true)", "1 + 3", "2 + 3"])
        ax.set_ylabel("shared edits")
        ax.set_ylim(0, top_)
        ax.spines[["top", "right"]].set_visible(False)
        if row == 0:
            ax.legend(fontsize=8.5, frameon=False, loc="upper right")
        # the tapes
        ax = fig.add_subplot(gs[row, 2])
        ax.axis("off")
        tapes = r["S"]["o_XY"][1] + r["S"]["o_XZ"][1] + r["S"]["o_YZ"][1]
        lines = []
        for z in tapes[:5]:
            rd = [Ro[g][z] for g in (x, y, zs)]
            base = len(lcp(*rd))
            pair = next(pq for pq in ((0, 1), (0, 2), (1, 2)) if len(lcp(rd[pq[0]], rd[pq[1]])) > base)
            ext = len(lcp(rd[pair[0]], rd[pair[1]]))

            def show(i_):
                sy = [str(s_) for s_ in rd[i_]]
                if not sy:
                    return "(blank)"
                if i_ in pair:
                    sy = sy[:base] + ["[" + "·".join(sy[base:ext]) + "]"] + sy[ext:]
                return "·".join(sy)
            lines.append(f"tape {z + 1:3d}  " + "  ".join(f"{i_ + 1}: {show(i_)}" for i_ in range(3)))
        if row == 0:
            ax.text(0.0, 1.08, "Tapes where two groups share an edit [in brackets]", fontsize=11, weight="bold", va="bottom",
                    transform=ax.transAxes)
        body = "\n".join(lines) if lines else "none"
        if len(tapes) > 5:
            body += f"\n… ({len(tapes) - 5} more)"
        ax.text(0.0, 0.92, body, fontsize=9, family="monospace", va="top", transform=ax.transAxes)
        if lines and len(tapes) <= 3:
            meta_, arr_ = truth(r["clone"])
            Yc = arr_["Y"]
            allsym = np.concatenate([arr_["sym"][i_, z_, :arr_["D"][i_, z_]] for i_ in range(meta_["n"]) for z_ in range(Yc.shape[1])
                                     if Yc[i_, z_]])
            share = np.bincount(allsym) / allsym.size
            notes = []
            for z in tapes:
                rd = [Ro[g][z] for g in (x, y, zs)]
                base = len(lcp(*rd))
                pq = next(pq for pq in ((0, 1), (0, 2), (1, 2)) if len(lcp(rd[pq[0]], rd[pq[1]])) > base)
                s_ = rd[pq[0]][base]
                notes.append(f"symbol {s_} is {100 * share[s_]:.1f}% of all edits in this clone: a chance match is about "
                             f"1 in {1 / share[s_]:.0f}")
            r["coincidence_notes"] = notes
            notes_rows[-1] += "  " + "; ".join(notes) + "."
    foot = ("Percentages: share of posterior trees with that order.  Marks on the trees: ● an edit both groups share, written once "
            "on the branch they share  ·  ○ written there but unreadable (dropout or silencing)  ·  ✕ a visible shared edit\nthis "
            "order can only explain by writing the same symbol twice, by coincidence (on average about 1 in 60; more often for a "
            "common symbol).  Tapes: group reading = the prefix every read cell in the group shares; numbers are inserted symbols.\n"
            + "\n".join(notes_rows))
    fig.text(0.01, -0.01, foot, fontsize=9.5, color="#374151", va="top")
    fig.suptitle("A split is resolved when edits were written on the branch that defines it — and we can read them", fontsize=14,
                 y=0.995)
    fig.savefig(FIG / "fig_show_A3_evidence.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # --- figure 2: every split in S0603
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    xo = np.array([so(r, "o_XY") for r in rows])
    yp = np.array([r["p_clade"] for r in rows])
    jit = np.random.default_rng(0).uniform(-0.25, 0.25, len(xo))
    ax.scatter(np.log1p(xo) + jit * 0.15, yp, s=16, color=POST_C, alpha=0.55, lw=0)
    for r, lab_ in ((low, "low example"), (mid, "intermediate example"), (high, "high example")):
        if r is not None and r["clone"] == COUNT_CLONE:
            ax.scatter(np.log1p(so(r, "o_XY")), r["p_clade"], s=90, facecolor="none", edgecolor="black", lw=1.6)
            ax.annotate(lab_, (np.log1p(so(r, "o_XY")), r["p_clade"]), xytext=(8, -14), textcoords="offset points", fontsize=9)
    tk = [0, 1, 2, 5, 10, 20, 50, 100]
    ax.set_xticks(np.log1p(tk), [str(t) for t in tk])
    ax.set_xlabel("visible edits that define the split\n(shared by its two sides, absent from its sister group)")
    ax.set_ylabel("posterior probability of the split")
    ax.set_ylim(-0.03, 1.05)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"Every split in this clone ({len(rows)} branches): confidence follows the visible edits", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "fig_show_A3_all_splits.png", dpi=200)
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
    ap.add_argument("mode", choices=["check", "figures", "A", "evidence"])
    a = ap.parse_args()
    if a.mode == "check":
        check()
        return
    FIG.mkdir(exist_ok=True)
    out = json.loads((ROOT / "results" / "showcase.json").read_text()) if a.mode in ("A", "evidence") else {}
    if a.mode == "evidence":
        figure_evidence(out)
        (ROOT / "results" / "showcase.json").write_text(json.dumps(out, indent=1, default=float))
        print(json.dumps({k: v for k, v in out["A3"].items() if k not in ("low", "high", "mid")}, indent=1))
        for k in ("low", "mid", "high"):
            r = out["A3"][k]
            if r is None:
                print(k, "none found")
                continue
            print(k, r["clone"], r["node"], r["sizes"], "p", round(r["p_clade"], 3), "orders", {a_: round(b_, 3) for a_, b_ in r["orders"].items()},
                  "S", {a_: b_[0] for a_, b_ in r["S"].items()}, "E", round(r["E_fill"], 1), "branch d", round(r["branch_days"], 3))
        return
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
