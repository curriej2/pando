#!/usr/bin/env python3
r"""
39_resolution_views.py -- where is the tree unresolved, and why (approved by Justin 2026-10-24; toy only for now).

Draws: the k = 30 topology toy (tasks 4-9, v1), second half of each chain, 250 per chain (1,500). Time = fraction of the
experiment (0 = recording start, 1 = harvest).

  p_C   clade support = share of draws that contain clade C (a set of cells); 0 = never sampled, 1 = always.
  s_c   rogue score of cell c = max over sister groups S of Pr(sister of c = S); 1 = always the same sister, low = wanders.
  E_C   edits the branch defining C could record, summed over the k tapes:
        E_C = sum_z E[min(X_z(t_v), N) - min(X_z(t_p), N)],  X_z(t) ~ Pois(r_z Lam_T W(t)),
        t_p, t_v = start and end of C's stem branch; r_z tape speed; Lam_T edits/tape over the experiment; W the clock shape;
        N = 6 slots. Ignores dropout and silencing (what the branch could WRITE, not what is read).
  prior baseline: p_C under the likelihood-off chains (tasks 0-3) -- what support looks like with no data.

Figures (figures/):
  fig_post_support_truth.png        (a) the true tree, branch colour = p_C (red = unresolved, grey = resolved), purple tip
                                        marks = cells with s_c < 0.9 (bigger = more rogue)
  fig_post_support_consensus.png    (a') the same painting on summaries usable on real data: majority-rule consensus |
                                        maximum-clade-credibility (MCC) tree; P1.. = polytomies shown in (b)
  fig_post_unres_alternatives.png   (b) at the most uncertain consensus polytomies: the well-supported groups below them and
                                        the most frequent arrangements of those groups, with posterior %
  fig_post_support_mechanism.png    (c) histogram of p_C over the true clades, prior baseline marked; (d) p_C against E_C
Numbers: results/resolution_views_toy.json.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib
import sys
from collections import Counter

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize

HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE.parent
FIG, RES, TOY = ENG / "figures", ENG / "results", ENG / "results" / "topo_toy"
spec = importlib.util.spec_from_file_location("postviews", HERE / "38_posterior_views.py")
V = importlib.util.module_from_spec(spec)
spec.loader.exec_module(V)

UNRES = LinearSegmentedColormap.from_list("unres", ["#b91c1c", "#f59e0b", "#d1d5db"])   # p 0 red -> 0.5 amber -> 1 grey
ROGUE_C = "#7c3aed"
TIP_C = "#d1d5db"


# ---------------------------------------------------------------------------------------------------------------
# generic tree drawing (kids: node -> children; tips are ids < n)
# ---------------------------------------------------------------------------------------------------------------

def kids_from_parent(parent):
    kids = {}
    for v, p in enumerate(parent):
        if p >= 0:
            kids.setdefault(int(p), []).append(int(v))
    return kids, int(np.nonzero(np.asarray(parent) < 0)[0][0])


def ladder_order(kids, root, n):
    size = {}

    def sz(v):
        if v not in size:
            size[v] = 1 if v < n else sum(sz(c) for c in kids[v])
        return size[v]

    order = []

    def walk(v):
        if v < n:
            order.append(v)
            return
        for c in sorted(kids[v], key=sz):
            walk(c)

    walk(root)
    return order


def draw(ax, kids, root, x, order, n, colour, lw=1.4):
    y = {v: float(i) for i, v in enumerate(order)}

    def place(v):
        if v not in y:
            y[v] = float(np.mean([place(c) for c in kids[v]]))
        return y[v]

    place(root)
    segs, cols = [], []
    for v, cs in kids.items():
        ax.plot([x[v], x[v]], [min(y[c] for c in cs), max(y[c] for c in cs)], color="#9ca3af", lw=0.6, zorder=1)
        for c in cs:
            segs.append([(x[v], y[c]), (x[c], y[c])])
            cols.append(colour(c))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=lw, zorder=2))
    return y


def rogue_marks(ax, order, s, xtip):
    for i, v in enumerate(order):
        if s[v] < 0.9:
            ax.scatter([xtip], [i], s=10 + 90 * (1 - s[v]), color=ROGUE_C, lw=0, zorder=4)


def support_colorbar(fig, ax, lo=0.0):
    sm = plt.cm.ScalarMappable(cmap=UNRES, norm=Normalize(0, 1))
    cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.03)
    cb.set_label("posterior probability of the clade below the branch (red = unresolved)")
    if lo > 0:
        cb.ax.axhspan(0, lo, color="white", alpha=0.7)


# ---------------------------------------------------------------------------------------------------------------

def expected_filled(mu, N):
    return sum(stats.poisson.sf(j, mu) for j in range(N))          # E[min(X, N)], X ~ Pois(mu)


def W(t, knots, levels):
    kap, om = np.asarray(knots, float), np.asarray(levels, float)
    om = om / np.sum(om * np.diff(kap))
    return np.interp(t, kap, np.concatenate([[0.0], np.cumsum(om * np.diff(kap))]))


def arrangement_tree(sig, m):
    """sig: frozenset of frozensets of group indices (the induced clades); returns kids over ids (groups 0..m-1, clades m..)."""
    cl = sorted(sig, key=len)
    ids = {c: m + i for i, c in enumerate(cl)}
    full = frozenset(range(m))
    ids[full] = m + len(cl)
    kids = {}
    for i, c in enumerate(cl):
        par = next((c2 for c2 in cl[i + 1:] if c < c2), full)
        kids.setdefault(ids[par], []).append(ids[c])
    for g in range(m):
        par = next((c for c in cl if g in c), full)
        kids.setdefault(ids[par], []).append(g)
    return kids, ids[full]


def main():
    D = V.load_toy()
    tr = np.load(TOY / "truth.npz")
    n = D["n"]
    full = (1 << n) - 1
    dr = V.draws(D, 250)
    nd = len(dr)
    out = dict(draws=nd)
    # ---- per draw: clades, heights, sisters
    cnt = Counter()
    heights = {}
    sister = [Counter() for _ in range(n)]
    roots = []
    draw_clades = []
    for _, p, h in dr:
        m = V.node_masks(p, h, n)
        cl = set()
        for v in range(n, len(p)):
            if p[v] < 0:
                roots.append(h[v])
            else:
                cl.add(m[v])
                heights.setdefault(m[v], []).append(h[v])
        draw_clades.append(cl)
        cnt.update(cl)
        kids, _ = kids_from_parent(p)
        for c in range(n):
            a, b = kids[int(p[c])]
            sister[c][m[b if a == c else a]] += 1
    P = {c: k / nd for c, k in cnt.items()}
    s = np.array([max(sc.values()) / nd for sc in sister])
    # ---- truth
    t_true = np.asarray(D["t"], float)
    h_true = 1.0 - t_true
    pt = np.asarray(D["parent"], np.int64)
    m_true = V.node_masks(pt, h_true, n)
    true_nodes = [v for v in range(n, len(pt)) if pt[v] >= 0]
    pC = {m_true[v]: P.get(m_true[v], 0.0) for v in true_nodes}
    # prior baseline (likelihood-off chains, tasks 0-3)
    pri = Counter()
    npri = 0
    for t in range(0, 4):
        z = np.load(TOY / f"task{t:02d}.npz")
        for i in V.thin(np.arange(len(z["parent"]) // 2, len(z["parent"])), 500):
            pri.update(V.clade_set(z["parent"][i].astype(np.int64), V.full_h(z["h"][i], n), n))
            npri += 1
    p_prior = np.array([pri.get(m_true[v], 0) / npri for v in true_nodes])
    # E_C
    r, Lam, N = tr["r"], float(tr["Lam_T"]), int(tr["N"])
    Wt = lambda tt: W(tt, tr["rate_knots"], tr["rate_levels"])
    E = {}
    for v in true_nodes:
        tp, tv = t_true[pt[v]], t_true[v]
        E[m_true[v]] = float(np.sum(expected_filled(r * Lam * Wt(tv), N) - expected_filled(r * Lam * Wt(tp), N)))

    # ================= (a) truth painted =================
    kids, root = kids_from_parent(pt)
    order = ladder_order(kids, root, n)
    fig, ax = plt.subplots(figsize=(9.5, 13))
    draw(ax, kids, root, {v: t_true[v] for v in range(len(pt))}, order, n,
         lambda c: TIP_C if c < n else UNRES(pC[m_true[c]]))
    rogue_marks(ax, order, s, 1.012)
    support_colorbar(fig, ax)
    vals = np.array(list(pC.values()))
    ax.set_xlim(0, 1.03)
    ax.set_ylim(-1, n)
    ax.set_yticks([])
    ax.set_xlabel("time (0 = recording start, 1 = harvest)")
    ax.set_title(f"The TRUE tree, each branch coloured by how often the posterior contains the clade below it "
                 f"({nd} draws; toy, k = 30, n = 210)\n{np.sum(vals > 0.95)} of {len(vals)} true clades at p > 0.95, "
                 f"{np.sum((vals > 0.05) & (vals <= 0.95))} between 0.05 and 0.95, {np.sum(vals <= 0.05)} at p ≤ 0.05.  "
                 f"Purple dots: cells whose sister group changes between draws (s < 0.9; {np.sum(s < 0.9)} cells)", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_post_support_truth.png", dpi=150)
    plt.close(fig)

    # ================= (a') consensus and MCC =================
    keep, par, tip_par, _ = V.consensus([c for c in draw_clades], n)
    cid = {m: n + i for i, m in enumerate(keep)}
    rid = n + len(keep)
    cid[full] = rid
    ckids = {}
    for m, pm in par.items():
        ckids.setdefault(cid[pm], []).append(cid[m])
    for v, pm in tip_par.items():
        ckids.setdefault(cid[pm], []).append(v)
    cmask = {i: m for m, i in cid.items()}
    cx = {v: 1.0 for v in range(n)}
    for m, i in cid.items():
        cx[i] = 1 - float(np.median(roots if m == full else heights[m]))
    # MCC: the sampled tree maximising the sum of log clade probabilities
    score = [sum(np.log(P[c]) for c in cl) for cl in draw_clades]
    bi = int(np.argmax(score))
    _, pm_, hm_ = dr[bi]
    mk, mroot = kids_from_parent(pm_)
    mmask = V.node_masks(pm_, hm_, n)
    mx = {v: (1.0 if v < n else 1 - float(np.median(roots if pm_[v] < 0 else heights[mmask[v]]))) for v in range(len(pm_))}
    polys = sorted([i for i, cs in ckids.items() if len(cs) > 2], key=lambda i: -cmask[i].bit_count())
    # (b) arrangements at polytomies
    arr = []
    for i in polys:
        groups = [cmask[c] if c >= n else 1 << c for c in ckids[i]]
        mpoly = cmask[i]
        if len(groups) > 6:
            arr.append(dict(node=i, groups=len(groups), skipped="too many groups"))
            continue
        cnts, skipped = Counter(), 0
        for cl in draw_clades:
            if any(g.bit_count() > 1 and g not in cl for g in groups) or (mpoly != full and mpoly not in cl):
                skipped += 1
                continue
            sig = []
            for C in cl:
                if C & ~mpoly or C == mpoly:
                    continue
                gs = frozenset(j for j, g in enumerate(groups) if g & C)
                if len(gs) >= 2 and sum(groups[j] for j in gs) == C:
                    sig.append(gs)
            cnts[frozenset(sig)] += 1
        used = nd - skipped
        arr.append(dict(node=i, groups=[g.bit_count() for g in groups], used=used, skipped=skipped,
                        top=[(sig, k / max(used, 1)) for sig, k in cnts.most_common(4)], n_distinct=len(cnts)))
    shown = sorted([a for a in arr if "top" in a], key=lambda a: a["top"][0][1])[:4]
    label = {a["node"]: f"P{j + 1}" for j, a in enumerate(shown)}

    fig, axes = plt.subplots(1, 2, figsize=(17, 13), sharey=False)
    ax = axes[0]
    corder = ladder_order(ckids, rid, n)
    yc = draw(ax, ckids, rid, cx, corder, n, lambda c: TIP_C if c < n else UNRES(keep[cmask[c]]))
    rogue_marks(ax, corder, s, 1.012)
    for i, lab in label.items():
        ax.annotate(lab, (cx[i], yc[i]), xytext=(-14, 0), textcoords="offset points", fontsize=10, fontweight="bold",
                    color="black", ha="right", va="center")
        ax.plot(cx[i], yc[i], "o", ms=7, mfc="none", mec="black", mew=1.3, zorder=5)
    ax.set_title(f"(a′) Majority-rule consensus: clades with p > 0.5 only ({len(keep)} of {n - 2}); the rest collapse into "
                 f"{len(polys)} polytomies\n(circled P1–P{len(label)}: shown in the alternatives figure)", fontsize=9)
    ax = axes[1]
    morder = ladder_order(mk, mroot, n)
    draw(ax, mk, mroot, mx, morder, n, lambda c: TIP_C if c < n else UNRES(P[mmask[c]]))
    rogue_marks(ax, morder, s, 1.012)
    mvals = np.array([P[mmask[v]] for v in range(n, len(pm_)) if pm_[v] >= 0])
    ax.set_title(f"(a′) Maximum-clade-credibility tree: the sampled tree whose clades are best supported overall — fully "
                 f"binary,\nso weak clades stay visible ({np.sum(mvals < 0.5)} of {len(mvals)} at p < 0.5); dates = posterior "
                 "medians of each clade's date", fontsize=9)
    for ax in axes:
        ax.set_xlim(0, 1.03)
        ax.set_ylim(-1, n)
        ax.set_yticks([])
        ax.set_xlabel("time (0 = recording start, 1 = harvest)")
    support_colorbar(fig, axes[1])
    fig.suptitle(f"Summary trees usable on real data, painted by posterior clade probability ({nd} draws; toy, k = 30). "
                 "Purple dots: cells whose sister group changes between draws (s < 0.9).", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_post_support_consensus.png", dpi=150)
    plt.close(fig)

    # ================= (b) alternatives =================
    if shown:
        fig, axes = plt.subplots(len(shown), 4, figsize=(15, 2.9 * len(shown)), squeeze=False)
        for row, a in zip(axes, shown):
            m = len(a["groups"])
            names = [chr(65 + j) for j in range(m)]
            for ax in row:
                ax.axis("off")
            for ax, (sig, frac) in zip(row, a["top"]):
                kk, rr = arrangement_tree(sig, m)
                depth = {}

                def dep(v):
                    if v not in depth:
                        depth[v] = 0 if v < m else 1 + max(dep(c) for c in kk[v])
                    return depth[v]

                dep(rr)
                xs = {v: float(depth[rr] - depth[v]) for v in depth}
                xs.update({g: float(depth[rr]) for g in range(m)})
                ordr = ladder_order(kk, rr, m)
                yy = draw(ax, kk, rr, xs, ordr, m, lambda c: "#374151", lw=2)
                for g in range(m):
                    ax.text(xs[g] + 0.08, yy[g], f"{names[g]} ({a['groups'][g]} cell{'s' if a['groups'][g] > 1 else ''})",
                            va="center", fontsize=9)
                ax.set_xlim(-0.2, depth[rr] + 1.6)
                ax.set_ylim(-0.6, m - 0.4)
                ax.set_title(f"{100 * frac:.0f}% of draws", fontsize=10)
            row[0].text(-0.15, 0.5, f"{label[a['node']]}\n{m} groups\n{a['n_distinct']} arrangements seen\n"
                        f"(n = {a['used']} draws{'' if not a['skipped'] else f'; {a['skipped']} skipped: a group split'})",
                        transform=row[0].transAxes, ha="right", va="center", fontsize=9)
        fig.suptitle("What the posterior spreads over: at each polytomy of the consensus tree, the well-supported groups below it "
                     "(A, B, …; each in > 50% of draws) and their most frequent arrangements", fontsize=10)
        fig.tight_layout(rect=(0.08, 0, 1, 0.97))
        fig.savefig(FIG / "fig_post_unres_alternatives.png", dpi=150)
        plt.close(fig)

    # ================= (c), (d) mechanism =================
    keys = [m_true[v] for v in true_nodes]
    pv = np.array([pC[k] for k in keys])
    ev = np.array([E[k] for k in keys])
    tv = np.array([t_true[v] for v in true_nodes])
    rogue_cells = sum(1 << c for c in range(n) if s[c] < 0.5)
    has_rogue = np.array([(k & rogue_cells) != 0 and k.bit_count() <= 20 for k in keys])
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.6), gridspec_kw=dict(width_ratios=[1, 1.35]))
    ax = axes[0]
    ax.hist(pv, bins=np.linspace(0, 1, 21), color="#1f4e8c")
    ax.axvline(p_prior.max(), color="black", ls="--", lw=1)
    ax.text(p_prior.max() + 0.01, ax.get_ylim()[1] * 0.9, f"prior (no data):\nmax {p_prior.max():.3f}", fontsize=8)
    ax.set_xlabel("posterior probability of a TRUE clade, p_C (0 = never sampled, 1 = always)")
    ax.set_ylabel("true clades (of 208)")
    ax.set_title("(c) support for the 208 true clades", fontsize=10)
    ax = axes[1]
    sc_ = ax.scatter(ev[~has_rogue], pv[~has_rogue], c=tv[~has_rogue], cmap="viridis", vmin=0, vmax=1, s=22, lw=0)
    ax.scatter(ev[has_rogue], pv[has_rogue], facecolor="none", edgecolor=ROGUE_C, s=40, lw=1.2,
               label="clade of ≤ 20 cells containing a rogue cell (s < 0.5)")
    bins = np.quantile(ev, np.linspace(0, 1, 9))
    mids, meds = [], []
    for a_, b_ in zip(bins[:-1], bins[1:]):
        sel = (ev >= a_) & (ev <= b_)
        mids.append(np.exp(np.mean(np.log(ev[sel]))))
        meds.append(np.mean(pv[sel]))
    ax.plot(mids, meds, "-o", color="black", lw=1.5, ms=4, label="mean p_C in eighths of E_C")
    ax.set_xscale("log")
    ax.set_xlabel("E_C: edits the clade's defining branch could record, summed over 30 tapes (expected; no dropout)")
    ax.set_ylabel("posterior probability of the true clade, p_C")
    ax.set_ylim(-0.03, 1.03)
    cb = fig.colorbar(sc_, ax=ax, pad=0.02)
    cb.set_label("date of the clade's MRCA (0 = start, 1 = harvest)")
    ax.legend(fontsize=8, loc="lower right", frameon=False)
    rho = float(stats.spearmanr(ev, pv)[0])
    ax.set_title(f"(d) why: support against the information its branch could carry (Spearman ρ = {rho:.2f})", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_post_support_mechanism.png", dpi=150)
    plt.close(fig)

    # E where the binned mean crosses 0.5
    cross = None
    for (x0, y0), (x1, y1) in zip(zip(mids, meds), zip(mids[1:], meds[1:])):
        if y0 < 0.5 <= y1:
            cross = float(np.exp(np.log(x0) + (0.5 - y0) / (y1 - y0) * (np.log(x1) - np.log(x0))))
            break
    miss = 1 - np.asarray(tr["Y"]).mean(1)
    out.update(true_clades=len(pv), p_gt_095=int(np.sum(pv > 0.95)), p_mid=int(np.sum((pv > 0.05) & (pv <= 0.95))),
               p_le_005=int(np.sum(pv <= 0.05)), expected_true_missing_per_draw=float(np.sum(1 - pv)),
               prior_p_true_max=float(p_prior.max()), prior_p_true_median=float(np.median(p_prior)), prior_draws=npri,
               spearman_E_p=rho, E_half=cross, E_bins=[float(x) for x in mids], p_bins=[float(x) for x in meds],
               E_quartiles=[float(x) for x in np.quantile(ev, [0.25, 0.5, 0.75])],
               rogue_lt_09=int(np.sum(s < 0.9)), rogue_lt_05=int(np.sum(s < 0.5)),
               spearman_rogue_vs_missing=float(stats.spearmanr(s, miss)[0]),
               missing_frac_rogue_lt05=float(miss[s < 0.5].mean()) if np.any(s < 0.5) else None,
               missing_frac_others=float(miss[s >= 0.5].mean()),
               consensus_kept=len(keep), polytomies=len(polys), mcc_lt_05=int(np.sum(mvals < 0.5)),
               mcc_rf_truth=len(V.clade_set(pm_, hm_, n) ^ frozenset(keys)),
               alternatives=[dict(label=label.get(a["node"]), groups=a["groups"], used=a.get("used"), skipped=a.get("skipped"),
                                  n_distinct=a.get("n_distinct"), top_freq=[f for _, f in a.get("top", [])]) for a in arr])
    (RES / "resolution_views_toy.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "alternatives"}, default=float))
    for a in out["alternatives"]:
        print(a)


if __name__ == "__main__":
    main()
