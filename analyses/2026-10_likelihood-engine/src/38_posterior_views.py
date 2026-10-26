#!/usr/bin/env python3
r"""
38_posterior_views.py -- five ways to show a posterior over trees (prototypes; approved by Justin 2026-10-24).

  --toy          the converged k = 30 topology-toy chains (tasks 4-9, sampler v1; one simulated 210-cell clone, no organs)
  --bench CLONE  one benchmark clone at k = 166 (results of ../2026-10_migration-benchmark; organs known; chains UNCONVERGED
                 at the time of writing -> every figure is watermarked as a prototype)
  --final        with --bench: chains finished and gated (benchmark 09_showcase.py check) -> no watermark, and only views 1-2
                 (the tree-space view would show Park's parsimony trees, which the presentation versions leave out)

Draws: the second half of every chain, thinned evenly. Time axis: toy = 1 - h (0 = recording start, 1 = harvest);
bench = 45 (1 - h) days. Heights h are the sampler's node heights (tips 0).

 1 consensus   majority-rule consensus (clades in > 50% of draws; the rest collapse to polytomies); branch colour = posterior
               probability of the clade below it; node bar = 95% interval of that clade's date across the draws that contain it;
               red x = a clade with p > 0.5 that is NOT in the true tree.
 2 densitree   200 draws overlaid at low opacity, tips in the consensus order; each internal node drawn at the mean height of
               its children (DensiTree's rule); the true tree drawn the same way beside it.
 3 treespace   classical MDS of the RF distances among posterior draws (100 per chain), the true tree, and (bench) Park's 21
               parsimony trees; plus the exact RF-to-truth distribution, which the 2-D map distorts.
 4 mrca matrix for every pair of cells, the date of their most recent common ancestor: truth, posterior median, 95% width,
               and median - truth.
 5 answer      (bench) per clone, the posterior over the Fitch seeding count k vs truth and Park's k_sel; for single-founder
               clones, the posterior over the liver MRCA day and the seeding window vs truth and Park's Step8b date.
Writes figures/fig_post_*.png and results/posterior_views{_tag}.json (the numbers quoted in the write-up).
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import re
import sys
from collections import Counter

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize

HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE.parent
BENCH = ENG.parent / "2026-10_migration-benchmark"
LIVER_C, LUNG_C, TRUTH_C, FALSE_C = "#c2410c", "#1f4e8c", "#111111", "#d62728"
CMAP = matplotlib.colors.LinearSegmentedColormap.from_list("support", plt.get_cmap("Blues")(np.linspace(0.3, 1.0, 256)))
TRUE_KEY = "__true_tree__"   # never a chain name (the toy's truth-START chains are named "truth")


# ---------------------------------------------------------------------------------------------------------------
# trees
# ---------------------------------------------------------------------------------------------------------------

def full_h(h, n):
    return np.concatenate([np.zeros(n), np.asarray(h, float)])


def node_masks(parent, h, n):
    nn = len(parent)
    m = [0] * nn
    for v in range(n):
        m[v] = 1 << v
    for v in np.argsort(h, kind="stable"):
        if parent[v] >= 0:
            m[parent[v]] |= m[v]
    return m


def clade_set(parent, h, n):
    m = node_masks(parent, h, n)
    return frozenset(m[v] for v in range(n, len(parent)) if parent[v] >= 0)


def newick_clades(text):
    text = re.sub(r":[0-9eE.+\-]+", "", text.strip().rstrip(";"))
    pos, out = 0, set()

    def node():
        nonlocal pos
        if text[pos] == "(":
            pos += 1
            m = node()
            while text[pos] == ",":
                pos += 1
                m |= node()
            pos += 1
            while pos < len(text) and text[pos] not in ",)":
                pos += 1
            out.add(m)
            return m
        mm = re.match(r"[^,()]+", text[pos:])
        pos += len(mm.group(0))
        return 1 << int(mm.group(0).rsplit("_c", 1)[1])

    root = node()
    out.discard(root)
    return frozenset(x for x in out if x.bit_count() > 1)


def consensus(draw_clades, n, thr=0.5):
    """Majority-rule consensus. Returns (prob of kept clades, parent clade of each kept clade, tip -> parent clade)."""
    cnt = Counter()
    for cl in draw_clades:
        cnt.update(cl)
    D = len(draw_clades)
    keep = {m: c / D for m, c in cnt.items() if c / D > thr}
    full = (1 << n) - 1
    nodes = sorted(keep, key=int.bit_count)
    par = {}
    for i, m in enumerate(nodes):
        par[m] = next((m2 for m2 in nodes[i + 1:] if m2 & m == m), full)
    tip_par = {v: next((m for m in nodes if m >> v & 1), full) for v in range(n)}
    return keep, par, tip_par, cnt


def tip_order(par, tip_par, n):
    full = (1 << n) - 1
    kids = {}
    for m, p in par.items():
        kids.setdefault(p, []).append(("c", m))
    for v, p in tip_par.items():
        kids.setdefault(p, []).append(("t", v))
    order = []

    def size(item):
        return 1 if item[0] == "t" else item[1].bit_count()

    def walk(m):
        for kind, x in sorted(kids.get(m, []), key=size):
            if kind == "t":
                order.append(x)
            else:
                walk(x)

    walk(full)
    return order, kids


# ---------------------------------------------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------------------------------------------

def thin(idx, k):
    return idx if len(idx) <= k else idx[np.linspace(0, len(idx) - 1, k).round().astype(int)]


def load_toy():
    # truth: the same tree 36_topo_report rebuilds (p24.build(210, 5.5, 0.10)); its node times live in the toy's sim dict,
    # which needs the jax stack -> cached once to results/topo_toy/truth.npz by --cache-truth (run under pando-hmc).
    tr = np.load(ENG / "results" / "topo_toy" / "truth.npz")
    chains = []
    for t in range(4, 10):
        z = np.load(ENG / "results" / "topo_toy" / f"task{t:02d}.npz")
        meta = json.loads((ENG / "results" / "topo_toy" / f"task{t:02d}.json").read_text())
        chains.append((meta["start"] if isinstance(meta["start"], str) else meta["kind"], z["parent"], z["h"]))
    return dict(n=int(tr["n"]), parent=tr["parent"].astype(np.int64), t=tr["t"], organ=None, chains=chains,
                scale=1.0, unit="time (0 = recording start, 1 = harvest)", tag="toy", label="topology toy, k = 30, n = 210")


def load_bench(clone):
    arr = np.load(BENCH / "results" / "sims" / f"{clone}.npz")
    meta = json.loads((BENCH / "results" / "sims" / f"{clone}.json").read_text())
    chains = []
    for f in sorted((BENCH / "results" / "ours").glob(f"{clone}_ch[0-3].npz")):
        z = np.load(f)
        info = json.loads(f.with_suffix(".json").read_text())
        if z["parent"].shape[0] >= 50:
            chains.append((info["start"]["kind"] + f" ch{info['chain']}", z["parent"], z["h"]))
    return dict(n=meta["n"], parent=arr["parent"].astype(np.int64), t=arr["t"], organ=arr["organ"], chains=chains, scale=45.0,
                unit="day", tag=f"bench_{clone}", meta=meta,
                label=f"{clone}: generator {meta['gen']}, pattern {meta['pattern']}, true seedings m^F = {meta['mF']}, k = 166")


def draws(D, per_chain):
    out = []
    for name, P, H in D["chains"]:
        idx = thin(np.arange(len(P) // 2, len(P)), per_chain)
        out += [(name, P[i].astype(np.int64), full_h(H[i], D["n"])) for i in idx]
    return out


def watermark(fig, D):
    if D["tag"].startswith("bench") and not D.get("final"):
        it = ", ".join(str(len(P)) for _, P, _ in D["chains"])
        fig.text(0.5, 0.5, "PROTOTYPE — unconverged chains, do not quote", ha="center", va="center", rotation=30,
                 fontsize=34, color="grey", alpha=0.18, zorder=100)
        fig.text(0.99, 0.005, f"iterations per chain at drawing time: {it} (second halves used)", ha="right", fontsize=7,
                 color="grey")


# ---------------------------------------------------------------------------------------------------------------
# views
# ---------------------------------------------------------------------------------------------------------------

def view_consensus(D, dr, out, fig_dir):
    n, sc = D["n"], D["scale"]
    cls = [clade_set(p, h, n) for _, p, h in dr]
    keep, par, tip_par, _ = consensus(cls, n)
    true_h = 1.0 - D["t"]
    true_cl = clade_set(D["parent"], true_h, n)
    heights = {m: [] for m in keep}
    roots = []
    for _, p, h in dr:
        m = node_masks(p, h, n)
        for v in range(n, len(p)):
            if p[v] < 0:
                roots.append(h[v])
            elif m[v] in heights:
                heights[m[v]].append(h[v])
    full = (1 << n) - 1
    order, kids = tip_order(par, tip_par, n)
    y = {("t", v): i for i, v in enumerate(order)}
    x = {("t", v): sc for v in range(n)}

    def place(m):
        ys = []
        for kind, c in kids.get(m, []):
            if kind == "c":
                place(c)
            ys.append(y[(kind, c)])
        y[("c", m)] = float(np.mean(ys))
        hh = np.median(roots) if m == full else np.median(heights[m])
        x[("c", m)] = sc * (1 - hh)

    place(full)
    fig, ax = plt.subplots(figsize=(9, 13))
    norm = Normalize(0.5, 1.0)
    segs, cols = [], []
    for m in [full] + list(keep):
        px, py = x[("c", m)], y[("c", m)]
        ch = kids.get(m, [])
        ax.plot([px, px], [min(y[c] for c in ch), max(y[c] for c in ch)], color="#555555", lw=0.6)
        for c in ch:
            segs.append([(px, y[c]), (x[c], y[c])])
            cols.append(CMAP(norm(keep[c[1]])) if c[0] == "c" else (0.75, 0.75, 0.75, 1))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=1.3))
    for m, p in keep.items():
        lo, hi = np.quantile(heights[m], [0.025, 0.975])
        ax.plot([sc * (1 - hi), sc * (1 - lo)], [y[("c", m)]] * 2, color=CMAP(norm(p)), alpha=0.35, lw=3.5, solid_capstyle="butt")
        if m not in true_cl:
            ax.plot(x[("c", m)], y[("c", m)], "x", color=FALSE_C, ms=6, mew=1.6, zorder=5)
    if D["organ"] is not None:
        for i, v in enumerate(order):
            ax.add_patch(plt.Rectangle((sc * 1.005, i - 0.5), sc * 0.02, 1, color=LIVER_C if D["organ"][v] == 1 else LUNG_C, lw=0))
    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=norm)
    cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.04)
    cb.set_label("posterior probability of the clade (branch colour)")
    ax.set_xlim(0, sc * 1.03)
    ax.set_ylim(-1, n)
    ax.set_yticks([])
    ax.set_xlabel(D["unit"])
    n_poly = sum(1 for m in [full] + list(keep) if len(kids.get(m, [])) > 2)
    rec = sum(1 for m in true_cl if keep.get(m, 0) > 0.5)
    false = sum(1 for m in keep if m not in true_cl)
    ax.set_title(f"Majority-rule consensus of {len(dr)} posterior trees — {D['label']}\n"
                 f"{len(keep)} of {n - 2} possible clades kept (p > 0.5); {n_poly} polytomies; bars = 95% interval of each clade's "
                 f"date;\n× = kept clade absent from the true tree ({false}); true clades kept: {rec} of {len(true_cl)}"
                 + ("; right strip: liver (orange) / lung (blue)" if D["organ"] is not None else ""), fontsize=9)
    watermark(fig, D)
    fig.tight_layout()
    fig.savefig(fig_dir / f"fig_post_consensus{'' if D['tag'] == 'toy' else '_' + D['tag'][6:]}.png", dpi=150)
    plt.close(fig)
    out["consensus"] = dict(draws=len(dr), kept=len(keep), possible=n - 2, polytomies=n_poly, true_kept=rec,
                            true_total=len(true_cl), false_kept=false,
                            kept_by_p={f">{a}": sum(p > a for p in keep.values()) for a in (0.5, 0.75, 0.95, 0.99)})
    return order


def tree_xy(parent, h, n, order, sc):
    yv = np.zeros(len(parent))
    yv[order] = np.arange(n)
    cnt = np.zeros(len(parent))
    acc = np.zeros(len(parent))
    for v in np.argsort(h, kind="stable"):
        if v >= n:
            yv[v] = acc[v] / cnt[v]
        if parent[v] >= 0:
            acc[parent[v]] += yv[v]
            cnt[parent[v]] += 1
    return sc * (1 - h), yv


def segments(parent, h, n, order, sc, liver_mask=None):
    x, yv = tree_xy(parent, h, n, order, sc)
    m = node_masks(parent, h, n) if liver_mask is not None else None
    segs, liv = [], []
    for v in range(len(parent)):
        p = parent[v]
        if p >= 0:
            segs.append([(x[p], yv[p]), (x[v], yv[v])])
            liv.append(liver_mask is not None and (m[v] & ~liver_mask) == 0)
    return segs, liv


def view_densitree(D, dr, order, out, fig_dir, k=200):
    n, sc = D["n"], D["scale"]
    liver = None if D["organ"] is None else sum(1 << int(v) for v in np.nonzero(D["organ"] == 1)[0])
    sel = [dr[i] for i in thin(np.arange(len(dr)), k)]
    fig, axes = plt.subplots(1, 2, figsize=(14, 11), sharey=True)
    S, C = [], []
    for _, p, h in sel:
        s, lv = segments(p, h, n, order, sc, liver)
        S += s
        C += [LIVER_C if a else LUNG_C for a in lv]
    axes[0].add_collection(LineCollection(S, colors=C, linewidths=0.5, alpha=max(0.02, 4.0 / len(sel))))
    s, lv = segments(D["parent"], 1 - D["t"], n, order, sc, liver)
    axes[1].add_collection(LineCollection(s, colors=[LIVER_C if a else TRUTH_C for a in lv], linewidths=0.7))
    for ax, ttl in zip(axes, (f"{len(sel)} posterior trees overlaid (opacity {max(0.02, 4.0 / len(sel)):.2f} each)",
                              "the true tree, drawn the same way")):
        ax.set_xlim(0, sc * 1.01)
        ax.set_ylim(-1, n)
        ax.set_yticks([])
        ax.set_xlabel(D["unit"])
        ax.set_title(ttl, fontsize=10)
    fig.suptitle(f"DensiTree — {D['label']}\nTips in the consensus order; each internal node at the mean height of its children. "
                 "Crisp = the draws agree; a fan = they disagree" + ("; orange = an all-liver clade" if liver is not None else ""),
                 fontsize=10)
    watermark(fig, D)
    fig.tight_layout()
    fig.savefig(fig_dir / f"fig_post_densitree{'' if D['tag'] == 'toy' else '_' + D['tag'][6:]}.png", dpi=150)
    plt.close(fig)
    out["densitree"] = dict(trees=len(sel))


def view_treespace(D, out, fig_dir, per_chain=100):
    n = D["n"]
    items, kinds = [], []
    for name, P, H in D["chains"]:
        for i in thin(np.arange(len(P) // 2, len(P)), per_chain):
            items.append(clade_set(P[i].astype(np.int64), full_h(H[i], n), n))
            kinds.append(name)
    items.append(clade_set(D["parent"], 1 - D["t"], n))
    kinds.append(TRUE_KEY)
    pars = []
    if D["tag"].startswith("bench"):
        clone = D["tag"][6:]
        for d in sorted((BENCH / "park_out" / "work" / "trees").glob(f"{clone}_*")):
            f, mj = d / "mp_tree.nwk", d / "meta.json"
            if f.exists() and mj.exists():
                sc_ = json.loads(mj.read_text()).get("mp_score_final")
                if sc_ is not None:
                    pars.append((sc_, d.name))
                    items.append(newick_clades(f.read_text()))
                    kinds.append("parsimony")
    m = len(items)
    R = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1, m):
            R[i, j] = R[j, i] = len(items[i] ^ items[j])
    J = np.eye(m) - 1.0 / m
    B = -0.5 * J @ (R ** 2) @ J
    w, V = np.linalg.eigh(B)
    w, V = w[::-1], V[:, ::-1]
    X = V[:, :2] * np.sqrt(np.maximum(w[:2], 0))
    expl = float(w[:2].sum() / w[w > 0].sum())
    iu = np.triu_indices(m, 1)
    E = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
    rho = float(stats.spearmanr(R[iu], E[iu])[0])
    ti = kinds.index(TRUE_KEY)
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax = axes[0]
    names = [k for k in dict.fromkeys(kinds) if k not in (TRUE_KEY, "parsimony")]
    pal = ["#1f4e8c", "#5b8fd1", "#b45309", "#e08a2c", "#6b7280", "#9ca3af"]
    for c, name in zip(pal, names):
        ii = [i for i, k in enumerate(kinds) if k == name]
        ax.scatter(X[ii, 0], X[ii, 1], s=10, color=c, alpha=0.7, lw=0, label=f"posterior draws, {name}-start chains" if D["tag"] == "toy" else f"posterior draws, {name}")
    best = None
    if pars:
        best = min(s for s, _ in pars)
        ii = [i for i, k in enumerate(kinds) if k == "parsimony"]
        near = [s <= best * 1.01 for s, _ in pars]
        ax.scatter(X[[i for i, a in zip(ii, near) if a], 0], X[[i for i, a in zip(ii, near) if a], 1], marker="D", s=40,
                   facecolor="#16a34a", edgecolor="white", lw=0.8, label="Park parsimony, within 1% of best score", zorder=4)
        ax.scatter(X[[i for i, a in zip(ii, near) if not a], 0], X[[i for i, a in zip(ii, near) if not a], 1], marker="D", s=40,
                   facecolor="none", edgecolor="#16a34a", lw=1.2, label="Park parsimony, other starts", zorder=4)
    ax.scatter(*X[ti], marker="*", s=260, color="black", edgecolor="white", lw=1, label="true tree", zorder=5)
    ax.set_xlabel("MDS axis 1 (RF units)")
    ax.set_ylabel("MDS axis 2 (RF units)")
    ax.legend(fontsize=7, loc="best", frameon=False)
    ax.set_title(f"Tree space: classical MDS of RF distances ({m} trees)\n2 axes carry {100 * expl:.0f}% of the positive "
                 f"variance; rank agreement 2-D vs true RF = {rho:.2f} (1 = no distortion)", fontsize=9)
    ax = axes[1]
    post = [i for i, k in enumerate(kinds) if k not in (TRUE_KEY, "parsimony")]
    d_post = R[ti, post]
    bins = np.arange(0, max(R[ti].max(), 1) + 4, 2)
    ax.hist(d_post, bins=bins, color="#1f4e8c", alpha=0.8, label=f"posterior draws (n = {len(post)})")
    if pars:
        ii = [i for i, k in enumerate(kinds) if k == "parsimony"]
        for i, (s, _) in zip(ii, pars):
            ax.axvline(R[ti, i], color="#16a34a", lw=1.4 if s <= best * 1.01 else 0.8, ls="-" if s <= best * 1.01 else ":")
        ax.plot([], [], color="#16a34a", label="Park parsimony trees (solid = within 1%)")
    ax.set_xlabel(f"RF distance to the true tree (exact; 0 = identical, max {2 * (n - 2)})")
    ax.set_ylabel("posterior draws")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("The same trees, distance to the truth only (no projection)", fontsize=9)
    fig.suptitle(D["label"], fontsize=10)
    watermark(fig, D)
    fig.tight_layout()
    fig.savefig(fig_dir / f"fig_post_treespace{'' if D['tag'] == 'toy' else '_' + D['tag'][6:]}.png", dpi=150)
    plt.close(fig)
    out["treespace"] = dict(trees=m, var_2axes=expl, spearman_2d_vs_rf=rho, rf_post_to_truth_median=float(np.median(d_post)),
                            rf_post_to_truth_95=[float(x) for x in np.quantile(d_post, [0.025, 0.975])],
                            rf_post_pairwise_median=float(np.median(R[np.ix_(post, post)][np.triu_indices(len(post), 1)])),
                            parsimony=[dict(tree=nm, score=s, rf_truth=float(R[ti, i]),
                                            rf_to_posterior_median=float(np.median(R[i, post])))
                                       for (s, nm), i in zip(pars, [i for i, k in enumerate(kinds) if k == "parsimony"])])


def mrca_matrix(parent, h, n):
    nn = len(parent)
    ch = [[] for _ in range(nn)]
    for v in range(nn):
        if parent[v] >= 0:
            ch[parent[v]].append(v)
    tips = [[v] for v in range(n)] + [[] for _ in range(nn - n)]
    M = np.zeros((n, n), np.float32)
    for v in np.argsort(h, kind="stable"):
        if v < n:
            continue
        a, b = ch[v]
        M[np.ix_(tips[a], tips[b])] = h[v]
        M[np.ix_(tips[b], tips[a])] = h[v]
        tips[v] = tips[a] + tips[b]
    return M


def view_matrix(D, dr, order, out, fig_dir, k=300):
    n, sc = D["n"], D["scale"]
    sel = [dr[i] for i in thin(np.arange(len(dr)), k)]
    A = np.stack([mrca_matrix(p, h, n) for _, p, h in sel])
    A = sc * (1 - A)                                                     # MRCA date
    o = np.asarray(order)
    med = np.median(A, 0)[np.ix_(o, o)]
    lo, hi = np.quantile(A, [0.025, 0.975], axis=0)
    wid = (hi - lo)[np.ix_(o, o)]
    tru = sc * (1 - mrca_matrix(D["parent"], 1 - D["t"], n))[np.ix_(o, o)]
    diff = med - tru
    for M in (med, wid, tru, diff):
        np.fill_diagonal(M, np.nan)
    fig, axes = plt.subplots(2, 2, figsize=(13, 12))
    vmax = np.nanmax(tru)
    specs = [(tru, "truth: date of each pair's most recent common ancestor", "Blues", 0, vmax),
             (med, "posterior median MRCA date", "Blues", 0, vmax),
             (wid, "posterior 95% interval width of the MRCA date", "Purples", 0, np.nanquantile(wid, 0.99)),
             (diff, "posterior median − truth (0 = right; + = placed too late)", "RdBu_r", -np.nanquantile(np.abs(diff), 0.99),
              np.nanquantile(np.abs(diff), 0.99))]
    for ax, (M, ttl, cm, a, b) in zip(axes.flat, specs):
        im = ax.imshow(M, cmap=cm, vmin=a, vmax=b, interpolation="nearest")
        ax.set_title(ttl, fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        cb.set_label(D["unit"] if "width" not in ttl else f"{D['unit']} (width)", fontsize=8)
        if D["organ"] is not None:
            org = D["organ"][o]
            ax.imshow(np.where(org == 1, 1.0, 0.0)[None, :], extent=(-0.5, n - 0.5, n + 4, n), cmap=matplotlib.colors.ListedColormap([LUNG_C, LIVER_C]), aspect="auto")
            ax.set_ylim(n + 4, -0.5)
    fig.suptitle(f"Cell × cell MRCA dates from {len(sel)} posterior trees — {D['label']}\nCells in the consensus order; "
                 "a block = a clade; darker = a more recent shared ancestor" + ("; strip below: liver (orange) / lung (blue)"
                                                                                if D["organ"] is not None else ""), fontsize=10)
    watermark(fig, D)
    fig.tight_layout()
    fig.savefig(fig_dir / f"fig_post_mrca_matrix{'' if D['tag'] == 'toy' else '_' + D['tag'][6:]}.png", dpi=130)
    plt.close(fig)
    iu = np.triu_indices(n, 1)
    inside = ((np.quantile(A, 0.025, 0) <= sc * (1 - mrca_matrix(D["parent"], 1 - D["t"], n)))
              & (sc * (1 - mrca_matrix(D["parent"], 1 - D["t"], n)) <= np.quantile(A, 0.975, 0)))
    out["mrca_matrix"] = dict(trees=len(sel), median_abs_err=float(np.nanmedian(np.abs(diff[iu]))),
                              median_width=float(np.nanmedian(wid[iu])), pair_coverage_95=float(inside[iu].mean()),
                              unit=D["unit"])


# ---------------------------------------------------------------------------------------------------------------
# view 5: the answer (benchmark only)
# ---------------------------------------------------------------------------------------------------------------

def liver_mrca(parent, h, liver, n):
    m = node_masks(parent, h, n)
    L = sum(1 << int(v) for v in liver)
    best = min((v for v in range(n, len(parent)) if m[v] & L == L), key=lambda v: h[v])
    p = parent[best]
    return 45 * (1 - h[best]), (45 * (1 - h[p]) if p >= 0 else 0.0)


def view_answer(out, fig_dir):
    park = {r["clone"]: r for r in csv.DictReader(open(BENCH / "results" / "park_perclone.tsv"), delimiter="\t")}
    rows = []
    for c in dict.fromkeys(f.name.split("_")[0] for f in sorted((BENCH / "results" / "ours").glob("S*_ch[0-3].npz"))):
        ks, it = [], []
        for f in sorted((BENCH / "results" / "ours").glob(f"{c}_ch[0-3].npz")):
            z = np.load(f)
            if z["k"].size >= 50:
                ks.append(z["k"][z["k"].size // 2:])
                it.append(z["k"].size)
        if ks:
            meta = json.loads((BENCH / "results" / "sims" / f"{c}.json").read_text())
            rows.append((c, meta, np.concatenate(ks), it))
    if not rows:
        return
    ncol = 6
    nrow = int(np.ceil(len(rows) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.4 * ncol, 2.3 * nrow + 0.8), squeeze=False)
    res = {}
    for ax, (c, meta, k, it) in zip(axes.flat, rows):
        kk = np.arange(0, max(5, k.max() + 1))
        pk = np.bincount(k, minlength=len(kk))[:len(kk)] / k.size
        mf, ksel = int(meta["mF"]), int(park[c]["k_sel"])
        ax.bar(kk, pk, color="#1f4e8c", width=0.8)
        ax.bar([mf], [pk[mf]], color="none", edgecolor="black", lw=1.6, width=0.8)
        ax.plot([ksel], [min(1.08, pk.max() + 0.08)], "v", color="#16a34a", ms=8)
        ax.set_ylim(0, 1.18)
        ax.set_xticks(kk[1:])
        ax.set_title(f"{c} {meta['gen']}-{meta['pattern']}\nchains {len(it)}, draws {k.size}", fontsize=7)
        res[c] = dict(pattern=meta["pattern"], gen=meta["gen"], mF=mf, park_k_sel=ksel, post_mode=int(np.argmax(pk)),
                      post_p_true=float(pk[mf]), draws=int(k.size))
    for ax in axes.flat[len(rows):]:
        ax.axis("off")
    for ax in axes[:, 0]:
        ax.set_ylabel("posterior P(k)", fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("seedings k (Fitch, lung root)", fontsize=8)
    fig.suptitle("The answer, per clone: our posterior over the number of liver seedings (bars); black outline = the truth "
                 "m^F; green ▼ = Park's selected count", fontsize=10)
    fig.text(0.5, 0.5, "PROTOTYPE — unconverged chains, do not quote", ha="center", va="center", rotation=30, fontsize=34,
             color="grey", alpha=0.18, zorder=100)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig_post_answer_count.png", dpi=150)
    plt.close(fig)
    # seeding day, single-founder clones with Park dating
    dated = []
    for c in (BENCH / "results" / "sims" / "dating_clones.txt").read_text().split():
        files = [f for f in sorted((BENCH / "results" / "ours").glob(f"{c}_ch[0-3].npz")) if np.load(f)["k"].size >= 50]
        pj = BENCH / "results" / "park_dating" / f"{c}.json"
        if files and pj.exists():
            dated.append((c, files, json.loads(pj.read_text())))
    if dated:
        fig, axes = plt.subplots(len(dated), 1, figsize=(9, 1.9 * len(dated) + 0.8), squeeze=False)
        for ax, (c, files, pk) in zip(axes[:, 0], dated):
            arr = np.load(BENCH / "results" / "sims" / f"{c}.npz")
            n = arr["organ"].size
            liver = np.nonzero(arr["organ"] == 1)[0]
            md, pd = [], []
            for f in files:
                z = np.load(f)
                for i in thin(np.arange(z["parent"].shape[0] // 2, z["parent"].shape[0]), 300):
                    a, b = liver_mrca(z["parent"][i].astype(np.int64), full_h(z["h"][i], n), liver, n)
                    md.append(a)
                    pd.append(b)
            md, pd = np.array(md), np.array(pd)
            bins = np.arange(0, 46, 0.5)
            ax.hist(pd, bins=bins, color="#9ca3af", alpha=0.7, label="parent of the liver MRCA (seeding window opens)")
            ax.hist(md, bins=bins, color="#1f4e8c", alpha=0.8, label="liver MRCA (seeding window closes)")
            ax.axvline(pk["true_seeding_day"], color="black", lw=2, label="true seeding day")
            ax.axvline(pk["true_liver_mrca_day"], color="black", lw=1, ls="--", label="true liver MRCA day")
            lo, hi = pk["park"]["seeding_ci"]
            hi = 45.0 if str(hi) == "inf" else float(hi)
            yl = ax.get_ylim()[1]
            ax.errorbar([float(pk["park"]["seeding_day"])], [yl * 0.9], xerr=[[float(pk["park"]["seeding_day"]) - lo],
                        [hi - float(pk["park"]["seeding_day"])]], fmt="v", color="#16a34a", ms=8, capsize=3,
                        label="Park Step8b: date and 95% interval" + (" (open upper)" if str(pk["park"]["seeding_ci"][1]) == "inf" else ""))
            ax.set_xlim(0, 45)
            ax.set_yticks([])
            ax.set_title(f"{c} ({json.loads((BENCH / 'results' / 'sims' / f'{c}.json').read_text())['pattern']}, single founder) — "
                         f"{len(md)} draws from {len(files)} chains", fontsize=8)
            res.setdefault(c, {}).update(liver_mrca_median=float(np.median(md)), liver_mrca_95=[float(x) for x in np.quantile(md, [0.025, 0.975])],
                                         seeding_window_95=[float(np.quantile(pd, 0.025)), float(np.quantile(md, 0.975))],
                                         true_seeding=pk["true_seeding_day"], true_mrca=pk["true_liver_mrca_day"],
                                         park=[float(pk["park"]["seeding_day"]), lo, pk["park"]["seeding_ci"][1]])
        axes[0, 0].legend(fontsize=7, loc="upper left", frameon=False)
        axes[-1, 0].set_xlabel("day")
        fig.suptitle("The answer, dating: when was the liver seeded? (single-founder clones)", fontsize=10)
        fig.text(0.5, 0.5, "PROTOTYPE — unconverged chains, do not quote", ha="center", va="center", rotation=30, fontsize=30,
                 color="grey", alpha=0.18, zorder=100)
        fig.tight_layout()
        fig.savefig(fig_dir / "fig_post_answer_dating.png", dpi=150)
        plt.close(fig)
    out["answer"] = res


# ---------------------------------------------------------------------------------------------------------------

def cache_truth():
    """Run once under the pando-hmc env: store the toy's true tree (parent, node times) for the numpy-only views."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("topology", HERE / "34_topology.py")
    T = importlib.util.module_from_spec(spec)
    sys.modules["topology"] = T
    spec.loader.exec_module(T)
    d = T.S.p24.build(210, 5.5, 0.10, False)
    sim, rec = d["sim"], d["sim"]["rec"]
    np.savez(ENG / "results" / "topo_toy" / "truth.npz", parent=np.asarray(d["parent"]), t=np.asarray(sim["t"]), n=210,
             r=np.asarray(rec.r), Lam_T=float(rec.Lam_T), N=int(rec.N), rate_knots=np.asarray(rec.rate_knots, float),
             rate_levels=np.asarray(rec.rate_levels, float), Y=np.asarray(sim["Y"]), D=np.asarray(sim["D"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--toy", action="store_true")
    ap.add_argument("--bench", default=None)
    ap.add_argument("--answer", action="store_true")
    ap.add_argument("--cache-truth", action="store_true")
    ap.add_argument("--final", action="store_true")
    a = ap.parse_args()
    if a.cache_truth:
        cache_truth()
        return
    for D in ([load_toy()] if a.toy else []) + ([load_bench(a.bench)] if a.bench else []):
        fig_dir = ENG / "figures" if D["tag"] == "toy" else BENCH / "figures"
        fig_dir.mkdir(exist_ok=True)
        D["final"] = a.final and D["tag"] != "toy"
        out = dict(label=D["label"], chains=[(nm, len(P)) for nm, P, _ in D["chains"]], final=D["final"])
        dr = draws(D, 250 if D["tag"] == "toy" else 300)
        print(D["tag"], "draws", len(dr), flush=True)
        order = view_consensus(D, dr, out, fig_dir)
        print(" consensus", out["consensus"], flush=True)
        view_densitree(D, dr, order, out, fig_dir)
        if D["final"]:
            (BENCH / "results" / f"posterior_views_{D['tag']}_final.json").write_text(json.dumps(out, indent=1, default=float))
            continue
        view_treespace(D, out, fig_dir)
        print(" treespace", {k: v for k, v in out["treespace"].items() if k != "parsimony"}, flush=True)
        view_matrix(D, dr, order, out, fig_dir)
        print(" matrix", out["mrca_matrix"], flush=True)
        res_dir = ENG / "results" if D["tag"] == "toy" else BENCH / "results"
        (res_dir / f"posterior_views_{D['tag']}.json").write_text(json.dumps(out, indent=1, default=float))
    if a.answer:
        out = {}
        view_answer(out, BENCH / "figures")
        (BENCH / "results" / "posterior_views_answer.json").write_text(json.dumps(out, indent=1, default=float))
        print(" answer", json.dumps(out)[:2000], flush=True)


if __name__ == "__main__":
    main()
