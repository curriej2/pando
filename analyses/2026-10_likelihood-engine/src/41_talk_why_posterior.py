#!/usr/bin/env python3
r"""
41_talk_why_posterior.py -- lab-meeting figures for "why posteriors" (approved by Justin 2026-10-24). Toy only.

Re-plots the k = 30 topology toy (tasks 4-9, v1; second half of each chain, 250 draws per chain = 1,500) in a talk style.
No new sampling. One simulated clone with known truth: n = 210 cells, k = 30 tapes; time = fraction of the experiment.

  MCC tree  the sampled tree maximising the sum over its clades of log p_C (the posterior's own best single tree)
  p_C       clade support = share of draws containing clade C (0 = never, 1 = always)
  E_C       expected new slots filled on C's stem branch, summed over the k tapes, median over the draws containing C:
            sum_z E[min(X_z(t_v),N) - min(X_z(t_p),N)], X_z(t) ~ Pois(r_z Lam_T W(t)); no dropout or silencing.
            ⚠ uses the TRUE r_z, Lam_T, W (the chains do not store per-tape rates per draw); stem times per draw.

Figures (figures/talk/):
  why_posterior_a_point_tree.png    the MCC tree drawn plainly -- what a single-tree method hands you
  why_posterior_b_support.png       the same tree, each branch coloured by p_C of the group below it
  why_posterior_c_coin_flip.png     one unresolved spot (the consensus polytomy of three groups of 4/6/7 cells): its three
                                    arrangements and their posterior shares against 1/3 (no information)
  why_posterior_d_edits.png         p_C against E_C for the MCC clades, with the binned mean
Numbers behind the captions: results/talk_why_posterior.json.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib
from collections import Counter

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE.parent
OUT = ENG / "figures" / "talk"


def load(name, f):
    spec = importlib.util.spec_from_file_location(name, HERE / f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


V = load("postviews", "38_posterior_views.py")
R = load("resviews", "39_resolution_views.py")

INK = "#374151"
TIP_C = "#d1d5db"
GROUP_C = ("#2563eb", "#059669", "#c026d3")     # groups A, B, C in panel c
plt.rcParams.update({"font.size": 15, "axes.titlesize": 17, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})
TIME_LABEL = "time  (0 = recording starts, 1 = harvest)"


def tree_axes(ax, n):
    ax.set_xlim(0, 1.03)
    ax.set_ylim(-1, n)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(TIME_LABEL)


def mark(ax, x, y, label=None):
    ax.plot(x, y, "o", ms=17, mfc="none", mec="black", mew=2.2, zorder=6)
    if label:
        ax.annotate(label, (x, y), xytext=(-22, 0), textcoords="offset points", ha="right", va="center", fontsize=14,
                    fontweight="bold")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    D = V.load_toy()
    tr = np.load(ENG / "results" / "topo_toy" / "truth.npz")
    n = D["n"]
    full = (1 << n) - 1
    dr = V.draws(D, 250)
    nd = len(dr)
    r, Lam, N = np.asarray(tr["r"], float), float(tr["Lam_T"]), int(tr["N"])

    def filled_all(t):          # (nodes,) -> expected filled slots summed over tapes, at each time
        mu = r[:, None] * Lam * R.W(np.asarray(t), tr["rate_knots"], tr["rate_levels"])[None, :]
        return R.expected_filled(mu, N).sum(0)

    cnt, heights, roots, stemE, draw_clades = Counter(), {}, [], {}, []
    for _, p, h in dr:
        m = V.node_masks(p, h, n)
        F = filled_all(1 - h)
        cl = set()
        for v in range(n, len(p)):
            if p[v] < 0:
                roots.append(h[v])
                continue
            cl.add(m[v])
            heights.setdefault(m[v], []).append(h[v])
            stemE.setdefault(m[v], []).append(F[v] - F[p[v]])
        draw_clades.append(cl)
        cnt.update(cl)
    P = {c: k / nd for c, k in cnt.items()}

    # ---- MCC tree, dated at the posterior median of each clade's height
    bi = int(np.argmax([sum(np.log(P[c]) for c in cl) for cl in draw_clades]))
    pm, hm = dr[bi][1], dr[bi][2]
    kids, root = R.kids_from_parent(pm)
    mmask = V.node_masks(pm, hm, n)
    x = {v: (1.0 if v < n else 1 - float(np.median(roots if pm[v] < 0 else heights[mmask[v]]))) for v in range(len(pm))}
    order = R.ladder_order(kids, root, n)
    internal = [v for v in range(n, len(pm)) if pm[v] >= 0]
    pv = np.array([P[mmask[v]] for v in internal])
    true_cl = V.clade_set(np.asarray(D["parent"], np.int64), 1 - np.asarray(D["t"], float), n)

    # ---- the spot for panel c: the consensus polytomy whose three groups have 4, 6 and 7 cells
    keep, par, tip_par, _ = V.consensus(draw_clades, n)
    ckids = {}
    for c, pc in par.items():
        ckids.setdefault(pc, []).append(c)
    for v, pc in tip_par.items():
        ckids.setdefault(pc, []).append(1 << v)
    spot = next(c for c, gs in ckids.items() if sorted(g.bit_count() for g in gs) == [4, 6, 7])
    groups = sorted(ckids[spot], key=int.bit_count)                       # A, B, C by size
    pairs = [(0, 1), (0, 2), (1, 2)]

    def pair_of(cl):
        hit = [k for k, (i, j) in enumerate(pairs) if (groups[i] | groups[j]) in cl]
        return hit[0] if len(hit) == 1 else None

    arr = Counter()
    unusable = 0
    for cl in draw_clades:
        ok = all(g in cl for g in groups if g.bit_count() > 1) and (spot == full or spot in cl)
        k = pair_of(cl) if ok else None
        if k is None:
            unusable += 1
        else:
            arr[k] += 1
    used = nd - unusable
    share = [arr[k] / used for k in range(3)]
    mcc_cl = set(mmask[v] for v in internal)
    mcc_pair = pair_of(mcc_cl)
    true_pair = pair_of(true_cl)
    spot_node = next((v for v in range(n, len(pm)) if mmask[v] == spot), None)
    # in the MCC tree, the spot is the node whose clade is the union of the three groups
    spot_y = {}

    # ================= (a) the point tree =================
    fig, ax = plt.subplots(figsize=(8.5, 11))
    y = R.draw(ax, kids, root, x, order, n, lambda c: INK, lw=1.5)
    if spot_node is not None:
        mark(ax, x[spot_node], y[spot_node])
        spot_y = dict(x=x[spot_node], y=y[spot_node])
    tree_axes(ax, n)
    ax.set_title("Maximum clade credibility (MCC) tree", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "why_posterior_a_point_tree.png", dpi=200)
    plt.close(fig)

    # ================= (b) the same tree, coloured by support =================
    fig, ax = plt.subplots(figsize=(9.6, 11))
    R.draw(ax, kids, root, x, order, n, lambda c: TIP_C if c < n else R.UNRES(P[mmask[c]]), lw=2.0)
    if spot_node is not None:
        mark(ax, x[spot_node], y[spot_node])
    tree_axes(ax, n)
    sm = plt.cm.ScalarMappable(cmap=R.UNRES, norm=Normalize(0, 1))
    cb = fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("posterior probability of the group below the branch\n(1 = certain;  red = unresolved)")
    n95, nlo = int(np.sum(pv > 0.95)), int(np.sum(pv < 0.5))
    ax.set_title(f"{n95} of {len(pv)} groups above 0.95,  {nlo} below 0.5", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "why_posterior_b_support.png", dpi=200)
    plt.close(fig)

    # ================= (c) one coin flip =================
    names = ["A", "B", "C"]
    sizes = [g.bit_count() for g in groups]
    fig = plt.figure(figsize=(13, 6.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], hspace=0.45, wspace=0.25)
    for k, (i, j) in enumerate(pairs):
        ax = fig.add_subplot(gs[0, k])
        other = ({0, 1, 2} - {i, j}).pop()
        ys = {i: 2.0, j: 1.0, other: 0.0}
        ax.plot([0, 0], [0, 1.5], color=INK, lw=2.5)
        ax.plot([0, 1], [1.5, 1.5], color=INK, lw=2.5)
        ax.plot([1, 1], [1, 2], color=INK, lw=2.5)
        for g, yy in ys.items():
            x0 = 1 if g in (i, j) else 0
            ax.plot([x0, 2], [yy, yy], color=GROUP_C[g], lw=4)
            ax.text(2.12, yy, f"{names[g]}  ({sizes[g]} cells)", va="center", fontsize=14, color=GROUP_C[g], fontweight="bold")
        ax.plot([-0.4, 0], [0.75, 0.75], color=INK, lw=2.5)
        ax.plot([-0.4, -0.4], [0, 0], alpha=0)
        ax.set_xlim(-0.5, 4.2)
        ax.set_ylim(-0.6, 2.6)
        ax.axis("off")
        tag = []
        if k == mcc_pair:
            tag.append("shown by the best tree")
        if k == true_pair:
            tag.append("true")
        ax.set_title(f"{100 * share[k]:.1f}% of posterior trees" + (f"\n({'; '.join(tag)})" if tag else "\n "), fontsize=15)
    ax = fig.add_subplot(gs[1, :])
    labels = [f"{names[i]} with {names[j]}" for i, j in pairs]
    ax.barh(range(3), [100 * s for s in share], color="#9ca3af", height=0.6)
    ax.axvline(100 / 3, color="black", ls="--", lw=1.5)
    ax.text(100 / 3 + 0.8, -0.55, "no information (1 in 3)", fontsize=13, va="center")
    for k, s in enumerate(share):
        ax.text(1.0, k, f"{100 * s:.1f}%", va="center", ha="left", fontsize=13, color="white", fontweight="bold")
    ax.set_yticks(range(3), labels)
    ax.set_ylim(2.5, -0.9)
    ax.set_xlim(0, 60)
    ax.set_xlabel("share of posterior trees with this pairing (%)")
    fig.suptitle("Where the data are silent, the posterior says so", x=0.06, ha="left", fontsize=17, y=1.0)
    fig.savefig(OUT / "why_posterior_c_coin_flip.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ================= (d) why: edits on the branch =================
    E = np.array([np.median(stemE[mmask[v]]) for v in internal])
    Ec = np.clip(E, 0.05, None)
    fig, ax = plt.subplots(figsize=(10, 6.6))
    ax.scatter(Ec, pv, s=30, color="#1f4e8c", alpha=0.45, lw=0)
    qs = np.quantile(Ec, np.linspace(0, 1, 9))
    mids, means = [], []
    for a_, b_ in zip(qs[:-1], qs[1:]):
        sel = (Ec >= a_) & (Ec <= b_)
        mids.append(float(np.exp(np.mean(np.log(Ec[sel])))))
        means.append(float(np.mean(pv[sel])))
    ax.plot(mids, means, "-o", color="black", lw=2.2, ms=6, label="average in each eighth of the branches")
    ax.set_xscale("log")
    ax.set_xticks([0.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_xlabel("edits the branch could write  (expected, summed over 30 tapes)")
    ax.set_ylabel("posterior probability of the group")
    ax.set_ylim(-0.04, 1.06)
    ax.legend(loc="lower right", frameon=False, fontsize=13)
    rho = float(stats.spearmanr(E, pv)[0])
    ax.set_title("A branch is known if edits landed on it", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "why_posterior_d_edits.png", dpi=200)
    plt.close(fig)

    out = dict(draws=nd, mcc_internal_clades=len(pv), mcc_p_gt_095=n95, mcc_p_lt_05=nlo,
               mcc_rf_to_truth=len(mcc_cl ^ set(true_cl)), mcc_clades_true=int(sum(c in true_cl for c in mcc_cl)),
               spot=dict(group_sizes=sizes, pairs=["A+B", "A+C", "B+C"], share=share, draws_used=used, draws_unusable=unusable,
                         mcc_pair=mcc_pair, true_pair=true_pair, spot_is_root=spot == full, spot_in_mcc=spot_node is not None,
                         spot_p=P.get(spot, 1.0), **spot_y),
               edits=dict(spearman=rho, bin_E=mids, bin_mean_p=means,
                          E_quartiles=[float(q) for q in np.quantile(E, [0.25, 0.5, 0.75])],
                          rates="TRUE r_z, Lam_T, W (not stored per draw); stem times per draw"))
    (ENG / "results" / "talk_why_posterior.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
