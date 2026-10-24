#!/usr/bin/env python3
r"""
40_resolvability.py -- "how resolvable is this tree from the data" (approved by Justin 2026-10-24; toy first).

Clades = the n-2 non-root clades of the maximum-clade-credibility (MCC) tree (the sampled tree maximising the sum of log clade
probabilities over 1,500 draws, second halves of the 6 k = 30 toy chains).
  p_C   share of draws containing C (0-1)
  m_C   size in cells (also m_C / n)
  E_C   expected new slots filled on C's stem branch, summed over the k tapes, median over the draws containing C:
        sum_z E[min(X_z(t_v),N) - min(X_z(t_p),N)], X_z(t) ~ Pois(r_z Lam_T W(t)).  ⚠ The chains do not store per-tape rates
        per draw, so r_z, Lam_T, W are the TRUE values (simulation); stem times are per draw. On real data this needs either
        per-draw rates saved by the sampler or posterior-median rates.
  R_b   per size bin, shares of clades with p > 0.95 / 0.5-0.95 / < 0.5
  U     sum_C (1 - p_C): expected number of the MCC tree's clades a single draw lacks
  calibration (simulation only): among MCC clades with p_C in a bin, the share that are true clades.
Also: one 3-group consensus polytomy as a worked example of nesting (groups' support vs pairings' support).
Writes figures/fig_post_resolvability.png, results/resolvability_toy.json.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib
from collections import Counter

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE.parent


def load(name, f):
    spec = importlib.util.spec_from_file_location(name, HERE / f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


V = load("postviews", "38_posterior_views.py")
R = load("resviews", "39_resolution_views.py")
SIZE_BINS = [(2, 2), (3, 4), (5, 8), (9, 16), (17, 64), (65, 10 ** 6)]
P_BINS = [0, 0.2, 0.4, 0.6, 0.8, 0.95, 1.0001]


def main():
    D = V.load_toy()
    tr = np.load(ENG / "results" / "topo_toy" / "truth.npz")
    n = D["n"]
    dr = V.draws(D, 250)
    nd = len(dr)
    r, Lam, N = tr["r"], float(tr["Lam_T"]), int(tr["N"])
    Wt = lambda t: R.W(t, tr["rate_knots"], tr["rate_levels"])
    filled = lambda t: R.expected_filled(r * Lam * Wt(t), N).sum()
    cnt, stemE, draw_clades = Counter(), {}, []
    for _, p, h in dr:
        m = V.node_masks(p, h, n)
        cl = set()
        for v in range(n, len(p)):
            if p[v] >= 0:
                cl.add(m[v])
                stemE.setdefault(m[v], []).append(filled(1 - h[v]) - filled(1 - h[p[v]]))
        draw_clades.append(cl)
        cnt.update(cl)
    P = {c: k / nd for c, k in cnt.items()}
    bi = int(np.argmax([sum(np.log(P[c]) for c in cl) for cl in draw_clades]))
    mcc = sorted(draw_clades[bi], key=int.bit_count)
    true_cl = V.clade_set(np.asarray(D["parent"], np.int64), 1 - np.asarray(D["t"]), n)
    p = np.array([P[c] for c in mcc])
    msz = np.array([c.bit_count() for c in mcc])
    E = np.array([np.median(stemE[c]) for c in mcc])
    is_true = np.array([c in true_cl for c in mcc])
    U = float(np.sum(1 - p))

    fig = plt.figure(figsize=(17, 6.2))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.35, 0.05, 1.1, 1.0], height_ratios=[0.25, 1], wspace=0.55, hspace=0.05)
    ax = fig.add_subplot(gs[1, 0])
    axt = fig.add_subplot(gs[0, 0], sharex=ax)
    cax = fig.add_subplot(gs[1, 1])
    jit = np.random.default_rng(0).uniform(-0.06, 0.06, len(msz))
    sc = ax.scatter(msz * np.exp(jit), p, c=np.clip(E, 0.05, None), cmap="viridis", norm=LogNorm(0.1, 50), s=22, lw=0)
    ax.set_xscale("log")
    ax.set_xlabel("clade size m_C (cells; jittered)")
    ax.set_ylabel("posterior probability p_C")
    ax.set_ylim(-0.03, 1.03)
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("E_C: stem-branch edits (30 tapes)", fontsize=8)
    axt.hist(msz, bins=np.logspace(np.log10(2), np.log10(n), 20), color="#9ca3af")
    axt.axis("off")
    ax.set_title(f"A  each MCC clade ({len(mcc)}): size vs support", fontsize=10, loc="left", y=1.32)
    # B: stacked bars per size bin
    ax = fig.add_subplot(gs[:, 2])
    rows = []
    for j, (a, b) in enumerate(SIZE_BINS):
        sel = (msz >= a) & (msz <= b)
        k = int(sel.sum())
        f = [np.mean(p[sel] > 0.95), np.mean((p[sel] >= 0.5) & (p[sel] <= 0.95)), np.mean(p[sel] < 0.5)] if k else [0, 0, 0]
        rows.append(dict(bin=f"{a}" if a == b else (f"{a}–{b}" if b < 10 ** 6 else f"≥{a}"), clades=k, resolved=f[0], mid=f[1], low=f[2],
                         median_E=float(np.median(E[sel])) if k else None))
        bottom = 0
        for val, col in zip(f, ("#1f4e8c", "#f59e0b", "#b91c1c")):
            ax.bar(j, val, bottom=bottom, color=col, edgecolor="white", lw=1.5, width=0.8)
            bottom += val
        ax.text(j, 1.02, f"{k}", ha="center", fontsize=8)
    ax.set_xticks(range(len(SIZE_BINS)), [r_["bin"] for r_ in rows])
    ax.set_xlabel("clade size (cells)")
    ax.set_ylabel("share of clades in the size bin")
    ax.set_ylim(0, 1.08)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c, label=l) for c, l in (("#1f4e8c", "p > 0.95"), ("#f59e0b", "0.5 – 0.95"),
                                                           ("#b91c1c", "< 0.5"))], fontsize=8, loc="lower left", frameon=True)
    ax.set_title("B  resolution profile (numbers = clades per bin)", fontsize=10, loc="left")
    # C: calibration
    ax = fig.add_subplot(gs[:, 3])
    cal = []
    for a, b in zip(P_BINS[:-1], P_BINS[1:]):
        sel = (p >= a) & (p < b)
        k = int(sel.sum())
        cal.append(dict(bin=[a, min(b, 1.0)], clades=k, mean_p=float(p[sel].mean()) if k else None,
                        true_share=float(is_true[sel].mean()) if k else None))
        if k:
            se = np.sqrt(max(is_true[sel].mean() * (1 - is_true[sel].mean()), 1e-9) / k)
            ax.errorbar(p[sel].mean(), is_true[sel].mean(), yerr=1.96 * se, fmt="o", color="black", capsize=3)
            ax.text(p[sel].mean() + 0.02, is_true[sel].mean() - 0.06, f"n={k}", fontsize=8)
    ax.plot([0, 1], [0, 1], color="#9ca3af", ls="--")
    ax.set_xlim(0, 1.05)
    ax.set_ylim(-0.1, 1.1)
    ax.set_xlabel("posterior probability p_C (bin mean)")
    ax.set_ylabel("share of those clades in the TRUE tree")
    ax.set_title("C  calibration (simulation only; one clone ⇒ anecdotal)", fontsize=10, loc="left")
    fig.suptitle(f"How resolvable is this tree? Toy clone, k = 30 tapes, n = 210 cells, {nd} posterior draws.  "
                 f"{100 * np.mean(p > 0.95):.0f}% of MCC clades at p > 0.95;  U = Σ(1 − p) = {U:.1f} clades missing from a typical draw",
                 fontsize=10)
    fig.savefig(ENG / "figures" / "fig_post_resolvability.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # worked nesting example: a 3-group consensus polytomy with groups of >= 3 cells
    keep, par, tip_par, _ = V.consensus(draw_clades, n)
    kids = {}
    for m, pm in par.items():
        kids.setdefault(pm, []).append(m)
    for v, pm in tip_par.items():
        kids.setdefault(pm, []).append(1 << v)
    example = None
    for node, gs_ in kids.items():
        if len(gs_) == 3 and all(g.bit_count() >= 3 for g in gs_):
            a, b, c = gs_
            example = dict(groups_size=[g.bit_count() for g in gs_], groups_p=[P.get(g, 0) for g in gs_],
                           pair_p={"A+B": P.get(a | b, 0), "A+C": P.get(a | c, 0), "B+C": P.get(b | c, 0)},
                           parent_p=P.get(node, 1.0 if node == (1 << n) - 1 else 0))
            break
    out = dict(draws=nd, mcc_clades=len(mcc), U=U, share_p_gt_095=float(np.mean(p > 0.95)), size_bins=rows, calibration=cal,
               spearman_E_p=float(__import__("scipy.stats").stats.spearmanr(E, p)[0]),
               spearman_size_p=float(__import__("scipy.stats").stats.spearmanr(msz, p)[0]),
               spearman_size_E=float(__import__("scipy.stats").stats.spearmanr(msz, E)[0]),
               nesting_example=example, rates="TRUE r_z, Lam_T, W (not stored per draw)")
    (ENG / "results" / "resolvability_toy.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
