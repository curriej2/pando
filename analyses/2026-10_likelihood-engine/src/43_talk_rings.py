#!/usr/bin/env python3
r"""
43_talk_rings.py -- lab-meeting figures for "the best explanation is not where the probability is" (approved by Justin
2026-10-24). Plain-language restyle of 08's ring figure, a closed-form "more unknowns" panel, and the same point on the
k = 30 topology toy's trees.

  (a) 2-D standard Gaussian (a bell-shaped posterior over two unknowns), rings of width 0.5 SD about the best point:
      plausibility of each explanation = average density in the ring; how many explanations = ring area;
      share of the probability = their product (exact: exp(-r_in^2/2) - exp(-r_out^2/2)).
  (b) share of the probability within 0.5 SD (Euclidean) of the best point for D unknowns: P(chi2_D <= 0.25), exact,
      in log10; D = 2, 10, 100, 500 (500 ~ the 485 continuous unknowns of the 210-cell test clone at stage D, rounded).
      ⚠ the test clone's posterior is not Gaussian; (b) is the Gaussian case at that dimension.
  (c) the 1,500 toy posterior trees (tasks 4-9, second halves, 250 per chain): for each, the number of the MCC tree's
      208 clades it lacks (= half the Robinson-Foulds distance, both trees binary on the same 210 cells); plus the
      number of distinct topologies and the share of draws identical to the MCC tree.
Figures: figures/talk/rings_{a_2d,b_unknowns,c_trees}.png.  Numbers: results/talk_rings.json.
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
from matplotlib.colors import LinearSegmentedColormap

HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE.parent
OUT = ENG / "figures" / "talk"

spec = importlib.util.spec_from_file_location("postviews", HERE / "38_posterior_views.py")
V = importlib.util.module_from_spec(spec)
spec.loader.exec_module(V)

C_DENS, C_AREA, C_PROB = "#2a78d6", "#eb6834", "#1baf7a"
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
INK, INK2 = "#111827", "#6b7280"
plt.rcParams.update({"font.size": 15, "axes.titlesize": 17, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})
DIMS = [2, 10, 100, 500]
R_NEAR = 0.5


def fig_rings(out):
    W, NR = 0.5, 7
    edges = np.arange(NR + 1) * W
    r_in, r_out = edges[:-1], edges[1:]
    p_ring = np.exp(-r_in ** 2 / 2) - np.exp(-r_out ** 2 / 2)
    area = np.pi * (r_out ** 2 - r_in ** 2)
    dens = p_ring / area
    rng = np.random.default_rng(13102026)
    pts = rng.standard_normal((3000, 2))

    fig = plt.figure(figsize=(16, 8))
    gs = fig.add_gridspec(3, 2, width_ratios=[1, 1.1], hspace=0.75, wspace=0.22)
    ax = fig.add_subplot(gs[:, 0])
    g = np.linspace(-3.6, 3.6, 600)
    X, Y = np.meshgrid(g, g)
    Z = np.exp(-(X ** 2 + Y ** 2) / 2)
    ax.imshow(Z, extent=[g[0], g[-1], g[0], g[-1]], origin="lower",
              cmap=LinearSegmentedColormap.from_list("seq", ["#ffffff"] + SEQ))
    th = np.linspace(0, 2 * np.pi, 400)
    for r in edges[1:]:
        ax.plot(r * np.cos(th), r * np.sin(th), color=INK2, lw=0.9)
    ax.scatter(*pts.T, s=3, color=INK, alpha=0.35, lw=0)
    ax.plot(0, 0, "*", color="#facc15", ms=22, mec=INK, mew=1.2, zorder=5)
    ax.annotate("best explanation", (0, 0), xytext=(1.2, 2.9), fontsize=14, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.5))
    for i in range(NR):
        rm = (r_in[i] + r_out[i]) / 2
        ax.text(-rm * np.cos(np.pi / 4), -rm * np.sin(np.pi / 4), f"{i + 1}", color="white" if i < 3 else INK,
                fontsize=12, ha="center", va="center", fontweight="bold")
    ax.set_aspect("equal")
    ax.set_xlim(-3.6, 3.6)
    ax.set_ylim(-3.6, 3.6)
    ax.set_xlabel("unknown 1  (standard deviations from the best)")
    ax.set_ylabel("unknown 2  (standard deviations from the best)")
    ax.set_title("Two unknowns: every dot is one plausible explanation", loc="left", fontsize=15)
    ax.spines[["top", "right"]].set_visible(True)

    rows = [(dens / dens.max(), C_DENS, "how plausible each explanation is", "highest at the best explanation"),
            (area / area.max(), C_AREA, "how many explanations at this distance", "grows outward"),
            (p_ring, C_PROB, "share of all the probability  =  plausibility × how many",
             f"the best explanation's ring holds only {100 * p_ring[0]:.0f}%")]
    xb = np.arange(NR)
    for row, (vals, col, title, note) in enumerate(rows):
        a = fig.add_subplot(gs[row, 1])
        a.bar(xb, vals, color=col, width=0.78)
        a.set_title(title, loc="left", fontsize=15, pad=24)
        a.text(0, 1.04, note, transform=a.transAxes, fontsize=12, color=INK2, va="bottom")
        a.set_yticks([])
        a.spines["left"].set_visible(False)
        a.set_ylim(0, vals.max() * 1.3)
        a.set_xticks(xb, [f"{i + 1}" for i in range(NR)])
        if row == 2:
            for x_, v in zip(xb, vals):
                a.text(x_, v, f"{100 * v:.0f}%" if v >= 0.01 else f"{100 * v:.1f}%", ha="center", va="bottom", fontsize=12)
            a.set_xlabel("ring  (1 = closest to the best explanation)")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return dict(ring_share=p_ring.tolist(), ring_width_sd=W)


def log10_chi2_cdf(x, d, terms=200):
    """log10 P(chi2_d <= x) via the lower incomplete gamma series (scipy's logcdf underflows to -inf at large d):
    gamma(a, z) = z^a e^-z sum_k z^k / (a (a+1) ... (a+k)),  a = d/2, z = x/2;  P = gamma(a, z) / Gamma(a)."""
    from scipy.special import gammaln, logsumexp
    a, z = d / 2, x / 2
    k = np.arange(terms)
    log_terms = k * np.log(z) - np.cumsum(np.log(a + k))
    return float((a * np.log(z) - z - gammaln(a) + logsumexp(log_terms)) / np.log(10))


def fig_unknowns(out):
    lg = [log10_chi2_cdf(R_NEAR ** 2, d) for d in DIMS]                        # log10 share within 0.5 SD
    for d, v in zip(DIMS, lg):                                                  # check against scipy where it is finite
        ref = stats.chi2.logcdf(R_NEAR ** 2, d) / np.log(10)
        if np.isfinite(ref):
            assert abs(ref - v) < 1e-8 * max(1, abs(v)), (d, ref, v)
    fig, ax = plt.subplots(figsize=(11, 6.2))
    ypos = np.arange(len(DIMS))[::-1]
    rar = [-v for v in lg]                                                     # 10^rar = "1 in ..."
    ax.barh(ypos, rar, color=C_PROB, height=0.6)

    def label(v):
        if v > -2:
            return f"{100 * 10 ** v:.0f}%"
        if v > -9:
            return f"1 in {10 ** -v:,.0f}" if -v < 6 else f"1 in {10 ** -v / 1e6:.1f} million"
        return f"1 in 10$^{{{int(np.floor(-v))}}}$"

    for y_, r_, v in zip(ypos, rar, lg):
        ax.text(r_ + max(rar) * 0.01, y_, label(v), va="center", fontsize=15, fontweight="bold")
    names = [f"{d} unknowns" for d in DIMS]
    ax.set_yticks(ypos, names)
    ax.set_xlim(0, max(rar) * 1.25)
    ax.set_xlabel("how rare it is to land near the best explanation  (number of zeros in \"1 in 10…\")")
    fig.suptitle(f"Share of the probability within {R_NEAR} standard deviations\nof the best explanation", x=0.02,
                 ha="left", fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return dict(dims=DIMS, log10_share_within_0p5sd=lg)


def fig_shells(out, W=0.5, RMAX=26.0):
    """(a)'s three rows repeated at D = 2, 10, 100, 500 on one shared distance axis, rings of width W SD.
    blue  = average density in the ring, exp(-r^2/2) per unit volume -- the same function in every D; scaled to its max
    orange = ring volume, proportional to r_out^D - r_in^D; scaled to its max within the plotted range
    green = exact share of the probability in the ring, P(r_in^2 < chi2_D < r_out^2) (sums to 1 over all rings)."""
    edges = np.arange(0, RMAX + W, W)
    r_in, r_out = edges[:-1], edges[1:]
    mid = (r_in + r_out) / 2
    fig, axes = plt.subplots(3, len(DIMS), figsize=(20, 9.5), sharex=True)
    info = []
    for j, d in enumerate(DIMS):
        share = stats.chi2.cdf(r_out ** 2, d) - stats.chi2.cdf(r_in ** 2, d)
        logvol = d * np.log(r_out) + np.log1p(-np.exp(d * (np.log(np.maximum(r_in, 1e-300)) - np.log(r_out))))
        vol = np.exp(logvol - logvol.max())
        dens = np.exp(-mid ** 2 / 2)                                     # plausibility at the ring's middle distance
        near = log10_chi2_cdf(W ** 2, d)
        peak = float(mid[np.argmax(share)])
        for i, (vals, col) in enumerate([(dens, C_DENS), (vol, C_AREA), (share / share.max(), C_PROB)]):
            a = axes[i, j]
            a.bar(mid, vals, width=W * 0.85, color=col)
            a.set_yticks([])
            a.spines["left"].set_visible(False)
            a.set_ylim(0, 1.15)
        lab = f"{100 * 10 ** near:.0f}%" if near > -2 else (f"1 in {10 ** -near / 1e6:.1f} million" if near > -9
                                                           else f"1 in 10$^{{{int(np.floor(-near))}}}$")
        right = peak < RMAX / 2                                          # put the note on the side away from the hump
        axes[2, j].text(0.97 if right else 0.03, 0.95, f"nearest ring holds\n{lab}", transform=axes[2, j].transAxes,
                        ha="right" if right else "left", va="top", fontsize=13)
        axes[2, j].annotate("", (peak, 1.02), xytext=(peak, 1.12), arrowprops=dict(arrowstyle="->", color=INK, lw=1.3))
        title = f"{d} unknowns" + ("  (= figure a)" if d == 2 else "")
        axes[0, j].set_title(title, fontsize=16, loc="left")
        axes[2, j].set_xlabel("distance from the best\n(standard deviations)")
        info.append(dict(D=d, peak_ring_mid_sd=peak, log10_nearest_ring_share=near))
    for i, t in enumerate(["how plausible\neach explanation is", "how many explanations\nat this distance",
                           "share of all\nthe probability"]):
        axes[i, 0].set_ylabel(t, fontsize=14, rotation=0, ha="right", va="center", labelpad=12)
    axes[0, 0].set_xlim(0, RMAX)
    fig.suptitle("More unknowns: the same plausibility, vastly more room further out, so the probability moves away "
                 "from the best explanation", x=0.02, ha="left", fontsize=17)
    fig.text(0.02, 0.925, "Each row scaled to its own tallest bar, as in figure a.  Arrow = the ring holding the most "
             "probability.  Rings 0.5 standard deviations wide.", fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return info


def fig_trees(out):
    D = V.load_toy()
    n = D["n"]
    dr = V.draws(D, 250)
    nd = len(dr)
    cnt, draw_clades = Counter(), []
    for _, p, h in dr:
        cl = V.clade_set(p, h, n)
        draw_clades.append(cl)
        cnt.update(cl)
    P = {c: k / nd for c, k in cnt.items()}
    bi = int(np.argmax([sum(np.log(P[c]) for c in cl) for cl in draw_clades]))
    mcc = draw_clades[bi]
    miss = np.array([len(mcc - cl) for cl in draw_clades])
    topo = Counter(draw_clades)
    same_as_mcc = int(topo[mcc])
    top_count = topo.most_common(1)[0][1]
    U = float(sum(1 - P[c] for c in mcc))

    fig, ax = plt.subplots(figsize=(11, 6.2))
    bins = np.arange(0, miss.max() + 2)
    h = np.bincount(miss, minlength=len(bins) - 1) / nd
    ax.bar(bins[:-1], 100 * h, color=C_PROB, width=0.85)
    ax.bar([0], [100 * h[0]], color="#facc15", edgecolor=INK, width=0.85)
    assert same_as_mcc == 1          # the MCC tree is one of the draws, so it matches itself and (here) nothing else
    ax.annotate("the best tree",
                (0, 100 * h[0]), xytext=(1.0, 100 * h.max() * 0.35), fontsize=14,
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.5))
    ax.set_xlabel(f"clades of the best tree that a sampled tree does NOT contain  (of {len(mcc)})")
    ax.set_ylabel("share of posterior trees (%)")
    ax.set_xlim(-0.8, miss.max() + 0.8)
    ax.set_xticks(np.arange(0, miss.max() + 1, 2))
    ax.set_title(f"{nd:,} posterior trees, all different: a typical one lacks\n"
                 f"about {int(round(np.median(miss)))} of the best tree's clades", loc="left", fontsize=16)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return dict(draws=nd, distinct_topologies=len(topo), most_common_topology_count=top_count,
                draws_identical_to_mcc=same_as_mcc, mcc_clades=len(mcc), missing_median=float(np.median(miss)),
                missing_mean=float(miss.mean()), missing_range=[int(miss.min()), int(miss.max())],
                expected_missing_sum_1_minus_p=U)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    out = dict(rings=fig_rings(OUT / "rings_a_2d.png"), unknowns=fig_unknowns(OUT / "rings_b_unknowns.png"),
               shells=fig_shells(OUT / "rings_b_shells.png"), trees=fig_trees(OUT / "rings_c_trees.png"))
    (ENG / "results" / "talk_rings.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
