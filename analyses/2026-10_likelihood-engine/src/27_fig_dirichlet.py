#!/usr/bin/env python3
r"""
27_fig_dirichlet.py -- teaching figure: how the Dirichlet distribution works (notes G.4.51). Requested by Justin 2026-10-22.

Three symbols, so every probability vector (xi_1, xi_2, xi_3) is a point in a triangle (corners = all mass on one symbol,
centre = equal). Shading = Dirichlet density; dots = 300 random draws; cross = the mean alpha_i / sum(alpha).
  a-d  symmetric alpha = 1, 1.5 (SciPhy), 10, 0.4
  e    asymmetric alpha = (6, 3, 1): centred on (0.6, 0.3, 0.1), worth 10 pseudo-writes
  f    updating: prior (2, 2, 2) + observed writes (1, 8, 3) -> posterior (3, 10, 5)
  g    one coordinate on its own: xi_1 ~ Beta(alpha_1, A - alpha_1)
  h    the rare-symbol case at our scale: M = 113 symbols, 2,854 writes, one write of this symbol (values from the toy clone)
No data are fitted; numbers in h are arithmetic. Writes figures/fig_dirichlet.png.
"""
from __future__ import annotations

import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from scipy import stats

FIG = pathlib.Path(__file__).resolve().parent.parent / "figures"
CORNERS = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, np.sqrt(3) / 2]])


def to_xy(p):
    return p @ CORNERS


def triangle(ax, alpha, title, rng, extra=None):
    alpha = np.asarray(alpha, float)
    n = 120
    pts = []
    for i in range(n + 1):
        for j in range(n + 1 - i):
            k = n - i - j
            pts.append((i, j, k))
    P = (np.array(pts, float) + 1e-3) / (n + 3e-3)
    P /= P.sum(1, keepdims=True)
    dens = stats.dirichlet(alpha).pdf(P.T)
    xy = to_xy(P)
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1])
    cap = np.quantile(dens, 0.985)
    ax.tricontourf(tri, np.minimum(dens, cap), levels=24, cmap="Blues")
    d = rng.dirichlet(alpha, 300)
    dx = to_xy(d)
    ax.scatter(dx[:, 0], dx[:, 1], s=3, color="#333333", alpha=0.45, lw=0)
    m = to_xy(alpha / alpha.sum())
    ax.plot(m[0], m[1], marker="x", color="#d9822b", ms=9, mew=2.2)
    ax.plot(*np.vstack([CORNERS, CORNERS[:1]]).T, color="black", lw=0.8)
    for c, lab, off in zip(CORNERS, ("symbol 1", "symbol 2", "symbol 3"), ((-0.02, -0.07), (0.02, -0.07), (0, 0.03))):
        ax.text(c[0] + off[0], c[1] + off[1], lab, fontsize=7.5, ha="center")
    ax.set_title(title, fontsize=9.5, loc="left")
    ax.set_xlim(-0.12, 1.12)
    ax.set_ylim(-0.12, 0.97)
    ax.set_aspect("equal")
    ax.axis("off")
    if extra:
        ax.text(0.5, -0.11, extra, fontsize=7.5, ha="center", va="top", transform=ax.transData)


def main():
    rng = np.random.default_rng(22102026)
    fig = plt.figure(figsize=(16, 8.6))
    gs = fig.add_gridspec(2, 4, hspace=0.32, wspace=0.12)
    triangle(fig.add_subplot(gs[0, 0]), [1, 1, 1], "a  α = (1, 1, 1): every mix equally likely", rng,
             "flat over the triangle")
    triangle(fig.add_subplot(gs[0, 1]), [1.5, 1.5, 1.5], "b  α = (1.5, 1.5, 1.5): SciPhy's prior", rng,
             "mild pull toward equal mixes")
    triangle(fig.add_subplot(gs[0, 2]), [10, 10, 10], "c  α = (10, 10, 10): strong pull to equal", rng,
             "same mean, 30 pseudo-writes: tight")
    triangle(fig.add_subplot(gs[0, 3]), [0.4, 0.4, 0.4], "d  α = (0.4, 0.4, 0.4): sparse", rng,
             "mass at edges/corners: one or two symbols dominate")
    triangle(fig.add_subplot(gs[1, 0]), [6, 3, 1], "e  α = (6, 3, 1): centred on (0.6, 0.3, 0.1)", rng,
             "mean = α / Σα; Σα = 10 = how much the prior is worth")
    ax = fig.add_subplot(gs[1, 1])
    triangle(ax, [3, 10, 5], "f  update: prior (2,2,2) + writes (1,8,3)", rng,
             "posterior = Dirichlet(3, 10, 5): just add the counts")
    pm = to_xy(np.array([2, 2, 2]) / 6.0)
    ax.plot(pm[0], pm[1], marker="o", mfc="none", color="#d9822b", ms=8, mew=1.5)
    ax.annotate("prior mean", pm, xytext=(pm[0] - 0.33, pm[1] + 0.18), fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6))
    # g: marginal of one coordinate
    g = fig.add_subplot(gs[1, 2])
    x = np.linspace(0.001, 0.999, 500)
    for (a1, A), col, lab in [((1, 3), "#9ecae1", "α=(1,1,1): Beta(1, 2)"),
                              ((1.5, 4.5), "#4292c6", "α=(1.5,1.5,1.5): Beta(1.5, 3)"),
                              ((10, 30), "#08519c", "α=(10,10,10): Beta(10, 20)"),
                              ((6, 10), "#d9822b", "α=(6,3,1): Beta(6, 4)")]:
        g.plot(x, stats.beta(a1, A - a1).pdf(x), color=col, lw=2, label=lab)
    g.set_xlabel(r"$\xi_1$ (probability of symbol 1)", fontsize=8.5)
    g.set_ylabel("density", fontsize=8.5)
    g.set_title("g  one symbol on its own: " + r"$\xi_i\sim$ Beta$(\alpha_i,\ \Sigma\alpha-\alpha_i)$", fontsize=9.5, loc="left")
    g.legend(fontsize=7.5, frameon=False)
    # h: rare symbol at our scale
    h = fig.add_subplot(gs[1, 3])
    M, N, n1, truth = 113, 2854, 1, 1.16e-4
    xs = np.logspace(-6, -1.5, 600)
    for a, col, lab in [(1.5, "#4292c6", "symmetric Dirichlet(1.5) prior"),
                        (0.05, "#08519c", "weak prior, α = 0.05 each")]:
        post = stats.beta(a + n1, a * M + N - (a + n1))
        h.plot(xs, post.pdf(xs) * xs, color=col, lw=2, label=f"{lab}\n  posterior mean {post.mean():.1e}")
    h.axvline(truth, color="black", lw=0.9, ls=(0, (2, 2)))
    h.text(truth * 0.85, h.get_ylim()[1] * 0.55, "true ξ\n1.2e-4", fontsize=7.5, va="top", ha="right")
    h.set_xscale("log")
    h.set_xlabel(r"$\xi$ of a rare symbol (log scale)", fontsize=8.5)
    h.set_ylabel(r"posterior density per unit $\log\xi$", fontsize=8.5)
    h.set_ylim(0, 0.95)
    h.set_title("h  our scale: 113 symbols, 2,854 writes,\n    this symbol written once", fontsize=9.5, loc="left")
    h.legend(fontsize=7, frameon=False, loc="upper left")
    for axx in (g, h):
        axx.spines[["top", "right"]].set_visible(False)
        axx.tick_params(labelsize=8)
    fig.suptitle("The Dirichlet distribution: a distribution over probability vectors "
                 "(3 symbols: each point of the triangle is one mix; shading = density, dots = draws, × = mean)",
                 fontsize=11)
    fig.savefig(FIG / "fig_dirichlet.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
