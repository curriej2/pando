#!/usr/bin/env python3
r"""
42_talk_clock_ridge.py -- lab-meeting figures for the clock-shape ridge (approved by Justin 2026-10-24). Cartoon only:
no data, no fitting; every number is closed-form arithmetic on a hand-made 8-cell tree.

  t        calendar time, fraction of the experiment (0 = recording starts, 1 = harvest)
  W(t)     share of the experiment's editing done by time t (W(0) = 0, W(1) = 1); total editing is fixed
  u        a node's position in editing time, u = W(t)
  rho      early/late speed ratio of a two-level clock with its switch at t = 0.5 (the engine profile's sym_W):
           W(t) = t * 2 rho/(rho+1) for t <= 0.5, else rho/(rho+1) + (t - 0.5) * 2/(rho+1)
Why the trees are equally likely: with no silencing and a fixed insert composition, the likelihood depends on node times
only through the expected edits per branch, Lam_T r_z [W(t_child) - W(t_parent)]. The tree is drawn in u, so every branch
carries the same expected edits under every clock (asserted below); only the calendar dates t = W^{-1}(u) move.
The engine verified the same symmetry on a 210-cell clone (profile 'sym_W', |drop| <= 1e-4 nats over rho in [1/20, 20]).

Figures (figures/talk/):
  clock_ridge_a_clocks.png   three clocks: steady (rho = 1), fast early (rho = 4), fast late (rho = 1/4)
  clock_ridge_b_trees.png    the same tree and the same edits (ticks), dated with each clock
  clock_ridge_c_ridge.png    date of the marked node X against rho -- the ridge
  clock_ridge_d_outside.png  the ridge plus an ILLUSTRATIVE outside clock measurement (rho 2.5-6.5) -> a date range
"""
from __future__ import annotations

import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "figures" / "talk"

INK = "#374151"
CLOCKS = [("steady", 1.0, "#374151"), ("fast early  (4× then 1×)", 4.0, "#2563eb"), ("fast late  (1× then 4×)", 0.25, "#d97706")]
TIME_LABEL = "time  (0 = recording starts, 1 = harvest)"
MEAS = (2.5, 4.0, 6.5)          # illustrative outside measurement of rho: low, centre, high
plt.rcParams.update({"font.size": 15, "axes.titlesize": 17, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})

# ---- the cartoon tree, in editing time u. Node 'F' is the founder (u = 0); tips are at u = 1.
PARENT = {"R": "F", "N1": "R", "X": "R", "N3": "N1", "N4": "N1", "N5": "X", "N6": "X",
          "c1": "N3", "c2": "N3", "c3": "N4", "c4": "N4", "c5": "N5", "c6": "N5", "c7": "N6", "c8": "N6"}
U = {"F": 0.0, "R": 0.10, "N1": 0.30, "X": 0.50, "N3": 0.64, "N4": 0.80, "N5": 0.72, "N6": 0.88,
     **{f"c{i}": 1.0 for i in range(1, 9)}}
TIPS = [f"c{i}" for i in range(1, 9)]
TICKS_PER_UNIT = 14             # cartoon density of edits per unit of editing time


def W(t, rho):
    t = np.asarray(t, float)
    a = rho / (rho + 1)
    return np.where(t <= 0.5, t * 2 * a, a + (t - 0.5) * 2 / (rho + 1))


def W_inv(u, rho):
    u = np.asarray(u, float)
    a = rho / (rho + 1)
    return np.where(u <= a, u / (2 * a), 0.5 + (u - a) * (rho + 1) / 2)


def ticks(node):
    """Edit positions (editing time) on the branch above node: evenly spaced, fixed by the branch's length in u."""
    u0, u1 = U[PARENT[node]], U[node]
    m = int(round(TICKS_PER_UNIT * (u1 - u0)))
    return u0 + (u1 - u0) * (np.arange(m) + 0.5) / max(m, 1) if m else np.array([])


def y_positions():
    y = {c: float(i) for i, c in enumerate(TIPS)}
    kids = {}
    for v, p in PARENT.items():
        kids.setdefault(p, []).append(v)

    def place(v):
        if v not in y:
            y[v] = float(np.mean([place(c) for c in kids[v]]))
        return y[v]

    place("F")
    y["F"] = y["R"]
    return y, kids


def draw_tree(ax, rho, colour, y, kids):
    t = {v: float(W_inv(U[v], rho)) for v in U}
    for v, p in PARENT.items():
        ax.plot([t[p], t[v]], [y[v], y[v]], color=colour, lw=2.6, solid_capstyle="butt", zorder=2)
        for uu in ticks(v):
            tt = float(W_inv(uu, rho))
            ax.plot([tt, tt], [y[v] - 0.22, y[v] + 0.22], color=colour, lw=1.4, zorder=3)
    for p, cs in kids.items():
        if p != "F":
            ax.plot([t[p], t[p]], [min(y[c] for c in cs), max(y[c] for c in cs)], color=colour, lw=2.6, zorder=2)
    ax.plot(t["X"], y["X"], "o", ms=16, mfc="white", mec="black", mew=2.0, zorder=5)
    ax.text(t["X"], y["X"], "X", ha="center", va="center", fontsize=11, fontweight="bold", zorder=6)
    return t


def ridge_axes(ax):
    ax.set_xscale("log")
    ax.set_xticks([1 / 20, 1 / 4, 1, 4, 20], ["1/20", "1/4", "1", "4", "20"])
    ax.minorticks_off()
    ax.set_xlim(1 / 22, 22)
    ax.set_ylim(0, 1)
    ax.set_xlabel("how much faster the recorder runs early than late\n(early speed ÷ late speed)")
    ax.set_ylabel("date of node X\n(fraction of the experiment)")
    ax.text(1 / 21, 0.03, "← faster late", fontsize=12, color="#6b7280")
    ax.text(21, 0.03, "faster early →", fontsize=12, color="#6b7280", ha="right")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # check: each branch's share of editing is identical under every clock (u is the clock-free coordinate)
    for _, rho, _ in CLOCKS:
        assert np.allclose(W(W_inv(np.array(list(U.values())), rho), rho), list(U.values()), atol=1e-12)
    y, kids = y_positions()
    tgrid = np.linspace(0, 1, 401)

    # ================= A: the clocks =================
    fig, ax = plt.subplots(figsize=(8.5, 6.6))
    for name, rho, col in CLOCKS:
        ax.plot(tgrid, W(tgrid, rho), color=col, lw=3, label=name)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(TIME_LABEL)
    ax.set_ylabel("share of all editing done so far")
    ax.legend(frameon=False, loc="upper left", fontsize=13)
    ax.set_title("Three recorder clocks, same total editing", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "clock_ridge_a_clocks.png", dpi=200)
    plt.close(fig)

    # ================= B: the same tree and edits under each clock =================
    fig, axes = plt.subplots(3, 1, figsize=(10, 11.5), sharex=True)
    dates = {}
    for ax, (name, rho, col) in zip(axes, CLOCKS):
        t = draw_tree(ax, rho, col, y, kids)
        dates[name] = t["X"]
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_ylim(-0.8, 7.8)
        ax.set_title(name, loc="left", color=col, fontsize=15)
    axes[-1].set_xlim(0, 1.02)
    axes[-1].set_xlabel(TIME_LABEL)
    fig.suptitle("The same tree and the same edits (ticks), dated with each clock:\n"
                 "all three explain the data equally well", x=0.04, ha="left", fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(OUT / "clock_ridge_b_trees.png", dpi=200)
    plt.close(fig)

    # ================= C: the ridge =================
    rgrid = np.exp(np.linspace(np.log(1 / 20), np.log(20), 400))
    tX = W_inv(U["X"], rgrid)
    fig, ax = plt.subplots(figsize=(9.5, 6.6))
    ax.plot(rgrid, tX, color=INK, lw=3)
    for name, rho, col in CLOCKS:
        ax.plot(rho, W_inv(U["X"], rho), "o", ms=12, color=col, zorder=4)
    ax.text(1.15, float(W_inv(U["X"], 1.15)) + 0.06, "every point on this curve\nfits the edits equally well", fontsize=13)
    ridge_axes(ax)
    ax.set_title("Each clock implies a different date for X", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "clock_ridge_c_ridge.png", dpi=200)
    plt.close(fig)

    # ================= D: an outside clock measurement =================
    lo, mid, hi = MEAS
    d_lo, d_mid, d_hi = (float(W_inv(U["X"], r)) for r in (hi, mid, lo))   # date falls as rho rises
    fig, ax = plt.subplots(figsize=(9.5, 6.6))
    ax.axvspan(lo, hi, color="#2563eb", alpha=0.15, lw=0)
    ax.axhspan(d_lo, d_hi, color="#2563eb", alpha=0.15, lw=0)
    ax.plot(rgrid, tX, color=INK, lw=3)
    sel = (rgrid >= lo) & (rgrid <= hi)
    ax.plot(rgrid[sel], tX[sel], color="#2563eb", lw=5)
    ax.text(np.sqrt(lo * hi), 0.93, "outside clock\nmeasurement\n(illustrative)", ha="center", va="top", fontsize=12,
            color="#1e40af")
    ax.text(1 / 20, (d_lo + d_hi) / 2, f"date of X:\n{d_lo:.2f}–{d_hi:.2f}", va="center", fontsize=13, color="#1e40af")
    ridge_axes(ax)
    ax.set_title("A measurement of the clock pins the date", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "clock_ridge_d_outside.png", dpi=200)
    plt.close(fig)

    print("node X editing-time position u =", U["X"])
    for name, rho, _ in CLOCKS:
        print(f"  {name:28s} rho = {rho:<5} date of X = {dates[name]:.4f}")
    print(f"  ridge over rho 1/20..20: date of X {tX.max():.4f} .. {tX.min():.4f}")
    print(f"  illustrative measurement rho {lo}-{hi} (centre {mid}) -> date {d_lo:.4f}-{d_hi:.4f} (centre {d_mid:.4f})")


if __name__ == "__main__":
    main()
