#!/usr/bin/env python3
r"""
44_talk_likelihood.py -- lab-meeting figures for the likelihood (approved by Justin 2026-10-25). One cartoon used four ways.

CARTOON  4 cells ((c0, c1), (c2, c3)), one tape of N = 3 slots, symbols A/B/C with xi = (0.5, 0.3, 0.2); constant clock,
         Lam_T = 2.5 expected edits per tape over the experiment; silencing exposure Gam_T = 0.2 (Hbar = 18%); technical loss
         pi = 0.15 for every cell. Node times (0 = recording starts, 1 = harvest): root 0.25, ancestor of c0/c1 0.55,
         ancestor of c2/c3 0.70. Reads: c0 = ABC, c1 = AB, c2 = AC, c3 = ACB. Parameters chosen for illustration only.
Every number comes from the engine's NumPy reference twin (01_engine_ref.py):
  (1) branch kernel K[start depth -> end depth] (floating child, so symbols are summed over) for a short and a long branch;
  (2) the possible ancestor states (prefixes of the longest common prefix below each node) and the number of complete stories
      with nonzero probability, counted by enumerating the FULL state space (41 states per node);
  (3) pruning, unscaled, node by node; the total is asserted equal to the engine's loglik_tape and to brute-force enumeration;
  (4) one tape missing: the tip vector, and "why is it missing" = posterior of c3's true state split into technical loss /
      captured-but-blank / silenced, computed on the full state space; c3 alone missing vs c2 and c3 both missing.
Figures: figures/talk/likelihood_{1_kernel,2_stories,3_pruning,4_missing}.png.  Numbers: results/talk_likelihood.json.
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import math
import pathlib
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch

HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE.parent
OUT = ENG / "figures" / "talk"
spec = importlib.util.spec_from_file_location("ref", HERE / "01_engine_ref.py")
ref = importlib.util.module_from_spec(spec)
sys.modules["ref"] = ref                 # dataclasses look the module up while 01 is being executed
spec.loader.exec_module(ref)

N, M = 3, 3
SYM = "ABC"
SYM_C = ["#2563eb", "#059669", "#d97706"]
INK, INK2, GREY = "#111827", "#6b7280", "#d1d5db"
PI_TECH = 0.15
P = ref.Params(N=N, Lam_T=2.5, r=np.array([1.0]), rate=ref.PWShape([0, 1], [1]), comp_knots=np.array([0.0, 1.0]),
               xi=np.array([[0.5, 0.3, 0.2]]), Gam_T=0.2, sil=ref.PWShape([0, 1], [1]), alpha=np.zeros(4),
               beta=np.array([math.log(PI_TECH / (1 - PI_TECH))]))
PARENT = np.array([4, 4, 5, 5, 6, 6, -1])
T = np.array([1.0, 1.0, 1.0, 1.0, 0.55, 0.70, 0.25])
NAME = ["cell 1", "cell 2", "cell 3", "cell 4", "ancestor X", "ancestor Y", "root"]
READS = [(0, 1, 2), (0, 1), (0, 2), (0, 2, 1)]
YPOS = {0: 3.0, 1: 2.0, 2: 1.0, 3: 0.0, 4: 2.5, 5: 0.5, 6: 1.5}
plt.rcParams.update({"font.size": 15, "axes.titlesize": 17, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})


def word(s):
    return "blank" if len(s) == 0 else "".join(SYM[i] for i in s)


def draw_tape(ax, x, y, read, w=0.055, h=0.34, missing=False):
    """A tape as N boxes; filled boxes carry their symbol. missing=True draws a hatched 'not read' tape."""
    for j in range(N):
        if missing:
            ax.add_patch(Rectangle((x + j * w, y - h / 2), w, h, fc="white", ec=INK2, lw=1.2, hatch="///", zorder=5))
            continue
        filled = read is not None and j < len(read)
        ax.add_patch(Rectangle((x + j * w, y - h / 2), w, h, fc=SYM_C[read[j]] if filled else "white", ec=INK2, lw=1.2,
                               zorder=5))
        if filled:
            ax.text(x + (j + 0.5) * w, y, SYM[read[j]], ha="center", va="center", color="white", fontsize=12,
                    fontweight="bold", zorder=6)


def draw_tree(ax, lw=2.5, color=INK):
    kids = ref.children_of(PARENT)
    for v, p in enumerate(PARENT):
        x0 = 0.0 if p < 0 else T[p]
        ax.plot([x0, T[v]], [YPOS[v], YPOS[v]], color=color, lw=lw, solid_capstyle="butt", zorder=2)
    for v in range(4, 7):
        ys = [YPOS[c] for c in kids[v]]
        ax.plot([T[v], T[v]], [min(ys), max(ys)], color=color, lw=lw, zorder=2)
    ax.plot(0, YPOS[6], "o", ms=9, color=INK, zorder=3)
    ax.text(0, YPOS[6] - 0.32, "founder\n(blank tape)", ha="center", va="top", fontsize=12, color=INK2)


def tip_vec(read, pi):
    v = np.zeros(N + 2)
    if read is None:
        v[:N + 1] = pi
        v[0] = 1.0
        v[N + 1] = 1.0
    else:
        v[len(read)] = 1.0 - pi
    return v


def prune(reads):
    """Unscaled copy of ref.loglik_tape that keeps every node's vector (same formulas, no rescaling)."""
    lcp = ref.anchors(PARENT, 4, reads)
    kids = ref.children_of(PARENT)
    L = {c: tip_vec(reads[c], PI_TECH) for c in range(4)}
    for v in range(4, 7):
        vec = np.ones(N + 2)
        for w in kids[v]:
            vec = vec * (ref.branch_kernel(T[v], T[w], 0, lcp[w], P) @ L[w])
        if lcp[v] is not None:
            vec[len(lcp[v]) + 1:N + 1] = 0.0
            vec[N + 1] = 0.0
        L[v] = vec
    total = float(ref.branch_kernel(0.0, T[6], 0, lcp[6], P)[0] @ L[6])
    return L, lcp, total


def full_posterior_tip(reads, c):
    """P(true state of tip c | all reads), on the FULL state space, by clamping c's state."""
    states = ref.full_states(N, M)
    kids = ref.children_of(PARENT)

    def lik(clamp=None):
        L = {}
        for d in range(4):
            e = ref.full_emission(states, reads[d], PI_TECH)
            if d == c and clamp is not None:
                e = e * (np.arange(len(states)) == clamp)
            L[d] = e
        for v in range(4, 7):
            vec = np.ones(len(states))
            for w in kids[v]:
                vec = vec * (ref.full_kernel(states, ref.branch_epochs(T[v], T[w], 0, P), N) @ L[w])
            L[v] = vec
        K = ref.full_kernel(states, ref.branch_epochs(0.0, T[6], 0, P), N)
        return float(K[states.index(())] @ L[6])

    tot = lik()
    q = np.array([lik(i) for i in range(len(states))]) / tot
    sil = float(q[states.index("S")])
    q0 = float(q[states.index(())])
    blank_censored = q0 * (1 - PI_TECH)
    technical = float(1 - sil - q0) + q0 * PI_TECH
    return dict(technical=technical, blank=blank_censored, silenced=sil, check_sum=technical + blank_censored + sil)


def count_stories(reads):
    """Complete stories (a full state at every internal node) with nonzero probability -- literal enumeration."""
    states = ref.full_states(N, M)
    idx = {s: i for i, s in enumerate(states)}
    Kb = {w: ref.full_kernel(states, ref.branch_epochs(T[PARENT[w]] if PARENT[w] >= 0 else 0.0, T[w], 0, P), N)
          for w in range(7)}
    tip = {c: Kb[c] @ ref.full_emission(states, reads[c], PI_TECH) for c in range(4)}
    nz = 0
    for a6, a4, a5 in itertools.product(range(len(states)), repeat=3):
        pr = Kb[6][idx[()], a6] * Kb[4][a6, a4] * Kb[5][a6, a5]
        pr *= tip[0][a4] * tip[1][a4] * tip[2][a5] * tip[3][a5]
        nz += pr > 0
    return int(nz), len(states) ** 3


# ============================================================================================ figures

def fig_kernel(out):
    res = {}
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.4))
    labels_in = [f"{d} filled" for d in range(N + 1)]
    labels_out = [f"{d} filled" for d in range(N + 1)] + ["silenced"]
    for ax, (name, dt) in zip(axes, [("short branch", 0.12), ("long branch", 0.8)]):
        mu, G = P.Lam_T * dt, P.Gam_T * dt
        K = ref.segment_kernel(mu, G, P.xi[0], None, N)[:N + 1]
        res[name] = dict(dt=dt, expected_edits=mu, silencing_exposure=G, K=K.tolist())
        im = ax.imshow(K, cmap="Blues", vmin=0, vmax=1)
        for i in range(K.shape[0]):
            for j in range(K.shape[1]):
                if j < i:
                    ax.text(j, i, "—", ha="center", va="center", color=GREY, fontsize=13)
                else:
                    ax.text(j, i, f"{100 * K[i, j]:.0f}%" if K[i, j] >= 0.005 else "<1%", ha="center", va="center",
                            color="white" if K[i, j] > 0.55 else INK, fontsize=13)
        ax.set_xticks(range(N + 2), labels_out, rotation=0)
        ax.set_yticks(range(N + 1), labels_in)
        ax.set_xlabel("tape at the END of the branch")
        ax.set_ylabel("tape at the START")
        ax.axvline(N + 0.5, color="white", lw=4)
        ax.set_title(f"{name}: {mu:.1f} expected edits", loc="left")
        for s in ax.spines.values():
            s.set_visible(False)
    fig.suptitle("What can happen to a tape along one branch   (rows sum to 100%; edits are never removed, "
                 "so below the diagonal is impossible)", x=0.01, ha="left", fontsize=16)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return res


def fig_stories(out, lcp, nz, nall):
    fig, ax = plt.subplots(figsize=(14, 7.2))
    draw_tree(ax)
    for c in range(4):
        draw_tape(ax, 1.03, YPOS[c], READS[c])
        ax.text(1.24, YPOS[c], NAME[c], va="center", fontsize=13, color=INK2)
    opts = {}
    BOX = {6: (0.29, 1.62), 4: (0.36, 4.30), 5: (0.46, -0.45)}         # top-left option of each box, in empty space
    for v in range(4, 7):
        pre = [lcp[v][:j] for j in range(len(lcp[v]) + 1)]
        opts[NAME[v]] = [word(s) for s in pre]
        x0, y0 = BOX[v]
        bot = y0 - 0.42 * (len(pre) - 1) - 0.22
        ax.add_patch(FancyBboxPatch((x0 - 0.01, bot), 0.24, y0 + 0.22 - bot, boxstyle="round,pad=0.02", fc="#f9fafb",
                                    ec=GREY, lw=1, zorder=4))
        ax.plot([T[v], x0 + 0.115], [YPOS[v], bot if y0 > YPOS[v] else y0 + 0.22], color=GREY, lw=1.2, ls="--",
                zorder=3)
        ax.text(x0, y0 + 0.3, f"{NAME[v]} could be:", fontsize=12, color=INK2, zorder=6)
        for j, s in enumerate(pre):
            yy = y0 - 0.42 * j
            draw_tape(ax, x0 + 0.01, yy, s, w=0.04, h=0.28)
            ax.text(x0 + 0.145, yy, word(s), va="center", fontsize=12, color=INK, zorder=6)
        ax.plot(T[v], YPOS[v], "o", ms=10, mfc="white", mec=INK, mew=2, zorder=7)
    ax.set_xlim(-0.08, 1.42)
    ax.set_ylim(-1.7, 4.9)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("time  (0 = recording starts, 1 = harvest)")
    ax.set_title(f"Each ancestor can only hold what its descendants share:  {nz} possible stories here,\n"
                 f"instead of {nall:,} if any ancestor could hold any tape", loc="left")
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return opts


PY = {0: 6.0, 1: 4.0, 2: 2.0, 3: 0.0, 4: 5.0, 5: 1.0, 6: 3.0}        # pruning figure: tips 2 units apart
PBOX = {4: (0.28, 6.15), 5: (0.44, 0.75), 6: (0.29, 3.55)}           # top-left of each internal node's vector


def draw_tree_at(ax, ypos, lw=2, color="#9ca3af"):
    kids = ref.children_of(PARENT)
    for v, p in enumerate(PARENT):
        ax.plot([0.0 if p < 0 else T[p], T[v]], [ypos[v], ypos[v]], color=color, lw=lw, zorder=2)
    for v in range(4, 7):
        ys = [ypos[c] for c in kids[v]]
        ax.plot([T[v], T[v]], [min(ys), max(ys)], color=color, lw=lw, zorder=2)
    ax.plot(0, ypos[6], "o", ms=9, color=INK, zorder=3)
    for v in range(4, 7):
        ax.plot(T[v], ypos[v], "o", ms=8, mfc="white", mec=INK2, mew=1.5, zorder=3)


def vec_box(ax, x, y, vec, lcp_v, title, active=True, scale=1.0, fill="#eff6ff", tcolor=None):
    """A node's vector as a column of labelled cells; anchored nodes show only their prefixes (others are 0)."""
    rows = list(range(N + 1)) + [N + 1]
    labels = [word(lcp_v[:d]) if lcp_v is not None and d <= len(lcp_v) else f"depth {d}" for d in range(N + 1)] + ["silenced"]
    keep = [d for d in rows if (lcp_v is None) or d <= len(lcp_v)]
    h = 0.34 * scale
    WL, WV = 0.11, 0.13
    ax.text(x, y + h * 0.75, title, ha="left", va="bottom", fontsize=12.5, color=(tcolor or INK) if active else GREY,
            fontweight="bold", zorder=8)
    for j, d in enumerate(keep):
        yy = y - j * h
        val = vec[d] if vec is not None else None
        txt = "" if val is None else (f"{val:.2g}" if val >= 1e-3 or val == 0 else f"{val:.1e}")
        ax.add_patch(Rectangle((x, yy - h / 2), WL, h, fc="white", ec=GREY if not active else INK2, lw=0.9, zorder=7))
        ax.add_patch(Rectangle((x + WL, yy - h / 2), WV, h, fc=fill if active else "white",
                               ec=GREY if not active else INK2, lw=0.9, zorder=7))
        ax.text(x + 0.008, yy, labels[d], va="center", fontsize=12, color=INK if active else GREY, zorder=8)
        ax.text(x + WL + WV - 0.008, yy, txt, va="center", ha="right", fontsize=12, color=INK, zorder=8)


def fig_pruning(out, L, lcp, total, brute, nall):
    steps = [("1  start at the cells", [0, 1, 2, 3]), ("2  combine each pair", [0, 1, 2, 3, 4, 5]),
             ("3  combine at the root", [0, 1, 2, 3, 4, 5, 6])]
    fig, axes = plt.subplots(1, 3, figsize=(27, 10.5))
    for ax, (title, done) in zip(axes, steps):
        draw_tree_at(ax, PY)
        for v in range(7):
            on = v in done
            if v < 4:
                vec_box(ax, 1.04, PY[v] + 0.5, L[v] if on else None, READS[v], NAME[v], on)
            else:
                vec_box(ax, PBOX[v][0], PBOX[v][1], L[v] if on else None, lcp[v], NAME[v], on)
        ax.set_xlim(-0.08, 1.30)
        ax.set_ylim(-1.9, 6.9)
        ax.axis("off")
        ax.set_title(title, loc="left", fontsize=17)
    axes[2].text(0.0, -1.75, f"likelihood of all 4 reads = {total:.3g}\n"
                 f"brute force over all {nall:,} stories = {brute:.3g}", fontsize=14, color=INK,
                 bbox=dict(boxstyle="round,pad=0.4", fc="#fef9c3", ec=GREY))
    fig.suptitle("Felsenstein pruning: each node holds one number per possible state = "
                 "how likely everything below it is, if the ancestor's tape looked like that", x=0.01, ha="left",
                 fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out, dpi=200)
    plt.close(fig)


MSG_C, MSG_FILL = "#c2410c", "#ffedd5"
MBOX = {0: (0.74, 7.15), 1: (0.74, 5.15), 2: (0.78, 3.15), 3: (0.78, 1.15),   # message box, top-left (above its branch)
        4: (0.29, 4.45), 5: (0.31, 1.95)}
LBOX = {4: (0.29, 6.55), 5: (0.34, -0.05), 6: (0.29, 3.25)}                   # node vector L, top-left


def messages(L, lcp):
    """M[w] = K_w @ L[w]: the message from child w to its parent, on the parent's slots (zero where the parent cannot be)."""
    M = {}
    for w in range(6):
        v = PARENT[w]
        m = ref.branch_kernel(T[v], T[w], 0, lcp[w], P) @ L[w]
        if lcp[v] is not None:
            m = m.copy()
            m[len(lcp[v]) + 1:N + 1] = 0.0
            m[N + 1] = 0.0
        M[w] = m
    kids = ref.children_of(PARENT)
    for v in range(4, 7):                                         # the picture IS the equation: L_v = product of messages
        assert np.allclose(np.prod([M[w] for w in kids[v]], axis=0), L[v], rtol=1e-12, atol=0)
    return M


def arrow(ax, w, color=MSG_C, lw=3.0):
    v = PARENT[w]
    ax.annotate("", xy=(T[v] + 0.015, PY[w]), xytext=(T[w] - 0.02, PY[w]),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=22), zorder=4)


def fig_messages(out, L, lcp, total, brute, nall):
    M = messages(L, lcp)
    short = {0: "1", 1: "2", 2: "3", 3: "4", 4: "X", 5: "Y", 6: "root"}
    fig, axes = plt.subplots(1, 3, figsize=(28, 11))
    titles = ["1  each cell's vector L", "2  cells send messages to their parent",
              "3  ancestors send messages to the root"]
    for step, (ax, title) in enumerate(zip(axes, titles)):
        draw_tree_at(ax, PY)
        for c in range(4):
            draw_tape(ax, 1.03, PY[c], READS[c], w=0.045, h=0.42)
            ax.text(1.18, PY[c], NAME[c], va="center", fontsize=12.5, color=INK2)
        if step == 0:
            for c in range(4):
                vec_box(ax, 0.74, PY[c] + 1.45, L[c], READS[c], f"L  {NAME[c]}")
        if step == 1:
            for w in range(4):
                arrow(ax, w)
                vec_box(ax, *MBOX[w], M[w], lcp[PARENT[w]], f"M  {short[w]} → {short[PARENT[w]]}", fill=MSG_FILL,
                        tcolor=MSG_C)
            for v in (4, 5):
                vec_box(ax, *LBOX[v], L[v], lcp[v], f"L  {NAME[v]} = M × M")
        if step == 2:
            for v in (4, 5):
                vec_box(ax, *LBOX[v], L[v], lcp[v], f"L  {NAME[v]}", active=True, fill="#f3f4f6")
                arrow(ax, v)
                vec_box(ax, *MBOX[v], M[v], lcp[6], f"M  {short[v]} → root", fill=MSG_FILL, tcolor=MSG_C)
            vec_box(ax, *LBOX[6], L[6], lcp[6], "L  root = M × M")
            ax.annotate("", xy=(0.02, PY[6] + 0.12), xytext=(T[6] - 0.02, PY[6] + 0.12),
                        arrowprops=dict(arrowstyle="-|>", color=MSG_C, lw=3, mutation_scale=22), zorder=4)
            ax.text(0.0, -1.55, f"stem (founder is blank):  likelihood = Σ K(blank → d) · L_root(d) = {total:.3g}\n"
                    f"brute force over all {nall:,} stories = {brute:.3g}", fontsize=14, color=INK,
                    bbox=dict(boxstyle="round,pad=0.4", fc="#fef9c3", ec=GREY))
        ax.set_xlim(-0.08, 1.32)
        ax.set_ylim(-2.0, 7.9)
        ax.axis("off")
        ax.set_title(title, loc="left", fontsize=18)
    fig.suptitle("Message passing: each branch sends its parent one number per state the parent could be in  "
                 "(orange = message M, blue = node vector L)", x=0.01, ha="left", fontsize=18)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return {f"{short[w]}->{short[PARENT[w]]}": M[w].tolist() for w in M}


C_KID = ("#c2410c", "#0f766e")                       # first / second daughter's connections and message


def fig_network(out, L, lcp, total):
    """Message passing as a network: every possible child state connects to every possible parent state. A connection
    carries K[parent state -> child state] x L_child(child state); a parent state's message from one daughter is the sum of
    that daughter's connections into it; the parent's L is the product of its daughters' messages, state by state."""
    kids = ref.children_of(PARENT)
    short = {0: "cell 1", 1: "cell 2", 2: "cell 3", 3: "cell 4", 4: "X", 5: "Y", 6: "root"}
    fig, axes = plt.subplots(1, 2, figsize=(26, 11.5))
    record = {}
    for ax, v, title in zip(axes, (4, 6), ("a  cells 1 and 2 send messages to ancestor X",
                                           "b  ancestors X and Y send messages to the root")):
        par_states = list(range(len(lcp[v]) + 1))                      # anchored parent: prefixes of its lcp
        w1, w2 = kids[v]
        blocks = []
        for w in (w1, w2):
            ch_states = [len(READS[w])] if w < 4 else list(range(len(lcp[w]) + 1))
            blocks.append((w, ch_states))
        # vertical layout: daughter 1 on top, daughter 2 below, parent states centred
        ygap = 1.25
        ys = {}
        top = 0.0
        for bi, (w, cs) in enumerate(blocks):
            for j, d in enumerate(cs):
                ys[(w, d)] = top - j * ygap
            top -= len(cs) * ygap + 1.6
        ymid = (max(ys.values()) + min(ys.values())) / 2
        span = max(ys.values()) - min(ys.values())
        pgap = max(1.8, span / (len(par_states) + 0.4))
        py = {d: ymid + (len(par_states) - 1) / 2 * pgap - i * pgap for i, d in enumerate(par_states)}
        XP, XC = 0.0, 1.0
        allc = [ref.branch_kernel(T[v], T[w], 0, lcp[w], P)[dp, d] * L[w][d] for w, cs in blocks for d in cs for dp in par_states]
        cmax = max(allc)
        rec = {}
        for bi, (w, cs) in enumerate(blocks):
            K = ref.branch_kernel(T[v], T[w], 0, lcp[w], P)
            col = C_KID[bi]
            msum = {}
            for dp in par_states:
                tot = 0.0
                for d in cs:
                    k = K[dp, d]
                    x0, y0, x1, y1 = XC - 0.02, ys[(w, d)], XP + 0.24, py[dp]
                    if k == 0:
                        ax.plot([x0, x1], [y0, y1], color="#9ca3af", lw=1.8, ls=(0, (5, 4)), zorder=2)
                        continue
                    c = k * L[w][d]
                    tot += c
                    lw = 1.0 + 7.0 * (np.log10(c) - np.log10(cmax) + 4) / 4 if c > cmax * 1e-4 else 1.0
                    ax.plot([x0, x1], [y0, y1], color=col, lw=max(lw, 1.0), alpha=0.75, solid_capstyle="round", zorder=3)
                    i_p = par_states.index(dp)                                    # stagger labels by parent state
                    fx = 0.74 - 0.32 * i_p / max(len(par_states) - 1, 1)
                    ax.text(x1 + fx * (x0 - x1), y1 + fx * (y0 - y1), f"K={k:.2g}", fontsize=11, color=col, ha="center",
                            va="center", zorder=6, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))
                msum[dp] = tot
                assert abs(tot - messages(L, lcp)[w][dp]) <= 1e-12 * max(tot, 1e-300), (w, dp)
            rec[short[w]] = {word(lcp[v][:dp]): msum[dp] for dp in par_states}
            for d in cs:                                                          # child state glyphs
                st = READS[w] if w < 4 else lcp[w][:d]
                draw_tape(ax, XC, ys[(w, d)], st, w=0.055, h=0.42)
                ax.text(XC + 0.19, ys[(w, d)], f"{short[w]} = {word(st)}\nL = {L[w][d]:.2g}", va="center", fontsize=12.5,
                        color=INK)
            if w < 4:
                ax.text(XC + 0.19, ys[(w, cs[0])] - 0.55, "(the read: every other\nstate has L = 0)", fontsize=10.5,
                        color=INK2, va="top")
            ax.text(XC, ys[(w, cs[0])] + 0.55, short[w] if w >= 4 else short[w], fontsize=14, color=col, fontweight="bold")
        for dp in par_states:                                                     # parent state glyphs + arithmetic
            st = lcp[v][:dp]
            draw_tape(ax, XP + 0.06, py[dp], st, w=0.055, h=0.42)
            m1, m2 = rec[short[w1]][word(st)], rec[short[w2]][word(st)]
            assert abs(m1 * m2 - L[v][dp]) <= 1e-12 * L[v][dp]
            ax.text(XP + 0.03, py[dp] + 0.42, f"{short[v]} = {word(st)}", fontsize=13, fontweight="bold", color=INK,
                    va="bottom")
            ax.text(XP - 0.02, py[dp] + 0.15, f"M from {short[w1]} = Σ = {m1:.2g}", fontsize=12, color=C_KID[0], ha="right",
                    va="center")
            ax.text(XP - 0.02, py[dp] - 0.25, f"M from {short[w2]} = Σ = {m2:.2g}", fontsize=12, color=C_KID[1], ha="right",
                    va="center")
            ax.text(XP - 0.02, py[dp] - 0.68, f"L = M × M = {L[v][dp]:.2g}", fontsize=12.5, color=INK, ha="right",
                    va="center", fontweight="bold")
        record[short[v]] = rec
        ax.set_xlim(-0.62, 1.48)
        ax.set_ylim(min(ys.values()) - 1.3, max(ys.values()) + 1.3)
        ax.axis("off")
        ax.set_title(title, loc="left", fontsize=18)
    axes[1].text(-0.6, min(axes[1].get_ylim()) + 0.25, f"then the stem: likelihood = Σ K(blank → d) · L_root(d) = {total:.3g}",
                 fontsize=13.5, color=INK, bbox=dict(boxstyle="round,pad=0.35", fc="#fef9c3", ec=GREY))
    fig.suptitle("Each line = chance of going from that parent state to that child state (K) × the child's L.\n"
                 "Add up one daughter's lines into a parent state → its message M;  multiply the two daughters' M → L.  "
                 "Dashed = impossible (edits are never removed).", x=0.01, ha="left", fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return record


ANCH_C, FLOAT_C = "#1d4ed8", "#6b7280"


def fig_anchor(out):
    """Anchored vs floating nodes, and the kernel for each kind of child. Scenario: cells 3 and 4 missing, so Y floats."""
    reads = [READS[0], READS[1], None, None]
    lcp = ref.anchors(PARENT, 4, reads)
    assert lcp[4] == (0, 1) and lcp[6] == (0, 1) and lcp[5] is None
    fig = plt.figure(figsize=(22, 14))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], hspace=0.38, wspace=0.28)
    ax = fig.add_subplot(gs[0, :])
    draw_tree(ax)
    for c in range(4):
        draw_tape(ax, 1.03, YPOS[c], reads[c], missing=reads[c] is None)
        ax.text(1.24, YPOS[c], NAME[c] + ("   (tape missing)" if reads[c] is None else ""), va="center", fontsize=13,
                color=INK2)
    BOXA = {6: (0.03, -1.0), 4: (0.36, 4.30)}
    for v in (4, 6):
        x0, y0 = BOXA[v]
        pre = [lcp[v][:j] for j in range(len(lcp[v]) + 1)]
        bot = y0 - 0.42 * (len(pre) - 1) - 0.22
        ax.add_patch(FancyBboxPatch((x0 - 0.01, bot), 0.25, y0 + 0.22 - bot, boxstyle="round,pad=0.02", fc="#eff6ff",
                                    ec=ANCH_C, lw=1.2, zorder=4))
        ax.plot([T[v], x0 + 0.12], [YPOS[v], bot if y0 > YPOS[v] else y0 + 0.22], color=ANCH_C, lw=1.2, ls="--", zorder=3)
        ax.text(x0, y0 + 0.3, f"{NAME[v]}: ANCHORED", fontsize=12.5, color=ANCH_C, fontweight="bold", zorder=6)
        for j, st in enumerate(pre):
            draw_tape(ax, x0 + 0.01, y0 - 0.42 * j, st, w=0.04, h=0.28)
            ax.text(x0 + 0.145, y0 - 0.42 * j, word(st), va="center", fontsize=12, zorder=6)
        ax.plot(T[v], YPOS[v], "o", ms=12, color=ANCH_C, zorder=7)
    x0, y0 = 0.46, -0.45
    ax.add_patch(FancyBboxPatch((x0 - 0.01, y0 - 0.42 * 4 - 0.22), 0.345, 0.42 * 4 + 0.44, boxstyle="round,pad=0.02",
                                fc="#f3f4f6", ec=FLOAT_C, lw=1.2, zorder=4))
    ax.plot([T[5], x0 + 0.13], [YPOS[5], y0 + 0.22], color=FLOAT_C, lw=1.2, ls="--", zorder=3)
    ax.text(x0, y0 + 0.3, "ancestor Y: FLOATING", fontsize=12.5, color=FLOAT_C, fontweight="bold", zorder=6)
    for j in range(N + 1):
        ax.add_patch(Rectangle((x0 + 0.01, y0 - 0.42 * j - 0.14), 0.12, 0.28, fc="white", ec=INK2, lw=1, zorder=5))
        for q in range(j):
            ax.add_patch(Rectangle((x0 + 0.01 + q * 0.04, y0 - 0.42 * j - 0.14), 0.04, 0.28, fc="#d1d5db", ec=INK2, lw=1,
                                   zorder=5))
            ax.text(x0 + 0.03 + q * 0.04, y0 - 0.42 * j, "?", ha="center", va="center", fontsize=11, zorder=6)
        ax.text(x0 + 0.145, y0 - 0.42 * j, f"{j} filled (any symbols)", va="center", fontsize=12, zorder=6)
    ax.text(x0 + 0.01, y0 - 0.42 * 4, "silenced", va="center", fontsize=12, color="#7c3aed", fontweight="bold", zorder=6)
    ax.plot(T[5], YPOS[5], "o", ms=12, mfc="white", mec=FLOAT_C, mew=2.5, zorder=7)
    ax.set_xlim(-0.08, 1.55)
    ax.set_ylim(-2.6, 5.3)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("time  (0 = recording starts, 1 = harvest)")
    ax.set_title("a  Anchored: a cell below was read, so the tape is a specific string (a prefix of what was read below).\n"
                 "    Floating: nothing below was read, so only its depth matters — and it may be silenced.", loc="left",
                 fontsize=16)

    res = {}
    rows = [word(lcp[6][:d]) for d in range(len(lcp[6]) + 1)]
    for col_i, (w, kind) in enumerate([(4, "anchored"), (5, "floating")]):
        a2 = fig.add_subplot(gs[1, col_i])
        K = ref.branch_kernel(T[6], T[w], 0, lcp[w], P)
        mu, G = P.Lam_T * (T[w] - T[6]), P.Gam_T * (T[w] - T[6])
        if kind == "anchored":
            cols = list(range(len(lcp[w]) + 1)) + [N + 1]                # silenced shown, as ruled out
            clab = [word(lcp[w][:d]) for d in cols[:-1]] + ["silenced"]
        else:
            cols = list(range(N + 2))
            clab = [f"{d} filled" for d in range(N + 1)] + ["silenced"]
        Ks = K[:len(rows)][:, cols]
        res[kind] = dict(expected_edits=mu, silencing_exposure=G, rows=rows, cols=clab, K=Ks.tolist())
        a2.imshow(Ks, cmap="Blues" if kind == "anchored" else "Greys", vmin=0, vmax=max(0.6, Ks.max()))
        ruled = kind == "anchored"
        for i in range(Ks.shape[0]):
            for j in range(Ks.shape[1]):
                v = Ks[i, j]
                if ruled and cols[j] == N + 1:
                    assert v == 0.0                                           # the engine leaves S out for anchored nodes
                    a2.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc="#f3f4f6", ec="white", hatch="//", lw=0))
                    a2.text(j, i, "ruled\nout", ha="center", va="center", fontsize=12, color=INK2)
                    continue
                a2.text(j, i, "—" if v == 0 else (f"{v:.2f}" if v >= 0.01 else f"{v:.3f}"), ha="center", va="center",
                        fontsize=14, color=GREY if v == 0 else ("white" if v > 0.45 else INK))
        a2.set_xticks(range(len(cols)), clab)
        a2.set_yticks(range(len(rows)), rows)
        a2.set_ylabel("root's tape (parent)")
        a2.set_xlabel(f"{'X' if w == 4 else 'Y'}'s tape at the end of the branch (child)")
        for sp in a2.spines.values():
            sp.set_visible(False)
        surv = math.exp(-G)
        cnt = float(ref.poisson.pmf(2, mu))
        if kind == "anchored":
            sym = P.xi[0][0] * P.xi[0][1]
            assert abs(surv * cnt * sym - Ks[0, 2]) < 1e-12
            note = (f"blank → AB  =  survive {surv:.2f}  ×  2 edits {cnt:.2f}  ×  symbols A,B ({P.xi[0][0]:.1f} × {P.xi[0][1]:.1f})"
                    f"  =  {Ks[0, 2]:.3f}\nsilenced is ruled out, not impossible: the raw chance on this branch is 1 − survive = {1 - surv:.3f},\n"
                    f"but cells below X were read, so X cannot have been silenced\n"
                    f"rows do NOT add to 1: the rest goes to silencing and to strings that disagree with what was read below")
            title = f"b  anchored child (root → X, {mu:.2f} expected edits): specific strings"
        else:
            assert abs(surv * cnt - Ks[0, 2]) < 1e-12 and abs((1 - surv) - Ks[0, -1]) < 1e-12
            note = (f"blank → 2 filled  =  survive {surv:.2f}  ×  2 edits {cnt:.2f}  ×  any symbols (1)  =  {Ks[0, 2]:.3f}\n"
                    f"silenced column = 1 − survive = {1 - surv:.3f};   each row adds to 1 (every outcome is allowed)")
            title = f"c  floating child (root → Y, {mu:.2f} expected edits): depths only, plus silenced"
        res[kind]["example"] = note
        a2.set_title(title, loc="left", fontsize=15)
        a2.text(0, -0.24, note, transform=a2.transAxes, fontsize=12.5, color=INK, va="top")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return res


def fig_missing(out, why_one, why_two):
    fig = plt.figure(figsize=(17, 6.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.25)
    ax = fig.add_subplot(gs[0, 0])
    rows = [word(()), "1 filled", "2 filled", "3 filled", "silenced"]
    obs = tip_vec(READS[3][:2], PI_TECH)
    mis = tip_vec(None, PI_TECH)
    y = np.arange(len(rows))[::-1]
    ax.barh(y + 0.18, obs, height=0.34, color="#2563eb", label="tape read as 'AC'")
    ax.barh(y - 0.18, mis, height=0.34, color="#9ca3af", label="tape missing")
    for yy, a, b in zip(y, obs, mis):
        if a > 0:
            ax.text(a + 0.02, yy + 0.18, f"{a:.2f}", va="center", fontsize=12)
        ax.text(b + 0.02, yy - 0.18, f"{b:.2f}", va="center", fontsize=12)
    ax.set_yticks(y, ["blank", "1 filled", "2 filled\n(e.g. AC)", "3 filled", "silenced"])
    ax.set_xlim(0, 1.25)
    ax.set_xlabel("how well each true tape state explains what was read")
    ax.legend(frameon=False, loc="upper right", fontsize=12)
    ax.set_title("A missing tape is not deleted:\nit is explained three ways", loc="left", pad=34)
    ax.text(0, 1.02, f"lost technically ({PI_TECH:.2f}, any state)  ·  captured but blank (1)  ·  silenced (1)",
            transform=ax.transAxes, fontsize=12, color=INK2, va="bottom")

    ax = fig.add_subplot(gs[0, 1])
    cats = [("technical loss", "technical", "#9ca3af"), ("never edited\n(read as missing)", "blank", "#fbbf24"),
            ("silenced", "silenced", "#7c3aed")]
    labels = ["cell 4 missing,\nits sister read", "cell 4 AND its\nsister missing"]
    left = np.zeros(2)
    for name, key, col in cats:
        vals = np.array([why_one[key], why_two[key]])
        ax.barh([1, 0], vals, left=left, color=col, height=0.55, label=name)
        for yy, v, l in zip([1, 0], vals, left):
            if v > 0.04:
                ax.text(l + v / 2, yy, f"{100 * v:.0f}%", ha="center", va="center", color="white" if key != "blank" else INK,
                        fontsize=14, fontweight="bold")
        left += vals
    ax.set_yticks([1, 0], labels)
    ax.set_xlim(0, 1)
    ax.set_xlabel("why is cell 4's tape missing?  (share of the probability)")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=12)
    ax.set_title("…and the tree weighs the explanations", loc="left")
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    L, lcp, total = prune(READS)
    eng = ref.loglik_tape(PARENT, T, 4, READS, 0, P)
    brute = math.exp(ref.loglik_tape_enumerate(PARENT, T, 4, READS, 0, P, M))
    full = math.exp(ref.loglik_tape_full(PARENT, T, 4, READS, 0, P, M))
    for name, val in [("engine", math.exp(eng)), ("brute force", brute), ("full state space", full)]:
        assert abs(val / total - 1) < 1e-10, (name, val, total)
    nz, nall = count_stories(READS)
    r1 = [READS[0], READS[1], READS[2], None]
    r2 = [READS[0], READS[1], None, None]
    for rr in (r1, r2):
        a = math.exp(ref.loglik_tape(PARENT, T, 4, rr, 0, P))
        b = math.exp(ref.loglik_tape_full(PARENT, T, 4, rr, 0, P, M))
        assert abs(a / b - 1) < 1e-10, (a, b)
    why_one, why_two = full_posterior_tip(r1, 3), full_posterior_tip(r2, 3)
    for w in (why_one, why_two):
        assert abs(w["check_sum"] - 1) < 1e-10
    kern = fig_kernel(OUT / "likelihood_1_kernel.png")
    opts = fig_stories(OUT / "likelihood_2_stories.png", lcp, nz, nall)
    fig_pruning(OUT / "likelihood_3_pruning.png", L, lcp, total, brute, nall)
    msgs = fig_messages(OUT / "likelihood_3_messages.png", L, lcp, total, brute, nall)
    net = fig_network(OUT / "likelihood_3b_network.png", L, lcp, total)
    anch = fig_anchor(OUT / "likelihood_1b_anchored_floating.png")
    fig_missing(OUT / "likelihood_4_missing.png", why_one, why_two)
    out = dict(params=dict(N=N, xi=P.xi[0].tolist(), Lam_T=P.Lam_T, Gam_T=P.Gam_T, pi=PI_TECH, times=T.tolist(),
                           reads=[word(r) for r in READS]),
               kernel=kern, ancestor_options=opts, stories_nonzero=nz, stories_full=nall,
               likelihood=dict(pruning=total, engine=math.exp(eng), brute_force=brute, full_state_space=full),
               node_vectors={NAME[v]: L[v].tolist() for v in range(7)}, messages=msgs, network_messages=net, anchored_floating=anch,
               why_missing=dict(cell4_only=why_one, cell4_and_sister=why_two))
    (ENG / "results" / "talk_likelihood.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k not in ("kernel", "node_vectors")}, indent=1))


if __name__ == "__main__":
    main()
