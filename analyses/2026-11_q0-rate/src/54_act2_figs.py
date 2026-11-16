"""Q0 copies figure set, ACT II figures (approved by Justin 2026-11-16).  Setting ties 1/2, tau 0.05, w_min 2.
Reads results/act2_toy.json, act2_detail_<arm>.json, k6_pairs_<arm>.tsv.gz, k6_<arm>.json.  Writes:
  figures/act2_fig1_toy.png            the algorithm on a hand-built clone; every number printed is the production code's (src/53 toy)
  figures/act2_fig2_gallery.png        three real nodes (case 1 copy / case 2 subclades / case 3 hard case), rank 1 of each rule
  figures/act2_fig2_candidates.png     ranks 2-3 of cases 2 and 3
  figures/act2_fig3_map.png            the (n, p) decision map, one panel per arm; GATE: conflicting pairs = src/43's conflicts_all
  results/act2_summary.json
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
TAU, WMIN = 0.05, 2
INK, MUTED, GRID, RED = "#222222", "#666666", "#dddddd", "#c0392b"
CA, CB = "#2a6fdb", "#e07b39"
PAL = ["#2a6fdb", "#e07b39", "#3a9d5d", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#7f7f7f", "#1f3b73", "#d62728",
       "#ff9896", "#98df8a", "#c5b0d5", "#c49c94", "#f7b6d2", "#9edae5", "#dbdb8d", "#aec7e8", "#ffbb78"]
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
SUMMARY = {}


def strip(ax, x, y, cols, w=0.3, h=0.3, edge="#555555", lw=0.6):
    for i, c in enumerate(cols):
        ax.add_patch(Rectangle((x + i * w, y), w * 0.92, h, facecolor=c if c else "white", edgecolor=edge, lw=lw))


# ================================================================ Fig II-1: toy
def fig1():
    T = json.load(open(os.path.join(RES, "act2_toy.json")))
    col = {"X": CA, "Y": CB, "z": "#9467bd", "p": "#3a9d5d", "q": "#bcbd22", "r": "#e377c2", "s": "#7f7f7f"}
    n1 = next(n for n in T["nodes"] if n["k"] == 1)
    nm = n1["names"]
    nX = next(n for n in T["nodes"] if n["k"] == 2 and n["parent"] == "X")
    fig = plt.figure(figsize=(17, 9.6))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 34); ax.set_ylim(0, 19.2); ax.axis("off")

    def box(x, y, w, h, title):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.25", fc="#fafafa", ec=GRID, lw=0.9))
        ax.text(x + 0.25, y + h - 0.45, title, fontsize=9.5, weight="bold", color=INK, va="top")
    # (a) molecules
    box(0.3, 9.9, 10.6, 9.0, "(a) The data: 8 cells of one clone, one tape")
    ax.text(0.6, 17.7, "each strip = one molecule (6 sites); number = its UMIs", fontsize=7.3, color=MUTED)
    cells = sorted({m["cell"] for m in T["molecules"]})
    for i, c in enumerate(cells):
        y = 16.6 - i * 0.82
        ax.text(0.7, y + 0.12, c, fontsize=8, color=INK)
        ms = [m for m in T["molecules"] if m["cell"] == c]
        for j, m in enumerate(ms):
            x0 = 1.6 + j * 4.6
            strip(ax, x0, y, [col[s] for s in m["ins"]] + [None] * (6 - len(m["ins"])), w=0.42, h=0.42)
            ax.text(x0 + 2.65, y + 0.12, f"{m['u']} UMI" + ("s" if m["u"] != 1 else ""), fontsize=7.3, color=INK)
    ax.text(0.7, 10.25, "two copies: site 1 = X or Y   ·   under X, two subclades: site 2 = p or q   ·   one stray molecule z in c8",
            fontsize=7.2, color=MUTED)
    # (b) prefix tree
    box(11.3, 9.9, 9.6, 9.0, "(b) The branches, one level per site")
    def node(x, y, lab, n, kept=True, below=False):
        r = 0.28 + 0.12 * np.sqrt(n)
        ax.add_patch(Circle((x, y), r, fc=col[lab] if kept else "white", ec=col[lab], lw=1.5, zorder=3))
        ax.text(x, y, lab, ha="center", va="center", fontsize=9, color="white" if kept else col[lab], weight="bold", zorder=4)
        txt = f"{n} cell" + ("s" if n != 1 else "")
        if below:
            ax.text(x, y - r - 0.3, txt, ha="center", va="center", fontsize=7.3, color=INK)
        else:
            ax.text(x + r + 0.12, y, txt, va="center", fontsize=7.3, color=INK)
    ax.text(16.1, 17.4, "start of the tape", ha="center", fontsize=7.5, color=MUTED)
    nn = {nm[b["lab"]]: b["n"] for b in n1["branches"]}
    for x, lab in ((13.2, "X"), (16.1, "Y"), (19.0, "z")):
        ax.plot([16.1, x], [17.2, 15.6], color=MUTED, lw=0.8)
        node(x, 15.2, lab, nn[lab])
    nn2 = {nX["names"][b["lab"]]: b["n"] for b in nX["branches"]}
    for x, lab in ((12.5, "p"), (14.4, "q")):
        ax.plot([13.2, x], [14.6, 12.9], color=MUTED, lw=0.8); node(x, 12.5, lab, nn2[lab], below=True)
    ax.plot([16.1, 16.1], [14.6, 12.9], color=MUTED, lw=0.8); node(16.1, 12.5, "r", 6, below=True)
    ax.plot([19.0, 19.0], [14.8, 12.9], color=MUTED, lw=0.8); node(19.0, 12.5, "s", 1, below=True)
    ax.text(11.6, 15.2, "site 1", fontsize=7.5, color=MUTED, rotation=90, va="center")
    ax.text(11.45, 12.5, "site 2", fontsize=7.5, color=MUTED, rotation=90, va="center")
    ax.text(16.1, 10.5, "K6 decides at each branching point which branches\ncan coexist in one clone, starting at site 1",
            ha="center", fontsize=7.4, color=INK)
    # (c) counting at site 1
    box(21.3, 9.9, 12.4, 9.0, "(c) Site 1: do X and Y behave like two copies?")
    pXY = next(p for p in n1["pairs"] if {nm[p["x"]], nm[p["y"]]} == {"X", "Y"})
    xlab = nm[pXY["x"]]
    w_YX = pXY["w_y_over_x"] if xlab == "X" else pXY["w_x_over_y"]; p_YX = pXY["p_y_over_x"] if xlab == "X" else pXY["p_x_over_y"]
    w_XY = pXY["w_x_over_y"] if xlab == "X" else pXY["w_y_over_x"]; p_XY = pXY["p_x_over_y"] if xlab == "X" else pXY["p_y_over_x"]
    nXc = pXY["n_x"] if xlab == "X" else pXY["n_y"]; nYc = pXY["n_y"] if xlab == "X" else pXY["n_x"]
    ax.text(21.6, 17.75, "In each cell holding X: is Y at least as strong? (1 = yes, ½ = tie, 0 = no)", fontsize=7.6, color=INK)
    hdr = ["cell", "UMIs on X", "UMIs on Y", "Y ≥ X?"]
    xs = [21.9, 23.6, 25.6, 27.6]
    for xx, h in zip(xs, hdr):
        ax.text(xx, 17.15, h, fontsize=7.4, color=MUTED, weight="bold")
    for i, c in enumerate(cells):
        ux = sum(m["u"] for m in T["molecules"] if m["cell"] == c and m["ins"][0] == "X")
        uy = sum(m["u"] for m in T["molecules"] if m["cell"] == c and m["ins"][0] == "Y")
        if ux == 0:
            continue
        y = 16.55 - i * 0.55
        sc = "—" if uy == 0 else ("1" if uy > ux else ("½" if uy == ux else "0"))
        for xx, v in zip(xs, [c, str(ux), str(uy) if uy else "–", sc]):
            ax.text(xx, y, v, fontsize=7.6, color=INK if sc not in ("1", "½") or xx != xs[3] else RED)
    yy = 12.45
    ax.text(21.6, yy, f"w = {w_YX:g} cells of n = {nXc}  →  p = w / n = {p_YX:.2f}", fontsize=8.2, color=INK, weight="bold")
    ax.text(21.6, yy - 0.6, f"the other direction: among Y's {nYc} cells, X at least as strong in {w_XY:g}  →  p = {p_XY:.2f}", fontsize=7.6, color=INK)
    ax.text(21.6, yy - 1.25, f"rule: conflict if w ≥ {WMIN} AND p > {TAU}  →  X–Y CONFLICT (they behave like two copies)", fontsize=7.8, color=RED, weight="bold")
    pXz = next(p for p in n1["pairs"] if {nm[p["x"]], nm[p["y"]]} == {"X", "z"})
    zx = nm[pXz["x"]] == "z"                                   # "y_over_x" = among x's cells, y at least as strong
    wz = pXz["w_y_over_x"] if zx else pXz["w_x_over_y"]; pz = pXz["p_y_over_x"] if zx else pXz["p_x_over_y"]
    ax.text(21.6, yy - 1.9, f"X vs z: z is in 1 cell and X is stronger there → w = {wz:g}, p = {pz:.2f}; but w < {WMIN} → UNTESTED", fontsize=7.6, color=MUTED)
    ax.text(21.6, yy - 2.4, "(one cell is too few to tell a copy from a stray molecule; counted as able to coexist)", fontsize=7.2, color=MUTED)
    # (d) conflict graph + kept set
    box(0.3, 0.3, 10.6, 9.2, "(d) Keep the set of branches that can coexist and covers the most cells")
    P = {"X": (2.5, 6.0), "Y": (6.8, 6.0), "z": (4.65, 3.2)}
    ax.plot(*zip(P["X"], P["Y"]), color=RED, lw=2.5); ax.text(4.65, 6.35, "conflict", ha="center", fontsize=7.5, color=RED)
    ax.plot(*zip(P["X"], P["z"]), color=MUTED, lw=1.2, ls=":"); ax.text(3.0, 4.3, "untested", fontsize=7.2, color=MUTED, ha="right")
    ax.text(6.2, 4.4, "never in the\nsame cell", fontsize=7.0, color=MUTED, ha="center")
    kept = {nm[b["lab"]]: b["kept"] for b in n1["branches"]}
    for lab, (x, y) in P.items():
        node(x, y, lab, nn[lab], kept[lab], below=True)
    ax.add_patch(Rectangle((P["Y"][0] - 0.75, P["Y"][1] - 0.75), 1.5, 1.5, fill=False, ec="none"))
    ax.plot([P["Y"][0] - 0.6, P["Y"][0] + 0.6], [P["Y"][1] - 0.6, P["Y"][1] + 0.6], color=CB, lw=1.4)
    ax.text(0.7, 2.2, "sets that can coexist, and the cells they cover:", fontsize=7.6, color=INK)
    for i, st in enumerate(T["nodes"][0]["exclusive_sets"][:4] if T["nodes"][0]["k"] == 1 else n1["exclusive_sets"][:4]):
        win = i == 0
        ax.text(0.9 + (i % 2) * 5.0, 1.55 - (i // 2) * 0.55, f"{{{', '.join(st['set'])}}}: {st['cells']} cells" + ("  ← kept" if win else ""),
                fontsize=7.6, color=CA if win else INK, weight="bold" if win else None)
    ax.text(5.6, 8.2, "Y is dropped, together with everything below it (r)", ha="center", fontsize=7.6, color=CB)
    # (e) site 2 under X
    box(11.3, 0.3, 9.6, 9.2, "(e) Repeat one site down, inside what was kept")
    node(13.6, 6.0, "p", nn2["p"]); node(18.0, 6.0, "q", nn2["q"])
    ax.text(15.8, 6.6, "never in the same cell", ha="center", fontsize=7.4, color=MUTED)
    ax.text(15.8, 4.2, "no cell holds both p and q → nothing to test\n→ both kept: two genuine subclades of copy X", ha="center", fontsize=7.8, color=INK)
    ax.text(15.8, 2.2, "the same test runs at every branching point,\nsites 1 → 6, so a copy is caught wherever it splits off", ha="center",
            fontsize=7.3, color=MUTED)
    # (f) reports
    box(21.3, 0.3, 12.4, 9.2, "(f) What each cell reports (UMI rule), before and after")
    ax.text(23.0, 8.0, "before", fontsize=7.6, color=MUTED, weight="bold"); ax.text(27.4, 8.0, "after K6", fontsize=7.6, color=MUTED, weight="bold")
    for i, r in enumerate(T["reports"]):
        y = 7.2 - i * 0.78
        ax.text(21.7, y + 0.1, r["cell"], fontsize=8, color=INK)
        b = r["before"].split("|"); a = r["after"].split("|") if r["after"] != "missing" else []
        strip(ax, 23.0, y, [col[s] for s in b] + [None] * (6 - len(b)), w=0.38, h=0.38)
        ax.annotate("", (27.2, y + 0.19), (25.6, y + 0.19), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8))
        strip(ax, 27.4, y, [col[s] for s in a] + [None] * (6 - len(a)), w=0.38, h=0.38)
        if b[0] != (a[0] if a else None):
            ax.text(30.0, y + 0.1, "was copy Y → now X", fontsize=7.3, color=RED)
    ax.text(21.7, 0.75, "every cell now reports copy X; c8 keeps z, but X beats it on UMIs", fontsize=7.3, color=INK)
    fig.text(0.5, 0.004, "Toy data. Every count, w, p, decision, coverage and report printed here is the output of the production K6 code "
             "(src/43 tree + src/45 selection) run on these molecules; ties ½, τ 0.05, w_min 2.", ha="center", fontsize=7.3, color=MUTED)
    fig.savefig(os.path.join(FIG, "act2_fig1_toy.png"), dpi=160)
    plt.close(fig)


# ================================================================ Fig II-2: gallery
def draw_graph(ax, det, label_p=True):
    br = det["branches"]; nb = len(br)
    cols = {b["lab"]: PAL[i % len(PAL)] for i, b in enumerate(br)}
    ang = np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, nb, endpoint=False)
    R0 = 1.0
    pos = {b["lab"]: (R0 * np.cos(a), R0 * np.sin(a)) for b, a in zip(br, ang)}
    nmax = max(b["n"] for b in br)
    shrink = min(1.0, 7.0 / nb)
    rad = {b["lab"]: (0.04 + 0.2 * np.sqrt(b["n"] / nmax)) * shrink for b in br}
    many = len(det["pairs"]) > 10
    for p in det["pairs"]:
        tested = (p["w_y_over_x"] >= WMIN) or (p["w_x_over_y"] >= WMIN)
        st = dict(color=RED, lw=2.2, ls="-") if p["conf"] else (dict(color="#888888", lw=1.0, ls="-") if tested else dict(color="#aaaaaa", lw=0.8, ls=":"))
        (x0, y0), (x1, y1) = pos[p["x"]], pos[p["y"]]
        ax.plot([x0, x1], [y0, y1], zorder=1, **st)
        if label_p and (p["conf"] or not many):
            ax.text((x0 + x1) / 2, (y0 + y1) / 2, f"{p['p_y_over_x']:.2f} / {p['p_x_over_y']:.2f}", fontsize=6, ha="center", va="center",
                    color=RED if p["conf"] else MUTED, bbox=dict(fc="white", ec="none", pad=0.4), zorder=3)
    for b in br:
        x, y = pos[b["lab"]]
        ax.add_patch(Circle((x, y), rad[b["lab"]], fc=cols[b["lab"]] if b["kept"] else "white", ec=cols[b["lab"]], lw=1.6, zorder=2))
        ax.text(x * 1.3, y * 1.3, f"{b['lab']}\n{b['n']}", ha="center", va="center", fontsize=6.6 if nb <= 12 else 5.6,
                color=INK if b["kept"] else MUTED)
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.6, 1.6); ax.set_aspect("equal"); ax.axis("off")
    return cols


def draw_matrix(ax, det, cols):
    br = [b["lab"] for b in det["branches"]]
    kept = {b["lab"]: b["kept"] for b in det["branches"]}
    C = det["cells"]
    order = {l: i for i, l in enumerate(br)}

    def okey(c):
        return (order.get(c["before"], 98 if c["before"] == "other" else 99), -sum(c["U"].values()))
    C = sorted(C, key=okey)
    n, m = len(C), len(br)
    Umax = max(max(c["U"].values()) for c in C)
    for i, c in enumerate(C):
        y = n - 1 - i
        for j, l in enumerate(br):
            u = c["U"].get(l, 0)
            if u > 0:
                a = 0.25 + 0.75 * np.log1p(u) / np.log1p(Umax)
                ax.add_patch(Rectangle((j, y), 0.92, 0.9, color=cols[l], alpha=a, lw=0))
        for jj, key in ((m + 0.6, "before"), (m + 1.8, "after")):
            v = c[key]
            if v in cols:
                ax.add_patch(Rectangle((jj, y), 0.92, 0.9, color=cols[v], lw=0))
            elif v == "missing":
                ax.add_patch(Rectangle((jj, y), 0.92, 0.9, fc="white", ec="#999999", lw=0.5))
                ax.plot([jj + 0.15, jj + 0.77], [y + 0.15, y + 0.75], color="#999999", lw=0.6)
            else:
                ax.add_patch(Rectangle((jj, y), 0.92, 0.9, color="#cccccc", lw=0))
    for j, l in enumerate(br):
        ax.text(j + 0.46, n + 0.4, l, ha="center", fontsize=6.5, color=cols[l] if kept[l] else MUTED, weight="bold")
        if not kept[l]:
            ax.text(j + 0.46, n + 1.3, "×", ha="center", fontsize=7, color=RED)
    ax.text(m + 1.06, n + 0.4, "before", ha="center", fontsize=6.3, color=INK, rotation=45)
    ax.text(m + 2.26, n + 0.4, "after", ha="center", fontsize=6.3, color=INK, rotation=45)
    ax.set_xlim(-0.3, m + 3.0); ax.set_ylim(-0.5, n + 2.2); ax.axis("off")


CASE_T = {1: "a copy: the clone × tape from Fig I-3 (site 1)", 2: "genuine subclades: no conflict, all kept", 3: "a hard case: many small branches (Initial, site 1)"}


def gallery_row(axG, axM, det, title):
    cols = draw_graph(axG, det)
    draw_matrix(axM, det, cols)
    nconf = sum(p["conf"] for p in det["pairs"]); nd = sum(not b["kept"] for b in det["branches"])
    axG.set_title(f"{title}\n{det['arm']}, site {det['k']}, {det['node_cells']} cells, {len(det['branches'])} branches; "
                  f"{nconf} conflict{'s' if nconf != 1 else ''}, {nd} dropped", fontsize=8, loc="left")
    axM.set_title("cells (rows) × branches (columns): shade = UMIs;  reported branch before / after K6", fontsize=7.5, loc="left")


def load_details():
    D = []
    for a in ARMS:
        f = os.path.join(RES, f"act2_detail_{a}.json")
        if os.path.exists(f):
            D += json.load(open(f))
    return D


def fig2():
    D = load_details()
    c1 = [d for d in D if d["case"] == 1]
    c2 = sorted([d for d in D if d["case"] == 2], key=lambda d: (-d["nge5"], d["nchild"], -d["node_cells"]))
    c3 = sorted([d for d in D if d["case"] == 3], key=lambda d: d["rank"])
    rows = [(1, c1[0] if c1 else None), (2, c2[0] if c2 else None), (3, c3[0] if c3 else None)]
    fig, axes = plt.subplots(3, 2, figsize=(14, 16), gridspec_kw={"width_ratios": [1, 1.5]})
    for (case, det), (axG, axM) in zip(rows, axes):
        if det is None:
            axG.axis("off"); axM.axis("off"); continue
        gallery_row(axG, axM, det, f"({case}) {CASE_T[case]}")
    h = [plt.Line2D([], [], color=RED, lw=2.2, label="conflict (w ≥ 2 and p > 0.05 in either direction)"),
         plt.Line2D([], [], color="#888888", lw=1.0, label="tested, can coexist (w ≥ 2, p ≤ 0.05)"),
         plt.Line2D([], [], color="#aaaaaa", lw=0.8, ls=":", label="untested (w < 2): counted as able to coexist"),
         plt.Line2D([], [], marker="o", ls="", mfc="#555555", mec="#555555", label="kept branch"),
         plt.Line2D([], [], marker="o", ls="", mfc="white", mec="#555555", label="dropped branch")]
    fig.legend(handles=h, loc="upper center", ncol=3, fontsize=7.5, frameon=False)
    fig.text(0.5, 0.004, "Circles = branches (the insert at this site), area ∝ cells holding it, label = branch and cells; numbers on a line = p in each "
             "direction (share of one branch's cells where the other is at least as strong).\nMatrix: before / after = the branch each cell reports; grey = "
             "a history that does not pass through this node; crossed box = no report after filtering.", ha="center", fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.01, 1, 0.97))
    fig.savefig(os.path.join(FIG, "act2_fig2_gallery.png"), dpi=150)
    plt.close(fig)
    # candidate sheet: ranks 2-3 of cases 2 and 3
    alt = [(2, d) for d in c2[1:3]] + [(3, d) for d in c3[1:3]]
    if alt:
        fig, axes = plt.subplots(len(alt), 2, figsize=(14, 5 * len(alt)), gridspec_kw={"width_ratios": [1, 1.5]}, squeeze=False)
        for (case, det), (axG, axM) in zip(alt, axes):
            gallery_row(axG, axM, det, f"case {case} alternative")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "act2_fig2_candidates.png"), dpi=120)
        plt.close(fig)
    SUMMARY["gallery"] = [{"case": c, "arm": d["arm"], "k": d["k"], "cells": d["node_cells"], "branches": len(d["branches"]),
                           "conflicts": sum(p["conf"] for p in d["pairs"]), "dropped": sum(not b["kept"] for b in d["branches"])}
                          for c, d in rows if d]
    return [d for _, d in rows if d]


# ================================================================ Fig II-3: decision map
def fig3(gal):
    fig, axes = plt.subplots(1, len(ARMS), figsize=(4.0 * len(ARMS), 4.3), sharey=True)
    gate = {}
    for ax, a in zip(axes, ARMS):
        P = pd.read_csv(os.path.join(RES, f"k6_pairs_{a}.tsv.gz"), sep="\t", usecols=["gx", "gy", "t", "n_x", "n_y"])
        n = np.r_[P["n_x"].to_numpy(), P["n_y"].to_numpy()].astype(float)
        w = np.r_[(P["gy"] + 0.5 * P["t"]).to_numpy(), (P["gx"] + 0.5 * P["t"]).to_numpy()]
        p = w / n
        conf_dir = (w >= WMIN) & (p > TAU)
        npair = len(P)
        pair_conf = conf_dir[:npair] | conf_dir[npair:]
        ref = next(r for r in json.load(open(os.path.join(RES, f"k6_{a}.json")))["settings"]
                   if r["tie"] == "half" and abs(r["tau"] - TAU) < 1e-9 and r["w_min"] == WMIN)["conflicts_all"]
        gate[a] = {"pairs": int(npair), "conflicting_pairs": int(pair_conf.sum()), "src43_conflicts_all": int(ref), "PASS": int(pair_conf.sum()) == int(ref)}
        unt = w < WMIN; exc = (~unt) & (p <= TAU); con = conf_dir
        hb = ax.hexbin(np.log10(n), p, gridsize=36, extent=(0, 4.2, 0, 1), bins="log", cmap="Greys", mincnt=1, linewidths=0)
        xs = np.linspace(0, 4.2, 300)
        ax.plot(xs, np.minimum(WMIN / 10 ** xs, 1), color=CA, lw=1.4)
        ax.axhline(TAU, color=CB, lw=1.4)
        ax.fill_between(xs, np.maximum(TAU, np.minimum(WMIN / 10 ** xs, 1)), 1, color=RED, alpha=0.06, lw=0)
        tot = len(n)
        ax.text(3.3, 0.92, f"conflict\n{100 * con.mean():.1f}% of directions", fontsize=7.2, color=RED, ha="center", va="top", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))
        ax.text(3.5, 0.075, f"can coexist {100 * exc.mean():.1f}%", fontsize=7, color=CB, ha="center", va="bottom", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))
        ax.text(0.55, 0.72, f"untested (w < 2)\n{100 * unt.mean():.1f}%", fontsize=7, color=CA, ha="left", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))
        ax.set_title(f"{a}  ({npair:,} pairs = {tot:,} directions)", fontsize=8.5)
        ax.set_xlabel("n = cells holding the branch being tested [log scale]")
        ax.set_xticks([0, 1, 2, 3, 4]); ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
        tags = []
        for d in gal:
            if d["arm"] != a or not d["pairs"]:
                continue
            tags.append(str(d["case"]))
            for pr in d["pairs"]:
                for nn, pp in ((pr["n_x"], pr["p_y_over_x"]), (pr["n_y"], pr["p_x_over_y"])):
                    ax.scatter(np.log10(nn), pp, s=34, marker="*" if pr["conf"] else "o", color=RED if pr["conf"] else "#3a9d5d",
                               edgecolor="white", lw=0.4, zorder=5)
        if tags:
            ax.text(0.98, 0.5, f"★ / ● = pairs of gallery case {', '.join(tags)}\n(★ conflict, ● not)", transform=ax.transAxes, fontsize=6.3,
                    color=INK, va="center", ha="right", bbox=dict(fc="white", ec="#cccccc", pad=2))
    axes[0].set_ylabel("p = share of those cells where the OTHER branch\nis at least as strong (ties ½)")
    h = [plt.Line2D([], [], color=CA, lw=1.4, label="w = 2 cells (p = 2/n): below = untested"),
         plt.Line2D([], [], color=CB, lw=1.4, label="τ = 0.05: below = can coexist"),
         plt.Rectangle((0, 0), 1, 1, color=RED, alpha=0.15, label="conflict region (copy-like)")]
    fig.legend(handles=h, loc="upper center", ncol=3, fontsize=7.5, frameon=False)
    fig.text(0.5, 0.005, "Each pair of sibling branches that share ≥ 1 cell is tested in both directions; the pair is a conflict if EITHER "
             "direction lands in the red region. Shading = number of directions (log).", ha="center", fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 0.92))
    fig.savefig(os.path.join(FIG, "act2_fig3_map.png"), dpi=160)
    plt.close(fig)
    SUMMARY["map_gate"] = gate
    if not all(g["PASS"] for g in gate.values()):
        raise SystemExit(f"GATE FAILED: {gate}")


if __name__ == "__main__":
    fig1()
    gal = fig2()
    fig3(gal)
    json.dump(SUMMARY, open(os.path.join(RES, "act2_summary.json"), "w"), indent=1)
    print(json.dumps(SUMMARY, indent=1))
