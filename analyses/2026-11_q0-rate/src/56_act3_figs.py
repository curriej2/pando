"""Q0 copies figure set, ACT III figures (approved by Justin 2026-11-16).  Setting ties 1/2, tau 0.05, w_min 2.
Reads results/act3_detail_<arm>.json + act3_gate_<arm>.json (src/55), k6s_units_<arm>.tsv.gz (coverage, guard), k4_pairs_<arm>.tsv.gz (real copies).
Writes:
  figures/act3_fig1_testC.png        Copy Test: cartoon, one real transplant, realism vs real K4 copies, coverage of co-detection
  figures/act3_fig2_testG.png        Contamination Test: cartoon, relatedness guard, two real pooled units (mouse: no false conflict; Subclone: false conflict)
  figures/act3_fig3_scoring.png      the III-1b and III-2c row-1 units scored cell by cell (correct / flipped / missing), tallies = table (gate in src/55)
  figures/act3_fig_candidates.png    ranks 2-3 of the C and G1 rules
  results/act3_summary.json
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle, FancyArrowPatch
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
TAU, WMIN = 0.05, 2
INK, MUTED, GRID, RED = "#222222", "#666666", "#dddddd", "#c0392b"
CH, CD = "#2a6fdb", "#e07b39"          # host copy / planted (donor) copy
GA, GB = "#3a9d5d", "#9467bd"          # clone A / clone B
MIX = "#999999"
REALC = "#555555"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
RNG = np.random.default_rng(16112026)
SUMMARY = {"setting": ["half", TAU, WMIN]}


def strip(ax, x, y, cols, w=0.3, h=0.3, edge="#555555", lw=0.6):
    for i, c in enumerate(cols):
        ax.add_patch(Rectangle((x + i * w, y), w * 0.92, h, facecolor=c if c else "white", edgecolor=edge, lw=lw))


def box(ax, x, y, w, h, title):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.25", fc="#fafafa", ec=GRID, lw=0.9))
    ax.text(x + 0.25, y + h - 0.35, title, fontsize=9.5, weight="bold", color=INK, va="top")


def load():
    D, gates = {}, {}
    for a in ARMS:
        f = os.path.join(RES, f"act3_detail_{a}.json")
        if os.path.exists(f):
            D[a] = json.load(open(f))
            gates[a] = json.load(open(os.path.join(RES, f"act3_gate_{a}.json")))
    return D, gates


def pick(D, kind, key):
    ex = [e for a in D for e in D[a]["examples"] if e["kind"] == kind]
    return sorted(ex, key=key)


def bcol(b, kind):
    """Branch colour by true source (C) or true clone (G): >= 80% of its molecules from one side."""
    s = b["share1"]
    one, zero = (CD, CH) if kind == "C" else (GB, GA)
    if s is None or np.isnan(s):
        return MIX
    return one if s >= 0.8 else (zero if s <= 0.2 else MIX)


def rep_col(det, c, which):
    """Colour of a cell's report.  Copy Test: true source of the reported molecule.  Contamination Test: the clone that owns the
    REPORTED BRANCH at the node (majority of its molecules; Justin 2026-11-16 -- colouring by 'passes through the clone's dominant
    symbol' painted a clone's own second branch grey).  Reports that do not pass through the node: grey."""
    if K(det) == "C":
        return src_col(c["own0" if which == 0 else "own1"], "C")
    lab = c["before" if which == 0 else "after"]
    sh = {b["lab"]: b["share1"] for b in det["branches"]}.get(lab)
    if sh is None or (isinstance(sh, float) and np.isnan(sh)):
        return None
    return GB if sh >= 0.5 else GA


def src_col(o, kind):
    if o < 0:
        return None
    return (CH, CD)[o] if kind == "C" else (GA, GB)[o]


# ------------------------------------------------------------------ shared drawing: branch graph + cell matrix
def K(det):
    return "C" if det["kind"] in ("C", "C0") else "G"


def draw_graph(ax, det):
    br = det["branches"]; nb = len(br); kind = K(det)
    cols = {b["lab"]: bcol(b, kind) for b in br}
    ang = np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, nb, endpoint=False)
    pos = {b["lab"]: (np.cos(a), np.sin(a)) for b, a in zip(br, ang)}
    nmax = max(b["n"] for b in br)
    shrink = min(1.0, 7.0 / nb)
    rad = {b["lab"]: (0.05 + 0.2 * np.sqrt(b["n"] / nmax)) * shrink for b in br}
    many = len(det["pairs"]) > 4
    for p in det["pairs"]:
        tested = (p["w_y_over_x"] >= WMIN) or (p["w_x_over_y"] >= WMIN)
        st = dict(color=RED, lw=2.2, ls="-") if p["conf"] else (dict(color="#888888", lw=1.0, ls="-") if tested else dict(color="#aaaaaa", lw=0.8, ls=":"))
        (x0, y0), (x1, y1) = pos[p["x"]], pos[p["y"]]
        ax.plot([x0, x1], [y0, y1], zorder=1, **st)
        key = {p["x"], p["y"]} == {det["sym1"], det["sym2"]}
        if key or not many:
            ax.text((x0 + x1) / 2, (y0 + y1) / 2, f"{p['p_y_over_x']:.2f} / {p['p_x_over_y']:.2f}", fontsize=6, ha="center", va="center",
                    color=RED if p["conf"] else MUTED, bbox=dict(fc="white", ec="none", pad=0.4), zorder=3)
    for b in br:
        x, y = pos[b["lab"]]
        dom = b["lab"] in (det["sym1"], det["sym2"])
        ax.add_patch(Circle((x, y), rad[b["lab"]], fc=cols[b["lab"]] if b["kept"] else "white", ec=cols[b["lab"]], lw=2.4 if dom else 1.4, zorder=2))
        ax.text(x * 1.32, y * 1.32, f"{b['lab']}{'*' if dom else ''}\n{b['n']}", ha="center", va="center", fontsize=6.6 if nb <= 12 else 5.6,
                color=INK if b["kept"] else MUTED)
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.6, 1.6); ax.set_aspect("equal"); ax.axis("off")
    return cols


def order_cells(det, cap=None):
    br = [b["lab"] for b in det["branches"]]
    od = {l: i for i, l in enumerate(br)}
    C = det["cells"]
    if cap and len(C) > cap:
        inter = [c for c in C if c["status0"] != "correct" or c["status1"] != "correct" or len(c["U"]) >= 2]
        rest = [c for c in C if c not in inter]
        keep = list(inter)
        for t in sorted({c["truth"] for c in rest}):
            pool = [c for c in rest if c["truth"] == t]
            ix = RNG.choice(len(pool), min(30, len(pool)), replace=False) if pool else []
            keep += [pool[i] for i in sorted(ix)]
        C = keep
    def okey(c):
        return (c["truth"], od.get(c["before"], 98 if c["before"] == "elsewhere" else 99), -sum(c["U"].values()))
    return sorted(C, key=okey), len(det["cells"])


def rep_box(ax, x, y, col, missing):
    if missing:
        ax.add_patch(Rectangle((x, y), 0.92, 0.9, fc="white", ec="#999999", lw=0.5))
        ax.plot([x + 0.15, x + 0.77], [y + 0.15, y + 0.75], color="#999999", lw=0.6)
    elif col:
        ax.add_patch(Rectangle((x, y), 0.92, 0.9, color=col, lw=0))
    else:
        ax.add_patch(Rectangle((x, y), 0.92, 0.9, color="#cccccc", lw=0))


def draw_matrix(ax, det, cols, cap=None):
    kind = K(det)
    br = [b["lab"] for b in det["branches"]]
    kept = {b["lab"]: b["kept"] for b in det["branches"]}
    C, ntot = order_cells(det, cap)
    n, m = len(C), len(br)
    Umax = max([max(c["U"].values()) for c in C if c["U"]] + [1])
    for i, c in enumerate(C):
        y = n - 1 - i
        if kind == "G":
            ax.add_patch(Rectangle((-0.9, y), 0.6, 0.9, color=(GA, GB)[c["truth"]], lw=0))
        for j, l in enumerate(br):
            u = c["U"].get(l, 0)
            if u > 0:
                a = 0.25 + 0.75 * np.log1p(u) / np.log1p(Umax)
                ax.add_patch(Rectangle((j, y), 0.92, 0.9, color=cols[l], alpha=a, lw=0))
        rep_box(ax, m + 0.6, y, rep_col(det, c, 0), False)
        rep_box(ax, m + 1.8, y, rep_col(det, c, 1), c["status1"] == "missing")
    for j, l in enumerate(br):
        ax.text(j + 0.46, n + 0.4, l, ha="center", fontsize=6.3 if m <= 20 else 4.8, color=cols[l] if kept[l] else MUTED, weight="bold")
        if not kept[l]:
            ax.text(j + 0.46, n + 1.3, "×", ha="center", fontsize=7, color=RED)
    ax.text(m + 1.06, n + 0.4, "before", ha="center", fontsize=6.3, color=INK, rotation=45)
    ax.text(m + 2.26, n + 0.4, "after", ha="center", fontsize=6.3, color=INK, rotation=45)
    if kind == "G":
        ax.text(-0.6, n + 0.4, "clone", ha="center", fontsize=6, color=INK, rotation=45)
    ax.set_xlim(-1.2 if kind == "G" else -0.3, m + 3.0); ax.set_ylim(-0.5, n + 2.2); ax.axis("off")
    return n, ntot


def desc_C(e):
    s = e["score"]; us = e["unit_stats"]
    kept = "host copy kept" if s["k1"] and not s["k2"] else ("planted copy kept" if s["k2"] and not s["k1"] else "both / neither kept")
    return (f"{e['arm']}: {len(e['cells'])} cells, host on {int(us['host_n'])}; co-detection {us['codet']:.2f}, planted UMI share {us['umi_share']:.2f}, "
            f"flip rate r {us['flip_r']:.2f}\nfirst differing site {e['L']}: dominant branches {e['sym1']}* (host) and {e['sym2']}* (planted); "
            f"{'conflict called' if s['conf'] else 'no conflict'} -> {kept}")


def desc_G(e):
    s = e["score"]; us = e["unit_stats"]
    return (f"{e['arm']}: clone A {int(us['nA'])} cells + clone B {int(us['nB'])} cells (shared captures); site-1 agreement {us['agree']:.2f}\n"
            f"first differing site {e['L']}: A's symbol {e['sym1']}*, B's symbol {e['sym2']}*; "
            f"{'FALSE CONFLICT called' if s['conf'] else 'no conflict (correct)'}; kept: A's {'yes' if s['k1'] else 'no'}, B's {'yes' if s['k2'] else 'no'}\n"
            f"left strip = the cell's true clone; report before / after coloured by the clone that owns the reported branch")


# ================================================================ Fig III-1: Test C
def fig1(D):
    exC = pick(D, "C0", lambda e: (e["info"]["dist_r"], e["arm"]))      # no flips left after K6 (Justin 2026-11-16)
    exLeak = pick(D, "C", lambda e: (e["info"]["dist_r"], e["arm"]))     # the original rule's pick (flips left: the minor-branch leak)
    eC = exC[0]
    fig = plt.figure(figsize=(17, 12.2))
    ax = fig.add_axes([0, 0.5, 0.46, 0.5]); ax.set_xlim(0, 16); ax.set_ylim(0, 12); ax.axis("off")
    box(ax, 0.2, 0.3, 15.6, 11.4, "(a) Copy Test: plant a copy whose identity we know")
    ax.text(0.5, 10.7, "clone C, 5 of its cells.  Each cell carries many tapes; two of them are shown.", fontsize=7.5, color=MUTED)
    hostc = [CH, "#5b8fe6", "#8fb2ee"]; donc = [CD, "#eb9a63", "#f2bb92"]
    rows = [(3, 2), (3, 2), (4, 0), (2, 3), (0, 3)]          # (host sites, donor sites) per cell; 0 = not captured
    ax.text(1.9, 9.9, "tape z (host)", fontsize=8, color=CH, weight="bold")
    ax.text(5.0, 9.9, "tape z' (another integration)", fontsize=8, color=CD, weight="bold")
    ax.text(11.0, 9.9, "tape z after the transplant", fontsize=8, color=INK, weight="bold")
    for i, (h, d) in enumerate(rows):
        y = 9.0 - i * 0.85
        ax.text(0.6, y + 0.05, f"cell {i + 1}", fontsize=7.5)
        if h:
            strip(ax, 1.9, y, [hostc[k % 3] for k in range(h)] + [None] * (6 - h), w=0.42, h=0.42)
        else:
            ax.text(1.9, y + 0.07, "not captured", fontsize=6.5, color=MUTED)
        if d:
            strip(ax, 5.0, y, [donc[k % 3] for k in range(d)] + [None] * (6 - d), w=0.42, h=0.42)
        else:
            ax.text(5.0, y + 0.07, "not captured", fontsize=6.5, color=MUTED)
        x0 = 11.0
        if h:
            strip(ax, x0, y, [hostc[k % 3] for k in range(h)] + [None] * (6 - h), w=0.32, h=0.42); x0 += 2.2
        if d:
            strip(ax, x0, y, [donc[k % 3] for k in range(d)] + [None] * (6 - d), w=0.32, h=0.42)
    ax.add_patch(FancyArrowPatch((8.0, 7.3), (10.6, 7.3), arrowstyle="-|>", mutation_scale=14, color=INK, lw=1.2))
    ax.text(9.3, 7.65, "relabel z' as z\n(fresh molecule ids)", ha="center", fontsize=7.2)
    ax.text(0.6, 4.2, "Now tape z holds two sources in the same cells, and we know which molecule came from which.\n"
            "K6 is run unchanged; the right answer is to keep ONE source at the site where they first differ.", fontsize=7.6, color=INK)
    ax.text(0.6, 2.75, "Real:  each source's own pre-founder prefix, subclade splits, UMI counts and per-cell capture\n"
            "          (the planted copy is a genuine heritable record of the same cells).", fontsize=7.3, color="#2e7d32")
    ax.text(0.6, 1.4, "Not real:  z' has its own TargetBC and promoter context, so its expression is not co-regulated\n"
            "          with z the way a true second copy under one TargetBC would be  ->  checked in panel (c).", fontsize=7.3, color=RED)
    # (b) the real transplant
    axG = fig.add_axes([0.47, 0.57, 0.18, 0.32]); axM = fig.add_axes([0.66, 0.53, 0.33, 0.37])
    cols = draw_graph(axG, eC)
    n, ntot = draw_matrix(axM, eC, cols)
    fig.text(0.47, 0.975, "(b) One real planted copy, run through K6", fontsize=9.5, weight="bold", va="top")
    fig.text(0.47, 0.955, desc_C(eC), fontsize=7.2, va="top", color=INK)
    axG.text(0, -1.75, "branches at the first differing site; colour = true source\n(blue host, orange planted; filled = kept, hollow = dropped;\n"
             "line labels = p each way; red = conflict)", ha="center", va="top", fontsize=6.5, color=MUTED)
    axM.set_title("cells × branches (shade = UMIs); report before / after K6 coloured by its true source", fontsize=7.2, loc="left")
    # (c) realism
    axU = fig.add_axes([0.05, 0.08, 0.25, 0.33]); axR = fig.add_axes([0.36, 0.08, 0.25, 0.33])
    fig.text(0.03, 0.47, "(c) Do planted copies look like real ones?  Real copies = K4 high band; planted = transplants of the same shape "
             "(host ≥ 20 cells, both sources in ≥ half its cells)", fontsize=9.5, weight="bold")
    real_sum = {}
    for i, a in enumerate(ARMS):
        if a not in D:
            continue
        k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{a}.tsv.gz"), sep="\t"); k4 = k4[k4["band"] == "high"]
        pl = pd.DataFrame(D[a]["realism"])
        real_sum[a] = {"K4_pairs": int(len(k4)), "planted_n": int(len(pl)),
                       "K4_phi_hat_median": float(k4["phi_hat"].median()) if len(k4) else None, "K4_r_median": float(k4["r"].median()) if len(k4) else None,
                       "planted_minor_share_median": float(pl["minor_share"].median()), "planted_donor_share_median": float(pl["donor_share"].median()),
                       "planted_r_median": float(pl["flip_r"].median()),
                       "recorded_donor_share_median": D[a]["realism_recorded_median_donor_share"], "recorded_r_median": D[a]["realism_recorded_median_flip_r"]}
        for axx, kv, pv in ((axU, k4["phi_hat"], pl["minor_share"]), (axR, k4["r"], pl["flip_r"])):
            for off, v, c in ((-0.18, kv.dropna(), REALC), (0.18, pv.dropna(), CD)):
                if len(v):
                    bp = axx.boxplot([v], positions=[i + off], widths=0.3, patch_artist=True, showfliers=False, manage_ticks=False)
                    for p in bp["boxes"]:
                        p.set(facecolor=c, alpha=0.35, edgecolor=c)
                    for k_ in ("whiskers", "caps", "medians"):
                        for l_ in bp[k_]:
                            l_.set(color=c, lw=1.2 if k_ == "medians" else 0.8)
                    axx.scatter(i + off + RNG.uniform(-0.09, 0.09, len(v)), v, s=4 if len(v) > 60 else 8, color=c, alpha=0.5, lw=0, zorder=3)
            axx.text(i, -0.1, f"{len(kv)} | {len(pv)}", ha="center", fontsize=6.3, color=MUTED, transform=axx.get_xaxis_transform())
    SUMMARY["realism"] = real_sum
    for axx, lo, hi, yl in ((axU, 0.3, 0.7, "UMI share of the copy seen in FEWER cells\n(over cells holding both copies)"),
                            (axR, 0.25, 0.55, "flip rate r = share of cells reporting\nthe copy seen in fewer cells")):
        axx.axhspan(lo, hi, color="#e8f5e9", zorder=0)
        axx.text(4.45, hi + 0.01, f"realism window {lo}-{hi}\n(K6-S abandon rule)", fontsize=6.3, color="#2e7d32", ha="right", va="bottom")
        axx.set_xticks(range(len(ARMS))); axx.set_xticklabels(ARMS); axx.set_ylim(0, 1); axx.set_ylabel(yl)
        axx.spines[["top", "right"]].set_visible(False)
    axU.text(-0.45, 0.97, "grey = real copies (K4)   orange = planted copies;  n under each pair: real | planted", fontsize=6.6, color=INK, va="top")
    axR.text(-0.45, 0.97, "0 = no flipping; 0.5 = coin flip", fontsize=6.6, color=INK, va="top")
    # (d) coverage
    axC = fig.add_axes([0.69, 0.08, 0.29, 0.33])
    fig.text(0.67, 0.43, "(d) The test also covers weak copies", fontsize=9.5, weight="bold")
    cov = {}
    for i, a in enumerate(ARMS):
        u = pd.read_csv(os.path.join(RES, f"k6s_units_{a}.tsv.gz"), sep="\t", usecols=["test", "scored", "codet"])
        c = u[(u["test"] == "C") & u["scored"].astype(str).eq("True")]["codet"].dropna()
        k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{a}.tsv.gz"), sep="\t"); k4 = k4[k4["band"] == "high"]
        kr = (k4["both_cells"] / k4["cells"]).dropna()
        for off, v, col in ((-0.18, kr, REALC), (0.18, c, CD)):
            if len(v):
                bp = axC.boxplot([v], positions=[i + off], widths=0.3, patch_artist=True, showfliers=False, manage_ticks=False)
                for p in bp["boxes"]:
                    p.set(facecolor=col, alpha=0.35, edgecolor=col)
                for k_ in ("whiskers", "caps", "medians"):
                    for l_ in bp[k_]:
                        l_.set(color=col, lw=1.2 if k_ == "medians" else 0.8)
        axC.text(i, -0.1, f"{len(kr)} | {len(c)}", ha="center", fontsize=6.3, color=MUTED, transform=axC.get_xaxis_transform())
        cov[a] = {"planted_all_codet_q10_q50_q90": c.quantile([.1, .5, .9]).round(3).tolist(),
                  "K4_both_over_cells_q10_q50_q90": kr.quantile([.1, .5, .9]).round(3).tolist() if len(kr) else None, "planted_n": int(len(c))}
    SUMMARY["coverage"] = cov
    axC.set_xticks(range(len(ARMS))); axC.set_xticklabels(ARMS); axC.set_ylim(0, 1)
    axC.set_ylabel("co-detection = cells holding both copies /\ncells holding either (real K4: / all cells of the clone × tape)")
    axC.spines[["top", "right"]].set_visible(False)
    axC.text(-0.45, 0.97, "grey = real K4 copies   orange = ALL planted copies (every size and recovery)", fontsize=6.6, va="top")
    fig.savefig(os.path.join(FIG, "act3_fig1_testC.png"), dpi=170)
    plt.close(fig)
    SUMMARY["fig1_example"] = {"arm": eC["arm"], "cells": len(eC["cells"]), "score": eC["score"], "unit_stats": eC["unit_stats"], "L": eC["L"]}
    return eC, exC, exLeak


# ================================================================ Fig III-2: Test G
def fig2(D):
    exG1 = pick(D, "G1", lambda e: (-e["info"]["cross_cells"], e["info"]["cells"], e["arm"]))
    exG2 = pick(D, "G2", lambda e: (e["info"]["cells"], e["arm"]))
    fig = plt.figure(figsize=(17, 14))
    ax = fig.add_axes([0, 0.64, 0.55, 0.36]); ax.set_xlim(0, 20); ax.set_ylim(0, 10); ax.axis("off")
    box(ax, 0.2, 0.2, 19.6, 9.6, "(a) Contamination Test: two unrelated clones, merged, with the contamination they really exchanged")
    ax.text(0.6, 8.75, "one capture (droplet library): clone A and clone B were sequenced together, so stray molecules and doublet remnants move between them",
            fontsize=7.3, color=MUTED)
    for i in range(4):
        y = 7.6 - i * 0.8
        ax.add_patch(Rectangle((0.7, y), 0.45, 0.45, color=GA)); ax.text(1.3, y + 0.08, f"A cell {i + 1}", fontsize=7)
        strip(ax, 2.7, y, [GA, GA, "#7cc296"] + [None] * 3, w=0.32, h=0.42)
        if i == 1:
            strip(ax, 4.9, y, [GB] + [None] * 5, w=0.32, h=0.42); ax.text(6.95, y + 0.08, "stray B molecule (1 UMI)", fontsize=6.5, color=GB)
        ax.add_patch(Rectangle((9.5, y), 0.45, 0.45, color=GB)); ax.text(10.1, y + 0.08, f"B cell {i + 1}", fontsize=7)
        if i == 3:
            ax.text(11.5, y + 0.08, "own molecule not captured", fontsize=6.5, color=MUTED)
            strip(ax, 14.6, y, [GA] + [None] * 5, w=0.32, h=0.42); ax.text(16.6, y + 0.08, "stray A molecule", fontsize=6.5, color=GA)
        else:
            strip(ax, 11.5, y, [GB, "#b99ad6", GB] + [None] * 3, w=0.32, h=0.42)
    ax.text(0.6, 4.1, "1. Each clone's symbol at the node = its DOMINANT history, fixed from its own cells BEFORE pooling (no purity requirement after).\n"
            "2. Relatedness guard: keep only pairs whose site-1 inserts agree on ≤ 10% of commonly captured tapes (chance ≈ q = 0.017) -> panel (b).\n"
            "3. Pool both clones' cells on one tape and run K6 unchanged. Truth: two genuine lineages, so the right answer is to keep BOTH symbols.",
            fontsize=7.4, va="top")
    ax.text(0.6, 1.75, "False conflict = K6 calls A's and B's symbols a conflict (it would delete a genuine lineage's branch).\n"
            "Contamination flip = a cell reporting the OTHER clone's symbol (B cell 4 above: its stray A molecule is all it has on this tape).",
            fontsize=7.4, va="top", color=RED)
    # (b) guard
    axB = fig.add_axes([0.62, 0.69, 0.35, 0.26])
    fig.text(0.6, 0.98, "(b) The relatedness guard (pairs kept for the Contamination Test)", fontsize=9.5, weight="bold", va="top")
    acols = {"Initial": "#1f3b73", "Subclone": "#d62728", "Mouse1": "#3a9d5d", "Mouse2": "#9467bd", "Mouse3": "#e07b39"}
    bins = np.linspace(0, 0.11, 23)
    gd = {}
    for a in ARMS:
        u = pd.read_csv(os.path.join(RES, f"k6s_units_{a}.tsv.gz"), sep="\t", usecols=["test", "A", "B", "agree"], low_memory=False)
        g = u[u["test"] == "G"].groupby(["A", "B"])["agree"].median()
        axB.hist(g, bins=bins, histtype="step", lw=1.6, color=acols[a], label=f"{a} ({len(g)} pairs)", density=True)
        gd[a] = {"pairs": int(len(g)), "agree_median": float(g.median()), "agree_max": float(g.max())}
    SUMMARY["guard"] = gd
    axB.axvline(0.017, color=INK, ls="--", lw=1); axB.text(0.018, axB.get_ylim()[1] * 0.92, "chance ≈ q = 0.017", fontsize=6.8)
    axB.axvline(0.10, color=RED, lw=1.2); axB.text(0.099, axB.get_ylim()[1] * 0.92, "guard 0.10", fontsize=6.8, color=RED, ha="right")
    axB.set_xlabel("site-1 agreement = share of commonly captured tapes on which the two clones' site-1 inserts match\n(per pair; median over its tapes)")
    axB.set_ylabel("density of pairs"); axB.legend(fontsize=6.6, frameon=False, loc="center right")
    axB.spines[["top", "right"]].set_visible(False)
    # (c) two real units
    rows = [(exG1[0], "(c1) Mouse: stray traffic present, no false conflict (correct)"), (exG2[0], "(c2) Subclone: a FALSE conflict (the failure Act IV reports)")]
    for r_i, (e, title) in enumerate(rows):
        yb = 0.335 - r_i * 0.325
        axG = fig.add_axes([0.01, yb + 0.04, 0.19, 0.23]); axM = fig.add_axes([0.22, yb - 0.005, 0.76, 0.265])
        cols = draw_graph(axG, e)
        n, ntot = draw_matrix(axM, e, cols, cap=80 if r_i == 1 else None)
        fig.text(0.02, yb + 0.30, title, fontsize=9.5, weight="bold")
        fig.text(0.22, yb + 0.30, desc_G(e) + ("" if n == ntot else f"\nshowing {n} of {ntot} cells: every cell with a flip / loss or holding ≥ 2 branches, "
                                                             f"+ up to 30 random per clone"), fontsize=7, va="top")
        axG.text(0, -1.75, "colour = true clone (green A, purple B,\ngrey mixed); * = the clone's symbol", ha="center", va="top", fontsize=6.5, color=MUTED)
    fig.savefig(os.path.join(FIG, "act3_fig2_testG.png"), dpi=170)
    plt.close(fig)
    SUMMARY["fig2_examples"] = [{"arm": e["arm"], "cells": len(e["cells"]), "score": e["score"], "unit_stats": e["unit_stats"]} for e, _ in rows]
    return exG1, exG2


# ================================================================ Fig III-3: scoring
STAT = {"correct": "#e6e6e6", "flipped": RED, "missing": None, "lost": "#7b1fa2"}


def score_col(ax, det, x0, title, defs):
    kind = K(det)
    C, _ = order_cells(det)
    n = len(C)
    ax.text(x0, n + 6.2, title, fontsize=9.5, weight="bold")
    ax.text(x0, n + 5.3, defs, fontsize=6.9, va="top", color=INK)
    hdr = ["report\nbefore", "score\nbefore", "report\nafter", "score\nafter"]
    for j, h in enumerate(hdr):
        ax.text(x0 + 1.0 + j * 1.2 + 0.46, n + 0.3, h, ha="center", fontsize=6.3, va="bottom")
    if kind == "G":
        ax.text(x0 + 0.46, n + 0.3, "clone", ha="center", fontsize=6.3, va="bottom")
    for i, c in enumerate(C):
        y = n - 1 - i
        if kind == "G":
            ax.add_patch(Rectangle((x0, y), 0.6, 0.9, color=(GA, GB)[c["truth"]], lw=0))
        for j, (kind_, v) in enumerate((("rep", 0), ("st", c["status0"]), ("rep", 1), ("st", c["status1"]))):
            xx = x0 + 1.0 + j * 1.2
            if kind_ == "rep":
                rep_box(ax, xx, y, rep_col(det, c, v), j == 2 and c["status1"] == "missing")
            else:
                if v == "missing":
                    rep_box(ax, xx, y, None, True)
                else:
                    ax.add_patch(Rectangle((xx, y), 0.92, 0.9, color=STAT[v], lw=0))
    s = det["score"]; e0 = s["e0"]
    if kind == "C":
        lines = [f"entries (cells with a report before) = {e0}",
                 f"flipped before = {s['fl0']}  ->  {1000 * s['fl0'] / e0:.0f} per 1,000",
                 f"flipped after  = {s['fl1']}  ->  {1000 * s['fl1'] / e0:.0f} per 1,000",
                 f"missing added  = {s['mc_all']}  ->  {1000 * s['mc_all'] / e0:.0f} per 1,000"]
    else:
        lines = [f"entries (cells with a report before) = {e0}",
                 f"flipped before = {s['fg0']}  ->  {1000 * s['fg0'] / e0:.0f} per 1,000",
                 f"flipped after  = {s['fg1']}  ->  {1000 * s['fg1'] / e0:.0f} per 1,000",
                 f"genuine entries lost (only if the cross pair is a conflict) = {s['lostc']}"]
    for k, l in enumerate(lines):
        ax.text(x0 + 6.3, n - 1 - k * 1.4, l, fontsize=7.4, va="top")
    ax.text(x0 + 6.3, n - 7.5, "these counts equal the recorded K6-E\ncolumns for this unit exactly (gate)", fontsize=6.6, color=MUTED, va="top")
    return n


def fig3(eC, eG):
    nmax = max(len(eC["cells"]), len(eG["cells"]))
    fig = plt.figure(figsize=(17, max(8, 0.16 * nmax + 3.5)))
    ax = fig.add_axes([0.01, 0.02, 0.98, 0.96])
    ax.set_xlim(0, 30); ax.set_ylim(-1, nmax + 7.5); ax.axis("off")
    dC = ("Copy Test (unit of Fig III-1b).  Report colour = its TRUE source (blue host, orange planted).\n"
          "flipped = the report comes from the copy reported in FEWER cells, the majority recomputed\n"
          "in the state being scored (before: unfiltered; after: filtered).  missing = a report before, none after.")
    dG = ("Contamination Test (unit of Fig III-2c1).  Report colour = the clone that owns the reported branch\n"
          "(green A, purple B).  flipped = a cell reporting the OTHER clone's symbol (its dominant history).\n"
          "lost = a genuine report deleted because the A-B pair was called a conflict (none here).")
    score_col(ax, eC, 0.3, "Scoring a planted copy", dC)
    score_col(ax, eG, 15.3, "Scoring a merged pair", dG)
    lx = 0.3
    for lab, col in (("correct", STAT["correct"]), ("flipped", RED), ("lost", STAT["lost"])):
        ax.add_patch(Rectangle((lx, -0.9), 0.6, 0.6, color=col)); ax.text(lx + 0.8, -0.8, lab, fontsize=7); lx += 2.6
    rep_box(ax, lx, -0.9, None, True); ax.text(lx + 1.1, -0.8, "missing (no report)", fontsize=7)
    ax.text(lx + 5, -0.8, "Every rate in Act IV is one of these counts summed over all synthetic units, per 1,000 unit entries; "
            "they exist only where truth is known, never on the real tables.", fontsize=7, color=MUTED)
    fig.savefig(os.path.join(FIG, "act3_fig3_scoring.png"), dpi=170)
    plt.close(fig)


def candidates(exC, exG1, exLeak):
    alts = [(e, "Copy Test, no flips left") for e in exC[1:3]] + [(exLeak[0], "Copy Test, original rule (flips left = minor-branch leak)")] \
        + [(e, "Contamination Test mouse") for e in exG1[1:3]]
    if not alts:
        return
    fig = plt.figure(figsize=(17, 5.2 * len(alts)))
    for i, (e, t) in enumerate(alts):
        yb = 1 - (i + 1) / len(alts)
        h = 1 / len(alts)
        axG = fig.add_axes([0.02, yb + 0.1 * h, 0.17, 0.75 * h]); axM = fig.add_axes([0.22, yb + 0.05 * h, 0.76, 0.8 * h])
        cols = draw_graph(axG, e); draw_matrix(axM, e, cols)
        fig.text(0.02, yb + 0.95 * h, f"{t}, rank {e['rank']}", fontsize=9.5, weight="bold", va="top")
        fig.text(0.22, yb + 0.95 * h, desc_C(e) if K(e) == "C" else desc_G(e), fontsize=7, va="top")
    fig.savefig(os.path.join(FIG, "act3_fig_candidates.png"), dpi=130)
    plt.close(fig)


def main():
    D, gates = load()
    SUMMARY["gates"] = {a: g["ALL_PASS"] for a, g in gates.items()}
    assert all(SUMMARY["gates"].values()), "a src/55 gate failed -- stop"
    eC, exC, exLeak = fig1(D)
    exG1, exG2 = fig2(D)
    fig3(eC, exG1[0])
    candidates(exC, exG1, exLeak)
    # realism gate: recomputed donor-share / r medians equal the recorded K6-S medians
    for a, r in SUMMARY["realism"].items():
        assert np.isclose(r["planted_donor_share_median"], r["recorded_donor_share_median"]) and np.isclose(r["planted_r_median"], r["recorded_r_median"]), a
        rec = json.load(open(os.path.join(RES, f"k6s_{a}.json")))["realism"]
        assert np.isclose(rec["k4_shaped_umi_share_median"], r["planted_donor_share_median"]) and np.isclose(rec["k4_shaped_flip_r_median"], r["planted_r_median"]), a
    SUMMARY["realism_gate"] = "PASS: recomputed medians equal k6s_<arm>.json realism medians"
    json.dump(SUMMARY, open(os.path.join(RES, "act3_summary.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in SUMMARY.items() if k in ("gates", "realism", "realism_gate", "coverage", "guard")}, indent=1, default=float))


if __name__ == "__main__":
    main()
