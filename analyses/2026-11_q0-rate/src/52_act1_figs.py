"""Q0 copies figure set, ACT I figures (approved by Justin 2026-11-15).  Reads results/act1_prev_<arm>.json, act1_examples_<arm>.tsv.gz,
k4_pairs_<arm>.tsv.gz, k4_<arm>.json.  Writes:
  figures/act1_fig1_sources.png      schematic: where a second molecule comes from (no data)
  figures/act1_fig2_prevalence.png   (a) every entry by what its extra structures were; (b) entries with >= 2 histories, by what they are
  figures/act1_fig3_flipping.png     (a)-(b) one real clone x tape (rank-1 candidate, provisional until Justin picks); (c) K4, all arms
  figures/act1_fig3_candidates.png   the top-3 candidates, for Justin to pick
Optional argv: arm:cand to force the example (e.g. Mouse2:0).
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "figures")
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
INK, MUTED, GRID = "#222222", "#666666", "#dddddd"
CA, CB, CAMB = "#2a6fdb", "#e07b39", "#9a9a9a"
INS = ["#8dd3c7", "#bebada", "#fb8072", "#80b1d3", "#fdb462", "#b3de69", "#fccde5", "#bc80bd", "#ccebc5", "#ffed6f", "#d9d9d9"]
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})


def strip(ax, x, y, cols, w=0.32, h=0.32, edge="#555555", lw=0.6):
    """Draw a 6-site tape as boxes; cols = list of 6 colours or None (empty site)."""
    for i, c in enumerate(cols):
        ax.add_patch(Rectangle((x + i * w, y), w * 0.92, h, facecolor=c if c else "white", edgecolor=edge, lw=lw))


# =============================================================== Fig I-1: schematic
def fig1():
    fig = plt.figure(figsize=(12.5, 6.2))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 25); ax.set_ylim(0, 12.4); ax.axis("off")
    a, b, c, d, x, y_, e = INS[0], INS[1], INS[2], INS[3], CB, INS[5], INS[6]
    # ---- left: one cell x tape
    ax.add_patch(FancyBboxPatch((0.4, 0.6), 9.6, 10.6, boxstyle="round,pad=0.1,rounding_size=0.3", fc="#f7f7f7", ec=MUTED, lw=0.8))
    ax.text(5.2, 10.75, "One cell × one tape: what the sequencer reports", ha="center", fontsize=10, color=INK, weight="bold")
    ax.text(5.2, 10.2, "each distinct sequence = a 'structure'; dots = its UMIs (unique RNA molecules)", ha="center", fontsize=7.5, color=MUTED)
    mols = [("top molecule", [a, b, c, d, None, None], 9, CA),
            ("second history", [a, x, y_, None, None, None], 6, CB),
            ("shorter read of the top", [a, b, c, None, None, None], 3, MUTED),
            ("1-nt PCR variant of the top", [a, b, c, e, None, None], 1, MUTED)]
    for k, (lab, cols, u, lc) in enumerate(mols):
        yy = 8.6 - 1.75 * k
        strip(ax, 1.0, yy, cols, w=0.55, h=0.55)
        for j in range(u):
            ax.add_patch(plt.Circle((4.6 + 0.32 * j, yy + 0.27), 0.11, color=lc))
        ax.text(1.0, yy + 0.75, lab, fontsize=8, color=lc if lc != MUTED else INK)
    ax.annotate("", (5.2, 1.85), (5.2, 2.55), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2))
    ax.text(5.2, 2.75, "UMI rule: report the structure with the most UMIs (exact tie → the deeper one)", ha="center", fontsize=7.8, color=INK)
    strip(ax, 3.55, 1.0, [a, b, c, d, None, None], w=0.55, h=0.55, edge=CA, lw=1.4)
    ax.text(7.0, 1.2, "reported history", fontsize=8, color=CA, weight="bold")
    # ---- right: four sources
    ax.text(17.6, 11.7, "Where a second structure comes from, and what happens to it", ha="center", fontsize=10, color=INK, weight="bold")
    rows = [
        ("1  PCR by-product", "a copy of a molecule already in the cell, made during amplification;\nit owns almost none of its UMIs (ownership ω < 0.95)",
         [[a, b, c, d, None, None], [a, b, c, e, None, None]], "removed (UMI ownership, K2)", MUTED),
        ("2  Same history, read differently", "a shorter read of the same history (prefix), or a sequencing variant",
         [[a, b, c, d, None, None], [a, b, c, None, None, None]], "merged into one (prefix + variant rules)", MUTED),
        ("3  A second cell in the droplet (doublet)", "two cells captured together: ≥ 30% of this cell's tapes\ncarry a second history that the clone does not share",
         [[a, b, c, d, None, None], [INS[7], INS[8], None, None, None, None]], "whole cell removed (doublet rule, K3-D)", MUTED),
        ("4  A second template in the same cell", "a second genomic copy of the tape (every cell of the clone carries both),\nor a molecule from another cell (contamination)",
         [[a, b, c, d, None, None], [a, x, y_, None, None, None]], "kept for K6 to resolve (Act II)", CB),
    ]
    for k, (title, desc, ss, fate, fc) in enumerate(rows):
        yy = 9.3 - 2.55 * k
        ax.add_patch(FancyBboxPatch((10.8, yy - 0.75), 13.8, 2.2, boxstyle="round,pad=0.05,rounding_size=0.2",
                                    fc="white", ec=fc if fc != MUTED else GRID, lw=1.2 if fc != MUTED else 0.8))
        ax.text(11.1, yy + 1.0, title, fontsize=9, color=INK, weight="bold")
        ax.text(11.1, yy + 0.05, desc, fontsize=7.4, color=MUTED, va="center")
        strip(ax, 19.3, yy + 0.35, ss[0], w=0.38, h=0.38); strip(ax, 19.3, yy - 0.2, ss[1], w=0.38, h=0.38)
        ax.annotate("", (22.2, yy + 0.15), (21.7, yy + 0.15), arrowprops=dict(arrowstyle="-|>", color=fc if fc != MUTED else MUTED))
        ax.text(22.35, yy + 0.15, fate.replace(" (", "\n("), fontsize=7.4, color=fc if fc != MUTED else INK, va="center")
    fig.savefig(os.path.join(FIG, "act1_fig1_sources.png"), dpi=170)
    plt.close(fig)


# =============================================================== Fig I-2: prevalence
A_CL = [("one structure", "#d9d9d9"), ("PCR by-products only", "#a6bddb"), ("same history, read differently", "#c7e9c0"),
        ("no qualifying molecule", "#f0f0f0"), (">= 2 distinct histories", "#e07b39")]
B_CL = [("clone-wide copy", "#2a6fdb"), ("part-clone copy", "#9ecae1"), ("leakage pattern", "#fdae6b"), ("part-clone, Q n/a", "#fdd0a2"),
        ("sporadic", "#bdbdbd"), ("clone too small to judge", "#e7e7e7"), ("no clone label", "#f7f7f7"), ("doublet cell", "#636363")]
B_LAB = {"clone-wide copy": "clone-wide copy (shared by ≥ 50% of the clone)", "part-clone copy": "part-clone copy (10–50%, rare in other clones)",
         "leakage pattern": "leakage pattern (10–50%, common in other clones)", "part-clone, Q n/a": "part-clone, other-clone share unavailable",
         "sporadic": "sporadic (not the clone's recurring second history)", "clone too small to judge": "clone too small to judge (< 20 cells)",
         "no clone label": "cell without a clone label", "doublet cell": "doublet cell (removed)"}


A2 = [("one structure", "#d9d9d9", "one structure"), ("PCR by-products only", "#a6bddb", "extras were PCR by-products only (removed)"),
      ("same history, read differently", "#c7e9c0", "extras were the same history read differently (merged)"),
      ("no qualifying molecule", "#f0f0f0", "no qualifying molecule"),
      ("dbl", "#8c510a", "≥ 2 distinct histories: doublet cell (cell removed)"),
      ("oth", "#e07b39", "≥ 2 distinct histories: everything else → K6 decides what each is")]


def fig2(P):
    """Revised 2026-11-16 (Justin): one panel; the >= 2-histories segment split into doublet calls vs everything else.  The finer
    breakdown (copy / leakage / sporadic) is NOT shown: those assignments are the algorithm's job (Act II), not something to assert first."""
    arms = [a for a in ARMS if a in P]
    fig, ax = plt.subplots(figsize=(10.5, 4.2))
    for i, a in enumerate(arms):
        d = P[a]; y = d["class_a_pct"][">= 2 distinct histories"]; dbl = d["class_b_pct_of_entries"]["doublet cell"]
        vals = {"one structure": d["class_a_pct"]["one structure"], "PCR by-products only": d["class_a_pct"]["PCR by-products only"],
                "same history, read differently": d["class_a_pct"]["same history, read differently"],
                "no qualifying molecule": d["class_a_pct"]["no qualifying molecule"], "dbl": dbl, "oth": y - dbl}
        left = 0
        for key, col, _ in A2:
            v = vals[key]
            ax.barh(i, v, left=left, color=col, edgecolor="white", lw=1, height=0.62)
            if v >= 4 and key not in ("dbl", "oth"):
                ax.text(left + v / 2, i, f"{v:.1f}%", ha="center", va="center", fontsize=7, color=INK)
            left += v
        ax.text(101.5, i - 0.17, f"≥ 2 histories: {y:.1f}%", va="center", fontsize=7.5, color=INK)
        ax.text(101.5, i + 0.17, f"doublet {dbl:.1f}%", va="center", fontsize=7.5, color="#8c510a")
        ax.text(113.5, i + 0.17, f"+ other {y - dbl:.1f}%", va="center", fontsize=7.5, color="#e07b39", weight="bold")
        ax.text(-1.5, i, f"{a}\n{d['entries']:,} entries", ha="right", va="center", fontsize=7.5, color=INK)
    ax.set_yticks([]); ax.set_xlim(0, 126); ax.invert_yaxis()
    ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel("share of entries (cell × tape with ≥ 1 edited structure) [%]")
    ax.set_title("Every entry, by what its extra structures turned out to be", fontsize=9.5, loc="left")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for _, c, _ in A2], labels=[l for _, _, l in A2],
              loc="upper center", bbox_to_anchor=(0.42, -0.16), ncol=2, fontsize=7.5, frameon=False)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    fig.text(0.5, 0.005, "Each entry gets ONE class, the first that applies, in the order the pipeline applies its filters (legend order). "
             "Doublet = ≥ 30% of the cell's tapes carry a second history its clone does not share.", ha="center", fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(FIG, "act1_fig2_prevalence.png"), dpi=170)
    plt.close(fig)


# =============================================================== Fig I-3: flipping
def shared_prefix(H):
    n = len(H); M = np.zeros((n, n), int)
    for i in range(n):
        eq = (H == H[i]) & (H[i] != 0)
        M[i] = np.argmin(np.c_[eq, np.zeros(n, bool)], axis=1)
    return M


def example_panels(axA, axB, g, title=True, small=False):
    g = g.copy()
    tot = g["UA"] + g["UB"]
    g["phi"] = np.where(tot > 0, g["UB"] / tot.clip(lower=1), np.nan)
    order = {"A": 0, "B": 1, "amb": 2}
    g = g.sort_values(["phi", "UA"], ascending=[True, False], na_position="last").reset_index(drop=True)
    n = len(g)
    symA, symB = int(g["symA"].iloc[0]), int(g["symB"].iloc[0])
    allc = [v for v in sorted(set(g[[f"h{i}" for i in range(6)]].to_numpy().ravel())) if v != 0]
    cmap = {0: None}                                      # sites 2-6: insert colours (a copy symbol re-written later is NOT copy-coloured)
    for k, v in enumerate([v for v in allc if v not in (symA, symB)] + [symA, symB]):
        cmap[v] = INS[k % len(INS)]
    cmap1 = {**cmap, symA: CA, symB: CB}                  # site 1 (the fork site): copy colours
    umax = max(g["UA"].max(), g["UB"].max(), 1)
    for r, row in g.iterrows():
        y = n - 1 - r
        axA.barh(y, -row["UA"], color=CA, height=0.8)
        axA.barh(y, row["UB"], color=CB, height=0.8)
        wc = {"A": CA, "B": CB, "amb": CAMB}[row["win"]]
        axA.add_patch(Rectangle((umax * 1.12, y - 0.4), umax * 0.14, 0.8, color=wc))
        for i in range(6):
            c = (cmap1 if i == 0 else cmap).get(int(row[f"h{i}"]))
            axA.add_patch(Rectangle((umax * 1.36 + i * umax * 0.16, y - 0.4), umax * 0.145, 0.8, facecolor=c if c else "white",
                                    edgecolor="#bbbbbb", lw=0.3))
    axA.set_xlim(-umax * 1.05, umax * 2.4); axA.set_ylim(-0.7, n - 0.3)
    axA.axvline(0, color=INK, lw=0.6)
    ticks = [t for t in np.linspace(-umax, umax, 5)]
    axA.set_xticks(ticks); axA.set_xticklabels([f"{abs(t):.0f}" for t in ticks])
    axA.set_yticks([])
    for s in ("top", "right", "left"):
        axA.spines[s].set_visible(False)
    axA.text(-umax * 0.55, n + 0.4, "UMIs on copy A", color=CA, ha="center", fontsize=7.5)
    axA.text(umax * 0.55, n + 0.4, "UMIs on copy B", color=CB, ha="center", fontsize=7.5)
    axA.text(umax * 1.19, n + 0.4, "reported", ha="center", fontsize=7, color=INK, rotation=0)
    axA.text(umax * 1.36 + 3 * umax * 0.16, n + 0.4, "reported history (6 sites)", ha="center", fontsize=7, color=INK)
    axA.set_xlabel("UMIs per cell (cells = rows, sorted by copy B's share)", fontsize=7.5)
    # (b) shared prefix, ordered by reported copy
    g["o"] = g["win"].map(order)
    gb = g.sort_values(["o", "phi"], na_position="last").reset_index(drop=True)
    H = gb[[f"h{i}" for i in range(6)]].to_numpy()
    M = shared_prefix(H)
    im = axB.imshow(M, cmap="Greys", vmin=0, vmax=6, interpolation="nearest")
    cuts = np.cumsum([int((gb["win"] == w).sum()) for w in ("A", "B")])
    for c in cuts:
        axB.axhline(c - 0.5, color="#c0392b", lw=0.8); axB.axvline(c - 0.5, color="#c0392b", lw=0.8)
    nA, nB = int((gb["win"] == "A").sum()), int((gb["win"] == "B").sum())
    centres = [(nA - 1) / 2, nA + (nB - 1) / 2, nA + nB + (n - nA - nB - 1) / 2]
    labs = [f"reported\ncopy A ({nA})", f"reported\ncopy B ({nB})", f"reported\nneither ({n - nA - nB})"]
    axB.set_xticks(centres); axB.set_xticklabels(labs, fontsize=6.8)
    axB.set_yticks(centres); axB.set_yticklabels([l.replace("\n", " ") for l in labs], fontsize=6.8, rotation=90, va="center")
    axB.tick_params(length=0)
    axB.set_xlabel("cell j (each column = one cell of this clone)", fontsize=7.5)
    axB.set_ylabel("cell i (each row = one cell, same order)", fontsize=7.5)
    if nA and nB:
        axB.text(nA + (nB - 1) / 2, (nA - 1) / 2, "A vs B\npairs:\n0 shared\n→ look\nunrelated", ha="center", va="center",
                 fontsize=6.3, color="#c0392b")
    return im


def fig3(P, force=None, out="act1_fig3_flipping.png"):
    ex = pd.concat([pd.read_csv(os.path.join(RES, f"act1_examples_{a}.tsv.gz"), sep="\t") for a in ARMS
                    if os.path.exists(os.path.join(RES, f"act1_examples_{a}.tsv.gz"))], ignore_index=True)
    cand = ex.drop_duplicates(["arm", "cand"])[["arm", "cand", "r", "r_hat", "cells_k4"]].copy()
    cand["key"] = (cand["r"] - 0.5).abs()
    cand = cand.sort_values("key").head(3).reset_index(drop=True)
    # candidate sheet
    fig, axes = plt.subplots(2, 3, figsize=(15, 9.5), gridspec_kw={"height_ratios": [1.25, 1]})
    for k, row in cand.iterrows():
        g = ex[(ex["arm"] == row["arm"]) & (ex["cand"] == row["cand"])]
        example_panels(axes[0][k], axes[1][k], g)
        amb = int((g["win"] == "amb").sum())
        axes[0][k].set_title(f"candidate {k + 1}: {row['arm']}, {len(g)} cells ({amb} ambiguous), r = {row['r']:.2f} (sampling-only {row['r_hat']:.2f})",
                             fontsize=8.5, pad=22)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "act1_fig3_candidates.png"), dpi=150)
    plt.close(fig)
    # main figure
    if force:
        arm, ci = force.split(":"); pick = cand[(cand["arm"] == arm) & (cand["cand"] == int(ci))]
        pick = pick.iloc[0] if len(pick) else cand.iloc[0]
    else:
        pick = cand.iloc[0]
    g = ex[(ex["arm"] == pick["arm"]) & (ex["cand"] == pick["cand"])]
    fig = plt.figure(figsize=(16.5, 6.0))
    axA = fig.add_axes([0.03, 0.14, 0.30, 0.74]); axB = fig.add_axes([0.385, 0.14, 0.23, 0.74])
    cax = fig.add_axes([0.622, 0.14, 0.008, 0.74]); axC = fig.add_axes([0.74, 0.14, 0.245, 0.74])
    im = example_panels(axA, axB, g)
    axA.set_title(f"(a) One clone × tape ({pick['arm']}, {len(g)} cells): both copies in most cells, coin-flip report", fontsize=8.5, loc="left", pad=22)
    axB.set_title("(b) How related each pair of cells LOOKS on this tape", fontsize=8.5, loc="left")
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("inserts shared, counted from site 1 until the two histories first differ\n(0 = differ at site 1 → unrelated; 6 = identical)", fontsize=6.8)
    # (c) K4 across arms
    cols = dict(zip(ARMS, plt.cm.viridis(np.linspace(0, 0.9, len(ARMS)))))
    for a in ARMS:
        f = os.path.join(RES, f"k4_pairs_{a}.tsv.gz")
        if not os.path.exists(f):
            continue
        k4 = pd.read_csv(f, sep="\t"); k4 = k4[k4["band"] == "high"]
        axC.scatter(k4["r_hat"], k4["r"], s=14, color=cols[a], alpha=0.8, edgecolor="white", lw=0.3, label=f"{a} ({len(k4)})")
    axC.plot([0, 0.7], [0, 0.7], color=INK, lw=0.8, ls="--")
    axC.text(0.25, 0.28, "on the line = capture noise only", rotation=45, fontsize=6.5, color=INK, ha="center")
    axC.set_xlim(0, 0.7); axC.set_ylim(0, 0.7)
    axC.set_xlabel("expected share of cells reporting copy B if the report were decided\nonly by which copy's molecules happened to be captured (r̂)")
    axC.set_ylabel("observed share of cells reporting copy B (r)\n(copy B = the copy seen in fewer cells)")
    axC.set_title("(c) Every clone × tape with a clone-wide copy, all arms: one point each", fontsize=8.5, loc="left")
    axC.text(0.10, 0.31, "above the line:\nmore flipping than\ncapture noise", fontsize=6.5, color=MUTED, ha="center")
    axC.text(0.47, 0.17, "below the line: less flipping\n(e.g. one copy silenced\nin a subclade)", fontsize=6.5, color=MUTED, ha="center")
    axC.legend(fontsize=6.8, frameon=False, loc="lower right", title="arm (clone × tapes)", title_fontsize=6.8)
    axC.grid(alpha=0.3)
    ins = axC.inset_axes([0.08, 0.66, 0.33, 0.27])
    vals = [json.load(open(os.path.join(RES, f"k4_{a}.json")))["bands"]["high"].get("entries_flipped_pct_of_arm", 0) for a in ARMS]
    ins.bar(range(len(ARMS)), vals, color=[cols[a] for a in ARMS])
    ins.set_xticks(range(len(ARMS))); ins.set_xticklabels([a[0] + a[-1] if a.startswith("M") else a[:3] for a in ARMS], fontsize=6)
    ins.set_title("flipped entries, % of arm", fontsize=6.5); ins.tick_params(labelsize=6)
    fig.savefig(os.path.join(FIG, out), dpi=170)
    plt.close(fig)
    return cand, pick


if __name__ == "__main__":
    P = {a: json.load(open(os.path.join(RES, f"act1_prev_{a}.json"))) for a in ARMS if os.path.exists(os.path.join(RES, f"act1_prev_{a}.json"))}
    fig1(); fig2(P)
    cand, pick = fig3(P, sys.argv[1] if len(sys.argv) > 1 else None)
    print(cand.to_string()); print("picked:", pick["arm"], int(pick["cand"]))
    if len(cand) >= 3:                                   # Justin 2026-11-16: also keep a separate version with candidate 3
        c3 = cand.iloc[2]
        fig3(P, f"{c3['arm']}:{int(c3['cand'])}", out="act1_fig3_flipping_cand3.png")
