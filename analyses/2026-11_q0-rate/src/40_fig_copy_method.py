"""Q0 teaching schematic (Justin's request, 2026-11-10; panel e/f rebuilt the same day for the label-free capture null, K5d'):
how a sibling pair becomes a copy call (src/28 -> src/35 -> src/38).
Panels a-f are a TOY: one analysed clone C of 20 cells (panels c, d) inside a 60-cell capture (panel e); letters stand for 7-nt
inserts.  Every toy count is computed below, not typed; panel f is a Monte Carlo of the null on the toy capture (NTOY draws).
Panel g is real data (results/k5d_Mouse3.json, the FIRST, diluted run).  Writes figures/q0_k5_method_schematic.png.
"""
import itertools
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_k5_method_schematic.png")
INK, MUTED, FAINT, SURF, PANEL = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb", "#f3f2ee"
BLUE, ORANGE, GREY, RED, PURPLE, TEAL, ROSE, GREEN = ("#2a78d6", "#d9822b", "#a9a8a0", "#b3261e", "#8a63c9", "#2a9d8f",
                                                      "#c2477a", "#3d8b37")
FAM = {"A": BLUE, "B": ORANGE, "X": PURPLE}
CUT_TOY = 0.45                                   # = Mouse3's real c_apply, used as the toy cut

# ---------------------------------------------------------------- toy clone (20 cells, one tape)
LOWU = {17, 18, 19, 20}                          # U_cz < 10 (not well-captured)
HIST = {}                                        # cell -> list of (full history, is_top)
A_C = [1, 2, 3, 4, 5, 7, 8, 17, 20]              # copy 1, subclade 1
A_G = [9, 10, 11, 13, 14, 15, 16, 19]            # copy 1, subclade 2
B_D = [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 18, 19]   # copy 2 (inherited by the whole clone)
X_Y = [3, 6, 9, 14, 16, 20]                      # another clone's history, picked up as contamination
for c in range(1, 21):
    HIST[c] = []
for c in A_C:
    HIST[c].append("A.C")
for c in A_G:
    HIST[c].append("A.G")
for c in B_D:
    HIST[c].append("B.D")
for c in X_Y:
    HIST[c].append("X.Y")
TOP = {}
for c, hs in HIST.items():                       # top molecule: copies alternate A/B; contamination is never top
    own = [h for h in hs if not h.startswith("X")]
    TOP[c] = own[c % len(own)] if own else hs[0]


def carriers(prefix, H=None):
    return {c for c, hs in (HIST if H is None else H).items() if any(h == prefix or h.startswith(prefix + ".") for h in hs)}


def pair_stats(g, h, Hd=None):
    G, H = carriers(g, Hd), carriers(h, Hd)
    wc = set(range(1, 21)) - LOWU
    m = len(G & H); mwc = len(G & H & wc); ng, nh = len(G & wc), len(H & wc)
    scored = min(ng, nh) >= 5 and m >= 3
    return dict(m=m, mwc=mwc, ng=ng, nh=nh, ps=mwc / min(ng, nh) if min(ng, nh) else np.nan,
                pl=mwc / max(ng, nh) if max(ng, nh) else np.nan, scored=scored)


PAIRS = [("A", "B", 1), ("A", "X", 1), ("B", "X", 1), ("A.C", "A.G", 2)]
PS = {(g, h): pair_stats(g, h) for g, h, _ in PAIRS}


# ---------------------------------------------------------------- drawing helpers
def panel(fig, rect, letter, title, sub=None):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    ax.add_patch(FancyBboxPatch((0, 0), 100, 100, boxstyle="round,pad=0,rounding_size=1.5", fc=PANEL, ec="none",
                                transform=ax.transData, zorder=0, clip_on=False))
    ax.text(1.5, 97, f"{letter}  {title}", fontsize=11.5, weight="bold", color=INK, va="top")
    if sub:
        ax.text(1.5, 91.5, sub, fontsize=8.3, color=MUTED, va="top", linespacing=1.4)
    return ax


def sites(ax, x, y, ins, w=3.0, h=4.2, fam=None, strike=False):
    for i in range(6):
        s = ins[i] if i < len(ins) else ""
        fc = (FAM.get(fam, GREY) if s else "white")
        ax.add_patch(FancyBboxPatch((x + i * (w + 0.5), y), w, h, boxstyle="round,pad=0,rounding_size=0.4",
                                    fc=fc, ec=FAINT if not s else "none", alpha=0.9 if s else 1, lw=0.8))
        if s:
            ax.text(x + i * (w + 0.5) + w / 2, y + h / 2, s, ha="center", va="center", fontsize=8, color="white", weight="bold")
    if strike:
        ax.plot([x - 0.5, x + 6 * (w + 0.5)], [y + h / 2, y + h / 2], color=RED, lw=1.4)


def arrow(ax, x0, y0, x1, y1, col=MUTED, lw=1.2, style="-|>", rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=11, color=col, lw=lw,
                                 connectionstyle=f"arc3,rad={rad}"))


def chip(ax, x, y, s, top, size=120, fs=6.3):
    """A molecule: filled = top (rank 0), ring = second (rank >= 1).  scatter keeps it round on non-square axes."""
    col = FAM[s[0]]
    ax.scatter([x], [y], s=size, facecolor=col if top else "white", edgecolor=col, linewidths=1.3, zorder=4)
    ax.text(x, y, s[0], ha="center", va="center", fontsize=fs, color="white" if top else col, weight="bold", zorder=5)


# ---------------------------------------------------------------- figure
H = 29.6
fig = plt.figure(figsize=(18, H), dpi=170)


def R(x, top, w, h):
    """axes rect from inches measured down from the top of the figure"""
    return [x, 1 - (top + h) / H, w, h / H]


fig.patch.set_facecolor(SURF)
fig.text(0.03, 1 - 0.28 / H, "How a pair of branches becomes a copy call (K5a′ descent → K5d null cut)", fontsize=15, weight="bold",
         color=INK, va="top")
fig.text(0.03, 1 - 0.68 / H, "Panels a–f are a TOY: one analysed clone C (20 cells) inside a 60-cell capture, one tape; letters stand for "
         "7-nt inserts. Every toy count is computed by the script. Panel g is real data (Mouse3).", fontsize=9.5, color=MUTED, va="top")
steps = ["reads → molecules\n(a)", "cells & clones\n(b)", "prefix tree → sibling pairs\n(c)", "pairs → ψ_large\n(d)",
         "contamination null\n(e)", "what it does\nto each pair (f)", "set the cut\n(g)", "use the calls\n(h)"]
fx = np.linspace(0.05, 0.94, len(steps))
YS = 1 - 1.2 / H
for i, s in enumerate(steps):
    fig.text(fx[i], YS, s, ha="center", va="center", fontsize=9.2, color=INK,
             bbox=dict(boxstyle="round,pad=0.45", fc="white", ec=FAINT))
    if i < len(steps) - 1:
        fig.patches.append(FancyArrowPatch((fx[i] + 0.047, YS), (fx[i + 1] - 0.047, YS), transform=fig.transFigure,
                                           arrowstyle="-|>", mutation_scale=12, color=MUTED, lw=1.1))

# ---------------- a: molecules in one cell x tape
ax = panel(fig, R(0.03, 1.75, 0.56, 5.8), "a", "One cell × one tape: which molecules count",
           "A molecule = one tape cDNA structure (its inserts at sites 1–6) with its UMIs. Park keeps only the strongest; we keep every "
           "molecule that passes the rules.\nω = UMI ownership: of the UMIs the structure appears in, the share in which it is the "
           "majority structure (≈ 1 for a real molecule, ≈ 0 for a PCR/sequencing derivative).")
cols = [(4, "sites 1–6"), (29, "UMIs"), (36, "ω"), (44, "rule that decides"), (79, "result")]
for x, t in cols:
    ax.text(x, 79, t, fontsize=8.5, color=MUTED, weight="bold")
rows = [("ACT", "A", 6, "1.0", "passes everything", "KEEP · top (rank 0)", BLUE, False),
        ("AC", "A", 3, "1.0", "prefix rule: same inserts as row 1,\none edit shallower (RNA lag)", "drop", RED, True),
        ("BD", "B", 4, "1.0", "passes everything", "KEEP · second (rank 1)", ORANGE, False),
        ("ACt", "A", 2, "1.0", "variant collapse: 1 nt from row 1's T\n(not edit-distinct)", "drop", RED, True),
        ("AG", "A", 1, "1.0", "molecule rule: n_UMI < 2", "drop", RED, True),
        ("BDE", "B", 3, "0.0", "molecule rule: ω < 0.95\n(never the majority in its UMIs)", "drop", RED, True)]
for i, (ins, fam, u, om, why, res, rc, st) in enumerate(rows):
    y = 70 - i * 9.6
    sites(ax, 4, y, list(ins.replace("t", "T′")) if "t" not in ins else ["A", "C", "T′"], fam=fam, strike=st)
    ax.text(30, y + 2.1, str(u), fontsize=9, color=INK, va="center")
    ax.text(36, y + 2.1, om, fontsize=9, color=INK, va="center")
    ax.text(44, y + 2.1, why, fontsize=7.8, color=INK, va="center", linespacing=1.25)
    ax.text(79, y + 2.1, res, fontsize=9, color=rc, va="center", weight="bold")
ax.text(4, 8, "Also required: parse-clean (no NA row, every insert 7 nt, no read-through) and edited (depth ≥ 1).\n"
        "U_cz = UMIs on the molecules passing the molecule rule (rows 1–4) = 6 + 3 + 4 + 2 = 15 ≥ 10 ⇒ this cell is well-captured on this tape.\n"
        "Ranking: kept molecules by UMIs (ties: deeper first). Rank 0 = the cell's 'top' (what Park's table reports); "
        "rank ≥ 1 = 'second' molecules.", fontsize=8, color=INK, va="center", linespacing=1.45)

# ---------------- b: cells and clones
ax = panel(fig, R(0.61, 1.75, 0.36, 5.8), "b", "Which cells and clones enter",
           "Three filters, applied before any pair is formed.")
ax.text(3, 82, "1. Remove doublets (f′ ≥ 0.3)", fontsize=9.5, weight="bold", color=INK)
ax.text(3, 77.5, "Fork = where a cell's two strongest molecules on a tape first differ. Per clone × tape the MODAL fork\n"
        "(most carriers, ≥ 3) is the clone's own copy. f′ = share of a cell's tapes whose fork is NOT the modal one.",
        fontsize=7.8, color=MUTED, va="top", linespacing=1.35)
rng = np.random.default_rng(3)
for j, (lab, nf, nc) in enumerate((("cell 1 (keep): f′ = 1/20 = 0.05", 1, 2), ("cell 2 (remove): f′ = 9/20 = 0.45", 9, 2))):
    y = 61 - j * 8.5
    kinds = np.array(["s"] * (20 - nf - nc) + ["c"] * nc + ["f"] * nf)
    rng.shuffle(kinds)
    for i, k in enumerate(kinds):
        fc = {"s": "white", "c": BLUE, "f": RED}[k]
        ax.add_patch(FancyBboxPatch((3 + i * 2.55, y), 2.0, 3.8, boxstyle="round,pad=0,rounding_size=0.3", fc=fc,
                                    ec=FAINT if k == "s" else "none", lw=0.7))
    ax.text(56, y + 1.9, lab, fontsize=8, color=INK, va="center")
ax.text(3, 47.5, "□ one molecule   ", fontsize=7.5, color=MUTED)
ax.add_patch(FancyBboxPatch((17, 47.3), 1.8, 2.6, fc=BLUE, ec="none")); ax.text(19.5, 47.5, "second molecule, the clone's modal fork",
                                                                                 fontsize=7.5, color=MUTED)
ax.add_patch(FancyBboxPatch((56, 47.3), 1.8, 2.6, fc=RED, ec="none")); ax.text(58.5, 47.5, "second molecule, foreign fork",
                                                                                 fontsize=7.5, color=MUTED)
ax.text(3, 39, "2. Clone × tape needs ≥ 20 evaluable cells (n_C ≥ 20)", fontsize=9.5, weight="bold", color=INK)
ax.text(3, 34.5, "Clones = ClonalBC. Smaller clones are not analysed, but their cells stay in the capture\n"
        "(they DONATE and RECEIVE molecules in the null, panel e).", fontsize=7.8, color=MUTED, va="top", linespacing=1.35)
ax.text(3, 21, "3. Well-captured cells: U_cz ≥ 10 UMIs on the tape", fontsize=9.5, weight="bold", color=INK)
ax.text(3, 16.5, "Only these enter the coverages n^wc and the share ψ (a poorly captured cell would miss a\n"
        "copy by chance). All cells, any U, count toward m, the 'at least 3 cells with both' rule.",
        fontsize=7.8, color=MUTED, va="top", linespacing=1.35)

# ---------------- c: the prefix tree
ax = panel(fig, R(0.03, 7.9, 0.33, 6.25), "c", "One clone × one tape: the prefix tree",
           "Every kept molecule of every cell is a path from the root.\nA node = a shared prefix (sites 1..k−1); its children = the "
           "inserts seen at site k.\nTwo children of one node = a SIBLING PAIR at level k.")
node = {"root": (50, 68), "A": (20, 47), "B": (50, 47), "X": (80, 47), "A.C": (10, 24), "A.G": (30, 24), "B.D": (50, 24),
        "X.Y": (80, 24)}
ncol = {"A": BLUE, "B": ORANGE, "X": PURPLE, "A.C": TEAL, "A.G": ROSE, "B.D": ORANGE, "X.Y": PURPLE}
for ch, par in (("A", "root"), ("B", "root"), ("X", "root"), ("A.C", "A"), ("A.G", "A"), ("B.D", "B"), ("X.Y", "X")):
    (x0, y0), (x1, y1) = node[par], node[ch]
    ax.plot([x0, x1], [y0 - 3, y1 + 3], color=FAINT, lw=1.5, zorder=1)
ax.add_patch(Circle(node["root"], 3.4, fc="white", ec=INK, lw=1.2, zorder=2))
ax.text(*node["root"], "∅", ha="center", va="center", fontsize=10, color=INK, zorder=3)
ax.text(node["root"][0] + 5, node["root"][1], "root: nothing shared yet", fontsize=7.8, color=MUTED, va="center")
for k, (x, y) in node.items():
    if k == "root":
        continue
    ax.add_patch(Circle((x, y), 3.6, fc=ncol[k], ec="none", zorder=2))
    ax.text(x, y, k.replace(".", "·"), ha="center", va="center", fontsize=7.6, color="white", weight="bold", zorder=3)
    nall = len(carriers(k)); nwc = len(carriers(k) - LOWU)
    ax.text(x, y - 6.2, f"{nall} cells\n({nwc} well-capt.)", ha="center", va="top", fontsize=6.9, color=INK, linespacing=1.2)
ax.text(96, 47, "level 1\n(site 1)", fontsize=7.5, color=MUTED, ha="right", va="center")
ax.text(96, 24, "level 2\n(site 2)", fontsize=7.5, color=MUTED, ha="right", va="center")
ax.text(3, 5.5, "Pairs here: (A,B), (A,X), (B,X) at level 1; (A·C, A·G) at level 2. B and X have one child each ⇒ no pair.\n"
        "The descent visits EVERY node, at levels 1–6, in every clone × tape.", fontsize=7.8, color=INK, va="center",
        linespacing=1.4)
ax.text(3, 87.5 - 9.2, "", fontsize=1)

# ---------------- d: cells x branches and the pair table
ax = panel(fig, R(0.38, 7.9, 0.59, 6.25), "d", "From the cells to ψ_large: which branches each cell carries",
           "Toy story: the clone inherited TWO copies of this tape (A… and B…); copy A later split into two subclades (A·C, A·G); "
           "X· is another clone's history\npicked up as contamination. ● = the cell's top molecule, ○ = a second molecule. "
           "Grey rows = U_cz < 10 (count toward m only).")
mcols = ["A", "B", "X", "A.C", "A.G"]
x0, dx, ytop, dy = 11, 5.4, 80.5, 3.55
for j, b in enumerate(mcols):
    ax.text(x0 + j * dx, ytop + 3.2, b.replace(".", "·"), ha="center", fontsize=8.5, weight="bold", color=ncol[b])
ax.plot([x0 + 2.5 * dx - 0.2, x0 + 2.5 * dx - 0.2], [ytop + 5, ytop - 20 * dy + 1], color=FAINT, lw=0.8)
for c in range(1, 21):
    y = ytop - (c - 1) * dy
    if c in LOWU:
        ax.add_patch(FancyBboxPatch((3, y - dy / 2 + 0.2), x0 + 4.5 * dx - 1, dy - 0.4, boxstyle="square,pad=0", fc="#e4e3de",
                                    ec="none"))
    ax.text(4, y, f"cell {c}", fontsize=6.6, color=MUTED, va="center")
    for j, b in enumerate(mcols):
        hs = [h for h in HIST[c] if h == b or h.startswith(b + ".")]
        if hs:
            top = TOP[c] in hs
            col = ncol[b]
            ax.scatter([x0 + j * dx], [y], s=52, facecolor=col if top else "white", edgecolor=col, linewidths=1.3, zorder=3)
# pair table
tx = 39.5
hdr = ["pair (level)", "m\n(all)", "m^wc", "n^wc\ng / h", "ψ_small", "ψ_large", "scored?", f"call\n(c = {CUT_TOY})"]
cx = [tx, tx + 14, tx + 19.5, tx + 25, tx + 32.5, tx + 39.5, tx + 46.5, tx + 52.5]
for x, t in zip(cx, hdr):
    ax.text(x, 80, t, fontsize=7.6, color=MUTED, weight="bold", va="center", linespacing=1.15)
story = {("A", "B"): "the two inherited copies", ("A", "X"): "copy A + contamination", ("B", "X"): "copy B + contamination",
         ("A.C", "A.G"): "two subclades of copy A"}
for i, (g, h, k) in enumerate(PAIRS):
    s = PS[(g, h)]
    y = 69 - i * 12.5
    lab = f"({g.replace('.', '·')}, {h.replace('.', '·')})  L{k}"
    ax.text(cx[0], y, lab, fontsize=8.3, color=INK, va="center", weight="bold")
    ax.text(cx[0], y - 3.6, story[(g, h)], fontsize=7, color=MUTED, va="center")
    if s["m"] == 0:
        vals = ["0", "0", f"{s['ng']} / {s['nh']}", "–", "–", "no: never\ntogether", "not a pair"]
        callc = MUTED
    else:
        call = s["scored"] and s["pl"] >= CUT_TOY
        vals = [str(s["m"]), str(s["mwc"]), f"{s['ng']} / {s['nh']}", f"{s['ps']:.2f}", f"{s['pl']:.2f}",
                "yes" if s["scored"] else "no", "COPY" if call else "not a copy"]
        callc = GREEN if call else INK
    for j, v in enumerate(vals):
        ax.text(cx[j + 1], y, v, fontsize=8.3, va="center", linespacing=1.15,
                color=(callc if j == 6 else INK), weight=("bold" if j in (4, 6) else "normal"))
ax.text(tx, 15, "m = cells with molecules on both branches; m^wc, n^wc = the same counts among well-captured cells.\n"
        "ψ_small = m^wc / min(n_g^wc, n_h^wc);  ψ_large = m^wc / max(n_g^wc, n_h^wc).\n"
        "Scored iff the smaller branch has ≥ 5 well-captured cells AND m ≥ 3.\n"
        "ψ_small fails: contamination also scores 0.80 (almost every X cell sits on a common branch).\n"
        "ψ_large asks: what share of the BIG branch's cells also carry the other? Copies → high,\n"
        "contamination → low (≈ its pick-up rate), a lineage split → never together.",
        fontsize=7.8, color=INK, va="center", linespacing=1.45)

# ---------------------------------------------------------------- toy capture: clone C (panels c, d) + small clone D + other cells E
FAM.update({"Z": "#8c8b84", "V": "#8c8b84", "Q": "#8c8b84"})
CELLS = [("C", c) for c in range(1, 21)] + [("D", i) for i in range(1, 5)] + [("E", i) for i in range(1, 37)]
OWN, SEC = {}, {}
for g_, i in CELLS:
    if g_ == "C":
        OWN[(g_, i)] = TOP[i]; SEC[(g_, i)] = [h for h in HIST[i] if h != TOP[i]]
    else:
        OWN[(g_, i)] = "X.Y" if g_ == "D" else ("Z.W" if i <= 12 else "V.U" if i <= 24 else "Q.R"); SEC[(g_, i)] = []
SEC[("D", 3)] = ["A.C"]                                       # clone-C molecule picked up by a clone-D cell
for i in (2, 5, 9, 14, 17, 21, 26, 30, 33, 35):              # X contamination reaches the other cells at ~the rate it reaches C
    SEC[("E", i)].append("X.Y")
for i, h in ((7, "A.C"), (28, "A.C"), (11, "B.D"), (24, "B.D"), (19, "A.G")):
    SEC[("E", i)].append(h)
ABSORBED = {("D", 2): "X.Y"}                                 # landed on a cell whose own molecule IS X.Y: merged, never seen
POOL = sorted([h for k in CELLS for h in SEC[k]], key=lambda h: ("ABXZVQ".index(h[0]), h))
RCAP = len(CELLS)
NTOY = 5000


def null_hist(rng):
    """one null draw: tops stay; every pooled molecule goes to a cell drawn uniformly from all RCAP cells; returns clone C only"""
    rec = rng.integers(RCAP, size=len(POOL))
    Hn = {c: [TOP[c]] for c in range(1, 21)}
    full = {k: [OWN[k]] for k in CELLS}
    for h, r in zip(POOL, rec):
        full[CELLS[r]].append(h)
        if CELLS[r][0] == "C":
            Hn[CELLS[r][1]].append(h)
    return Hn, full


def all_pairs(Hd):
    hs = {h for v in Hd.values() for h in v}
    l1 = sorted({h.split(".")[0] for h in hs})
    out = list(itertools.combinations(l1, 2))
    for p_ in l1:
        out += list(itertools.combinations(sorted({h for h in hs if h.startswith(p_ + ".")}), 2))
    return out


rngT = np.random.default_rng(20261110)
TOYPSI = {(g_, h_): [] for g_, h_, _ in PAIRS}
F_toy = 0.0
for b_ in range(NTOY):
    Hn, _ = null_hist(rngT)
    for a_, c_ in all_pairs(Hn):
        st = pair_stats(a_, c_, Hn)
        if st["scored"]:
            F_toy += st["pl"] >= CUT_TOY - 1e-12
            if (a_, c_) in TOYPSI:
                TOYPSI[(a_, c_)].append(st["pl"])
F_toy /= NTOY
obs_pairs = [(a_, c_) for a_, c_ in all_pairs(HIST) if pair_stats(a_, c_)["scored"]]
obs_above = sum(pair_stats(a_, c_)["pl"] >= CUT_TOY for a_, c_ in obs_pairs)


def lam(branch):
    n = sum(1 for h in POOL if h == branch or h.startswith(branch + "."))
    return n, 1 - (1 - 1 / RCAP) ** n


# ---------------- e: the null, drawn on the toy capture
ax = panel(fig, R(0.03, 14.5, 0.94, 8.35), "e",
           "The contamination null (K5d′): every cell keeps its TOP molecule; EVERY second molecule is moved to a random cell of the capture")
GST = {"C": (BLUE, "-"), "D": (PURPLE, "--"), "E": (GREY, ":")}


def cellxy(j, ybase):
    return 5.0 + (j % 15) * 4.25, ybase - (j // 15) * 7.0


def draw_capture(ax, ybox, title, secs, absorbed=None):
    ax.add_patch(FancyBboxPatch((1.5, ybox), 65, 33, boxstyle="round,pad=0,rounding_size=1.0", fc="white", ec=FAINT, lw=1))
    ax.text(2.3, ybox + 31.6, title, fontsize=8.6, weight="bold", color=INK, va="top")
    for j, k in enumerate(CELLS):
        x, y = cellxy(j, ybox + 24.5)
        col, ls = GST[k[0]]
        ax.scatter([x], [y], s=1250, facecolor="white", edgecolor=col, linewidths=1.3, linestyle=ls, zorder=3)
        mols = [(OWN[k], True)] + [(h, False) for h in secs.get(k, [])]
        n = len(mols)
        for q, (h, top) in enumerate(mols):
            chip(ax, x + (q - (n - 1) / 2) * 0.95, y, h, top, size=80, fs=4.6)
        if absorbed and k in absorbed:
            ax.scatter([x + 0.95], [y], s=80, facecolor=FAM["X"], edgecolor="none", alpha=0.25, zorder=4)
            ax.text(x, y + 2.75, "X merged → unseen", fontsize=5.2, color=RED, ha="center", va="bottom")
        if k[0] == "C":
            ax.text(x, y + 2.75, str(k[1]), fontsize=5.0, color=MUTED, ha="center", va="bottom")


draw_capture(ax, 54.5, "OBSERVED capture (60 cells, one tape): clone C = cells 1–20 of panel d; clone D = 4 cells (too small to analyse); "
             "E = 36 cells of other small clones or no ClonalBC", SEC, ABSORBED)
# the pool
ax.text(2.3, 51.6, f"POOL = every second molecule in the capture, any clone label, analysed or not: {len(POOL)} molecules",
        fontsize=8.2, color=INK, weight="bold", va="center")
for q, h in enumerate(POOL):
    chip(ax, 4.0 + q * 1.75, 47.6, h, False, size=80, fs=4.6)
arrow(ax, 64, 54.3, 64, 49.5, col=INK, lw=1.3)
ax.text(63.3, 52.0, "lift out", fontsize=7, color=INK, va="center", ha="right")
arrow(ax, 64, 46.0, 64, 41.8, col=INK, lw=1.3)
ax.text(63.3, 44.0, "drop each into a cell drawn from all 60, any clone (uniform; sensitivity: ∝ tape UMIs)", fontsize=6.6,
        color=INK, va="center", ha="right")
# one null draw, chosen to be representative for the copy pair
for seed in range(1000):                                          # first seed whose copy-pair psi_large is near the null median
    Hdraw, full = null_hist(np.random.default_rng(seed))
    st_ = pair_stats("A", "B", Hdraw)
    if st_["scored"] and abs(st_["pl"] - np.median(TOYPSI[("A", "B")])) < 0.05:
        break
null_secs = {k: v[1:] for k, v in full.items()}
draw_capture(ax, 8.5, "ONE NULL DRAW: same cells, same top molecules; only the open-ring molecules have moved", null_secs)
ab_obs = pair_stats("A", "B"); ab_null = pair_stats("A", "B", Hdraw)
ax.text(2.3, 4.4,
        f"Copy pair (A, B) in clone C, well-captured cells with both: observed {ab_obs['mwc']} of {max(ab_obs['ng'], ab_obs['nh'])} "
        f"(ψ_large {ab_obs['pl']:.2f}) → this draw {ab_null['mwc']} (ψ_large {ab_null['pl']:.2f}). The B molecules that sat in C's A-cells are "
        f"now spread over all 60 cells; C gets back about its share (20/60).\nX molecules were spread over the capture already, "
        f"so moving them changes little: contamination survives the shuffle, a copy does not. Panel f repeats this {NTOY:,} times.",
        fontsize=7.6, color=INK, va="center", linespacing=1.4)
# why it is built this way
why = [("1  Keep every cell's TOP molecule.",
        "The top is the cell's own history, so the clone's lineage\nskeleton — which branches exist, how many cells sit on\n"
        "each, which cells are well captured — is identical in both\nworlds. Only the EXTRA molecules are randomised."),
       ("2  Move EVERY second molecule, copies included.",
        "We cannot sort copy from contaminant before the test —\nthat is the question. Moving all of them builds a world\n"
        "where no copy can exist, while keeping the full supply\nof extra molecules, branch by branch."),
       ("3  Recipient = any cell of the SAME capture & tape.",
        "Contamination (ambient RNA, missed doublets, barcode\nswaps) happens in the droplet run, blind to lineage —\n"
        "so the clone label is never used. A tape-z molecule can\nonly ever be read as tape z."),
       ("4  Rerun the identical descent and scoring.",
        "The null then pays the same multiple testing (every node\nof every clone × tape) and the same small-count\n"
        "steps (ψ moves in units of 1/n^wc) as the real data."),
       ("5  ⚠ Absorption (found 2026-11-10).",
        "A contaminant identical to the recipient's own molecule\nmerges into it (D cell above) and never reaches the pool:\n"
        "pool ≈ (1 − s) × contamination in flight, s = share of the\ncapture's cells already carrying it. Small in the mice;\n"
        "fix proposed: drop molecules only on cells that could show them.")]
yy = 88
ax.text(69, 91, "Why the null is built this way", fontsize=9.5, weight="bold", color=INK, va="center")
for head, body in why:
    ax.text(69, yy, head, fontsize=8.3, weight="bold", color=(RED if head.startswith("5") else INK), va="top")
    ax.text(70.5, yy - 3.0, body, fontsize=7.4, color=INK, va="top", linespacing=1.32)
    yy -= 3.0 + 3.05 * (body.count("\n") + 1) + 2.6
ax.text(69, 2.0, "solid blue = clone C · dashed purple = clone D · dotted grey = other cells E\n"
        "filled = top molecule · open ring = second molecule · letter = site-1 insert", fontsize=6.6, color=MUTED, linespacing=1.3)

# ---------------- f: what the shuffle does to each kind of pair (toy Monte Carlo)
T4 = 23.25
axp = panel(fig, R(0.03, T4, 0.42, 6.05), "f", f"What the null does to each kind of pair (toy, {NTOY:,} draws)",
            "Each row: ψ_large of that pair in clone C across null draws in which it is SCORED (bars), against the observed value (◆).\n"
            "λ_S = 1 − (1 − 1/R)^{N_S} = chance a cell picks up ≥ 1 of the pool's N_S molecules on the smaller branch S (R = 60 cells).")
axr = fig.add_axes(R(0.155, T4 + 1.25, 0.28, 4.05))
axp.set_zorder(0); axr.set_zorder(1); axr.patch.set_alpha(0)
edges = np.round(np.arange(0, 1.0001, 0.05), 2)
rows = list(PS.keys())
labs = []
for i, (g_, h_) in enumerate(rows):
    base = len(rows) - 1 - i
    st = PS[(g_, h_)]
    v = np.array(TOYPSI[(g_, h_)])
    cnt, _ = np.histogram(v, bins=edges)
    if cnt.max() > 0:
        axr.bar(edges[:-1] + 0.025, 0.8 * cnt / cnt.max(), width=0.045, bottom=base, color=GREY, alpha=0.7, lw=0)
    Sb = h_ if st["nh"] <= st["ng"] else g_
    nS, lS = lam(Sb)
    axr.plot([lS, lS], [base, base + 0.88], color=INK, lw=1.0, ls=(0, (2, 1.5)))
    if st["m"] > 0:
        axr.scatter([st["pl"]], [base + 0.42], marker="D", s=40, color=INK, zorder=5)
    else:
        axr.text(0.01, base + 0.86, "observed: never together", fontsize=6.4, color=INK, va="center")
    frac = len(v) / NTOY
    med = f", median {np.median(v):.2f}" if len(v) else ""
    axr.text(1.0, base + 0.86, f"scored in {100 * frac:.0f}% of draws{med} · S = {Sb.replace('.', '·')}, N_S = {nS}, λ_S = {lS:.2f}",
             fontsize=6.2, color=MUTED, ha="right", va="center")
    labs.append(f"({g_.replace('.', '·')}, {h_.replace('.', '·')})\n{story[(g_, h_)]}")
axr.axvline(CUT_TOY, color=INK, lw=0.9, ls=":")
axr.text(CUT_TOY + 0.01, -0.25, f"toy cut {CUT_TOY}", fontsize=6.6, color=INK)
axr.set_yticks([len(rows) - 1 - i + 0.4 for i in range(len(rows))]); axr.set_yticklabels(labs, fontsize=7.0, color=INK)
axr.set_xlim(0, 1); axr.set_ylim(-0.35, len(rows))
for sp in ("top", "right", "left"):
    axr.spines[sp].set_visible(False)
axr.tick_params(axis="y", length=0); axr.tick_params(axis="x", labelsize=7, colors=MUTED)
axr.set_xlabel("ψ_large", fontsize=7.8, color=INK)
axp.text(1.5, 3.3, f"Reading: the copy falls from {PS[('A', 'B')]['pl']:.2f} to about λ_B (it keeps only C's share of its own B molecules); "
         "contamination pairs stay near λ_X;\nthe lineage split, never together in reality, picks up λ as well. "
         f"Toy F({CUT_TOY}) = {F_toy:.3f} scored null pairs per draw in clone C above the cut, vs {obs_above} observed (the copy).",
         fontsize=6.9, color=INK, va="center", linespacing=1.4)

# ---------------- g: setting the cut (real Mouse3, first run)
d = json.load(open(os.path.join(RES, "k5d_Mouse3.json")))
axp = panel(fig, R(0.47, T4, 0.29, 6.05), "g", "Set the cut (real data: Mouse3, FIRST run)",
            "Count pairs with ψ_large ≥ c, observed vs null. F(c) = null count averaged over the\n"
            "20 draws = expected contamination-only pairs above c. c* = first c with F(c) ≤ 1.\n"
            "⚠ This run's pool held only analysed cells' molecules (~54% strength in Mouse3).")
axf = fig.add_axes(R(0.50, T4 + 1.35, 0.245, 3.95))
axp.set_zorder(0); axf.set_zorder(1); axf.patch.set_alpha(0)
g = np.array(d["grid"]); obs = np.array(d["observed_ge"], float); Fu, FU = np.array(d["F_uniform"]), np.array(d["F_U"])
nz = lambda v: np.where(v > 0, v, np.nan)
axf.plot(g, nz(obs), color=BLUE, lw=2, label="observed pairs")
axf.plot(g, nz(Fu), color=GREY, lw=2, label="F(c): null, uniform")
axf.plot(g, nz(FU), color=ORANGE, lw=2, ls=(0, (4, 2)), label="F_U(c): null, ∝ UMIs")
axf.axhline(1, color=MUTED, lw=0.8, ls=":")
axf.axvline(d["c_star"], color=GREY, lw=1, ls="--"); axf.axvline(d["c_apply"], color=INK, lw=1.2)
axf.text(d["c_star"] - 0.01, 250, f"c* = {d['c_star']}", ha="right", fontsize=7.5, color=MUTED)
axf.text(d["c_apply"] + 0.01, 250, f"c*_U = {d['c_star_U']}\n= c_apply", ha="left", fontsize=7.5, color=INK, va="top")
axf.text(0.97, 1.15, "budget: 1 false pair", fontsize=7, color=MUTED, ha="right")
for t in d["K4_psi_large"]:
    axf.plot([t, t], [0.03, 0.05], color=RED, lw=0.9)
axf.set_yscale("log"); axf.set_xlim(0, 1); axf.set_ylim(0.03, 400)
for sp in ("top", "right"):
    axf.spines[sp].set_visible(False)
axf.tick_params(labelsize=7.5, colors=MUTED)
axf.set_xlabel("ψ_large threshold c", fontsize=8, color=INK); axf.set_ylabel("pairs with ψ_large ≥ c", fontsize=8, color=INK)
axf.legend(fontsize=6.8, frameon=False, loc="lower left")

# ---------------- h: decision
ax = panel(fig, R(0.78, T4, 0.19, 6.05), "h", "Use the calls")
txt = ("c_apply = max(c*, c*_U)\n(the stricter of the two nulls)\n\n"
       "CALL a scored pair a copy\niff ψ_large ≥ c_apply.\n\n"
       f"Mouse3 (first run): {d['observed_called']} of\n{d['observed_scored']} scored pairs; all {d['K4_forks']} K4\n"
       "copy forks (red ticks) above\nthe cut. Suspended until the\nfull-pool rerun (K5d′).\n\n"
       "Next (K5b, not yet run): in that\nclone × tape keep the better-\ncovered branch, blacklist the\nother's molecules ⇒ each cell\n"
       "reports ONE consistent copy.\n\n"
       f"Toy (panel d): keep A ({len(carriers('A'))} cells),\nblacklist B ({len(carriers('B'))} cells).")
ax.text(6, 88, txt, fontsize=8.0, color=INK, va="top", linespacing=1.38)

fig.savefig(FIG, dpi=170, facecolor=SURF)
print("wrote", os.path.abspath(FIG))
for (g_, h_), st in PS.items():
    v = TOYPSI[(g_, h_)]
    print(g_, h_, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in st.items()},
          "null scored %.3f median %s" % (len(v) / NTOY, np.median(v) if v else None))
print("pool", len(POOL), {b: lam(b) for b in ["A", "B", "X", "A.C", "A.G"]})
print("F_toy", F_toy, "obs above", obs_above, "obs pairs", obs_pairs)
print("draw AB", ab_null)
