"""Q0 teaching schematic (Justin's request, 2026-11-10): how a sibling pair becomes a copy call (src/28 -> src/35 -> src/38).
Panels a-d and e are a TOY (one clone of 20 cells, letters for 7-nt inserts); every toy count is computed below, not typed.
Panel f is real data (results/k5d_Mouse3.json, aggregates).  Writes figures/q0_k5_method_schematic.png.
"""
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


def carriers(prefix):
    return {c for c, hs in HIST.items() if any(h == prefix or h.startswith(prefix + ".") for h in hs)}


def pair_stats(g, h):
    G, H = carriers(g), carriers(h)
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
fig = plt.figure(figsize=(18, 21.5), dpi=170)
fig.patch.set_facecolor(SURF)
fig.text(0.03, 0.987, "How a pair of branches becomes a copy call (K5a′ descent → K5d null cut)", fontsize=15, weight="bold",
         color=INK, va="top")
fig.text(0.03, 0.969, "Panels a–e are a TOY: one clone of 20 cells on one tape; letters stand for 7-nt inserts. Every toy count is "
         "computed by the script. Panel f is real data (Mouse3).", fontsize=9.5, color=MUTED, va="top")
steps = ["reads → molecules\n(a)", "cells & clones\n(b)", "prefix tree → sibling pairs\n(c)", "pairs → ψ_large\n(d)",
         "contamination null\n(e)", "set the cut\n(f)", "use the calls\n(g)"]
fx = np.linspace(0.05, 0.93, len(steps))
for i, s in enumerate(steps):
    fig.text(fx[i], 0.948, s, ha="center", va="center", fontsize=9.2, color=INK,
             bbox=dict(boxstyle="round,pad=0.45", fc="white", ec=FAINT))
    if i < len(steps) - 1:
        fig.patches.append(FancyArrowPatch((fx[i] + 0.052, 0.948), (fx[i + 1] - 0.052, 0.948), transform=fig.transFigure,
                                           arrowstyle="-|>", mutation_scale=12, color=MUTED, lw=1.1))

# ---------------- a: molecules in one cell x tape
ax = panel(fig, [0.03, 0.655, 0.56, 0.270], "a", "One cell × one tape: which molecules count",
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
ax = panel(fig, [0.61, 0.655, 0.36, 0.270], "b", "Which cells and clones enter",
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
        "(they can RECEIVE molecules in the null, panel e).", fontsize=7.8, color=MUTED, va="top", linespacing=1.35)
ax.text(3, 21, "3. Well-captured cells: U_cz ≥ 10 UMIs on the tape", fontsize=9.5, weight="bold", color=INK)
ax.text(3, 16.5, "Only these enter the coverages n^wc and the share ψ (a poorly captured cell would miss a\n"
        "copy by chance). All cells, any U, count toward m, the 'at least 3 cells with both' rule.",
        fontsize=7.8, color=MUTED, va="top", linespacing=1.35)

# ---------------- c: the prefix tree
ax = panel(fig, [0.03, 0.345, 0.33, 0.290], "c", "One clone × one tape: the prefix tree",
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
ax = panel(fig, [0.38, 0.345, 0.59, 0.290], "d", "From the cells to ψ_large: which branches each cell carries",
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

# ---------------- e: the null
ax = panel(fig, [0.03, 0.035, 0.45, 0.290], "e", "The contamination null: move every second molecule to a random cell",
           "One capture, two clones (C: own history A, with an inherited second copy B; D: own history X). Each cell keeps its TOP\n"
           "molecule (its own history). Every second molecule — contaminants AND genuine second copies — is lifted out and dropped\n"
           "into a cell drawn from ALL cells of the same capture holding that tape (uniformly; sensitivity: ∝ the cell's tape UMIs).\n"
           "Then the whole descent (c, d) is rerun on the shuffled data. 20 draws × 2 recipient rules.")
rng = np.random.default_rng(11)
clones = ["C"] * 7 + ["D"] * 7
cellpos = [(7 + (i % 7) * 5.6, 58 - (i // 7) * 14) for i in range(len(clones))]
tops = {i: ("A" if cl == "C" else "X") for i, cl in enumerate(clones)}
obs_sec = {i: "B" for i, cl in enumerate(clones) if cl == "C" and i not in (2, 5)}   # copy B; cells 2, 5 lost it (dropout)
obs_sec[2] = "X"                                  # one clone-C cell picked up X (contamination from clone D)
obs_sec[9] = "A"                                  # one clone-D cell picked up A (contamination from clone C)
ccol = {"C": BLUE, "D": PURPLE}


def capture(ax, ox, title, sec):
    ax.add_patch(FancyBboxPatch((ox, 23), 43, 50, boxstyle="round,pad=0,rounding_size=1.5", fc="white", ec=FAINT, lw=1))
    ax.text(ox + 1.5, 70.5, title, fontsize=8.5, weight="bold", color=INK, va="top")
    for i, cl in enumerate(clones):
        x, y = cellpos[i]
        x += ox
        ax.scatter([x], [y], s=900, facecolor="white", edgecolor=ccol[cl], linewidths=1.4,
                   linestyle="-" if cl == "C" else "--", zorder=3)
        chip(ax, x - 1.15, y, tops[i], True, size=105, fs=5.6)
        if i in sec:
            chip(ax, x + 1.15, y, sec[i], False, size=105, fs=5.6)
    ax.text(ox + 1.5, 26.5, "solid blue ring = clone C cell; dashed purple = clone D cell\nfilled = top molecule; ring = second molecule",
            fontsize=6.8, color=MUTED, linespacing=1.3)


capture(ax, 3, "observed", obs_sec)
moved = list(obs_sec.values())
recips = rng.choice(len(clones), size=len(moved), replace=True)
null_sec = {}
for mol, r in zip(moved, recips):
    while r in null_sec:
        r = (r + 1) % len(clones)
    null_sec[int(r)] = mol
capture(ax, 54, "one null draw", null_sec)
arrow(ax, 47, 48, 53, 48, col=INK, lw=1.6)
nD_A_obs = sum(1 for i, s in obs_sec.items() if clones[i] == "D" and s == "A")
nD_B_null = sum(1 for i, s in null_sec.items() if clones[i] == "D" and s == "B")
nC_obs = sum(1 for i, s in obs_sec.items() if clones[i] == "C" and s == "B")
nC_null = sum(1 for i, s in null_sec.items() if clones[i] == "C" and s == "B")
ax.text(3, 13, f"Clone C cells carrying both A and B: observed {nC_obs} of 7 → this null draw {nC_null} of 7 (clone D cells holding a B: "
        f"0 → {nD_B_null}).\nThe copy's B molecules are scattered over all clones, so a copy cannot survive the shuffle; "
        "what remains is the co-occurrence\nthat contamination alone produces.\n"
        "The pool is EVERY second molecule in the capture (every cell, analysed clone or not), copies included ⇒ the null is at least as\n"
        "contaminated as reality ⇒ the cut errs high.  ⚠ The 2026-11-10 run moved only analysed cells' molecules (null at 43–99% strength); rerun pending.",
        fontsize=7.8, color=INK, va="center", linespacing=1.45)

# ---------------- f: setting the cut (real Mouse3)
d = json.load(open(os.path.join(RES, "k5d_Mouse3.json")))
axf = fig.add_axes([0.53, 0.075, 0.24, 0.205])
axp = panel(fig, [0.505, 0.035, 0.285, 0.290], "f", "Set the cut (real data: Mouse3, first run)",
            "Count pairs with ψ_large ≥ c, observed vs null. F(c) = null count averaged over the\n"
            "20 draws = expected contamination-only pairs above c. c* = first c with F(c) ≤ 1.\n"
            "⚠ This run's null was diluted (~54% strength in Mouse3); the curves will move.")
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
for s in ("top", "right"):
    axf.spines[s].set_visible(False)
axf.tick_params(labelsize=7.5, colors=MUTED)
axf.set_xlabel("ψ_large threshold c", fontsize=8, color=INK); axf.set_ylabel("pairs with ψ_large ≥ c", fontsize=8, color=INK)
axf.legend(fontsize=6.8, frameon=False, loc="lower left")
axf.text(0.02, 0.06, "", transform=axf.transAxes)

# ---------------- g: decision
ax = panel(fig, [0.81, 0.035, 0.16, 0.290], "g", "Use the calls")
txt = ("c_apply = max(c*, c*_U)\n(the stricter of the two nulls)\n\n"
       "CALL a scored pair a copy\niff ψ_large ≥ c_apply.\n\n"
       f"Mouse3: {d['observed_called']} of {d['observed_scored']}\nscored pairs; all {d['K4_forks']} K4\n"
       "copy forks (red ticks)\nabove the cut.\n\n"
       "Next (K5b, not yet run):\nin that clone × tape keep the\nbetter-covered branch and\nblacklist the other's molecules\n"
       "⇒ each cell reports ONE\nconsistent copy.\n\n"
       f"Toy (panel d): keep A\n({len(carriers('A'))} cells), blacklist B\n({len(carriers('B'))} cells).")
ax.text(6, 88, txt, fontsize=8.2, color=INK, va="top", linespacing=1.4)

fig.savefig(FIG, dpi=170, facecolor=SURF)
print("wrote", os.path.abspath(FIG))
for (g_, h_), s in PS.items():
    print(g_, h_, s)
print({k: (len(carriers(k)), len(carriers(k) - LOWU)) for k in ["A", "B", "X", "A.C", "A.G", "B.D", "X.Y"]})
print("obs C both", nC_obs, "null", nC_null)
