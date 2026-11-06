"""Q0 Step 1K, K1 figure (Justin's request 2026-11-06): (a) schematic of the spliced-copy (template-switch chimera)
artefact and the in-array hybrid K1 cannot see; (b) K1 results, match rate of second molecules vs the top-molecule
baseline, every arm x class (primary definition: match against ANY clean row of another tape in the same cell;
second molecules with >= 3 inserts).  Reads results/k1_<group>.json only (aggregates); no barcodes.
Writes figures/q0_step1K1_chimeras.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_step1K1_chimeras.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
COL_A, COL_B, SHARED, MONO = "#2a78d6", "#d9822b", "#ecebe4", "#dcdbd3"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
CLS = [("tierA", "Tier A second"), ("flagged", "other flagged second"), ("minor", "unflagged minor")]


def box(ax, x, y, w, txt, fc, tc=INK, h=0.62, fs=8.5, hatch=None):
    ax.add_patch(Rectangle((x, y - h / 2), w, h, facecolor=fc, edgecolor="white", lw=1.5, hatch=hatch))
    ax.text(x + w / 2, y, txt, ha="center", va="center", fontsize=fs, color=tc)
    return x + w


def molecule(ax, y, inserts, bc, umi, bc_col):
    """inserts: list of (label, colour); draws primer, I/M array, shared region, barcode, UMI."""
    x = box(ax, 0.0, y, 0.9, "primer", FAINT, MUTED, fs=7.5)
    for i, (lab, col) in enumerate(inserts):
        x = box(ax, x, y, 0.75, lab, col, "white")
        if i < len(inserts) - 1:
            x = box(ax, x, y, 0.45, "M", MONO, MUTED, fs=7.5)
    xs = x
    x = box(ax, x, y, 3.3, "END · spacer · B4", SHARED, MUTED, fs=8)
    x = box(ax, x, y, 1.35, bc, bc_col, "white")
    x = box(ax, x, y, 0.35, "", "white")
    x = box(ax, x, y, 1.0, umi, "#ffffff", INK, fs=8)
    ax.add_patch(Rectangle((x - 1.0, y - 0.31), 1.0, 0.62, fill=False, edgecolor=FAINT, lw=1))
    return xs


def main():
    js = {a: json.load(open(os.path.join(RES, f"k1_{a}.json"))) for a, _ in ARMS}
    fig = plt.figure(figsize=(16, 12.2), dpi=200); fig.patch.set_facecolor(SURF)

    # ---------------- a: schematic ----------------
    ax = fig.add_axes([0.03, 0.52, 0.94, 0.40]); ax.set_xlim(-0.2, 17.6); ax.set_ylim(-0.4, 6.9); ax.axis("off")
    A = [("a1", COL_A), ("a2", COL_A), ("a3", COL_A)]
    Bm = [("b1", COL_B), ("b2", COL_B), ("b3", COL_B)]
    yA, yB, yC, yH = 6.2, 4.75, 2.85, 0.75
    ax.text(-0.2, yA + 0.55, "Two real RNA molecules in one cell (each stamped with its own UMI before PCR)",
            fontsize=9.5, color=MUTED)
    xsA = molecule(ax, yA, A, "barcode A", "UMI u₁", "#104281")
    xsB = molecule(ax, yB, Bm, "barcode B", "UMI u₂", "#8a4a12")
    ax.text(12.5, yA, "tape A", fontsize=9, color=INK, va="center")
    ax.text(12.5, yB, "tape B", fontsize=9, color=INK, va="center")
    # polymerase path: along B's inserts, jump in the shared region to A
    ax.annotate("", xy=(xsB + 1.4, yB - 0.42), xytext=(0.9, yB - 0.42),
                arrowprops=dict(arrowstyle="-", color=INK, lw=1.4))
    ax.add_patch(FancyArrowPatch((xsB + 1.4, yB - 0.42), (xsA + 1.9, yA - 0.42), connectionstyle="arc3,rad=-0.35",
                                 arrowstyle="-|>", mutation_scale=12, color=INK, lw=1.4))
    ax.annotate("", xy=(xsA + 3.3 + 1.35 + 1.35, yA - 0.42), xytext=(xsA + 1.9, yA - 0.42),
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4))
    ax.text(xsB + 2.25, (yA + yB) / 2 - 0.05, "PCR copy falls off B in the\nshared stretch, resumes on A",
            fontsize=8.5, color=INK, va="center")
    # product
    ax.text(-0.2, yC + 0.55, "What gets sequenced: a SPLICED COPY", fontsize=9.5, color=INK, weight="bold")
    molecule(ax, yC, Bm, "barcode A", "UMI u₁", "#104281")
    ax.text(12.5, yC + 0.12, "parser files it under tape A:\na 'second molecule' whose history is B's",
            fontsize=8.5, color=INK, va="center")
    ax.text(12.5, yC - 0.95, "K1 asks: is this exact history found on\nanother tape in the same cell? (here: yes, B)",
            fontsize=8.5, color=COL_A, va="center", weight="bold")
    ax.text(0.0, yC - 0.85, "Why it would mimic an inherited copy: clone-mates all carry B's history, so they would share\n"
            "the same 'second molecule' on A, and it differs from A's own history from the first insert (δ = 0).",
            fontsize=8, color=MUTED, va="center")
    # hybrid
    ax.text(-0.2, yH + 0.55, "Variant K1 cannot see: switch inside the monomer array (M units are identical on every tape too)",
            fontsize=9.5, color=INK)
    molecule(ax, yH, [("b1", COL_B), ("b2", COL_B), ("a3", COL_A)], "barcode A", "UMI u₁", "#104281")
    ax.text(12.5, yH, "hybrid history: matches no whole tape\n→ K2 instead: it carries u₁, a UMI that A's real\n"
            "molecule also holds, so it loses u₁'s read vote", fontsize=8.5, color=INK, va="center")
    fig.text(0.03, 0.945, "a   The spliced-copy artefact: a PCR template switch in sequence shared by all 166 tapes",
             fontsize=11.5, weight="bold", color=INK)

    # ---------------- b: K1 results ----------------
    ax = fig.add_axes([0.20, 0.06, 0.40, 0.355])
    yt = ax.get_yaxis_transform()
    rows = []
    for a, day in ARMS:
        for c, lab in CLS:
            w = js[a]["classes"].get(c, {}).get("d>=3")
            if not w or not w["S"]["n"]:
                continue
            rows.append((a, day, lab, w["S"]["n"], w["S"]["any"]["M_cell_pct"], w["T"]["any"]["M_cell_pct"],
                         w["excess_pts_any"], w["S"]["any"].get("matched", 0)))
    rows = rows[::-1]
    for i, (a, day, lab, n, s, t, ex, mt) in enumerate(rows):
        ax.plot([min(s, t), max(s, t)], [i, i], color=FAINT, lw=1.2, zorder=1)
        ax.scatter(t, i, s=46, facecolor=SURF, edgecolor=MUTED, lw=1.5, zorder=3)
        ax.scatter(s, i, s=46, color=COL_A, edgecolor=SURF, lw=1, zorder=4)
        ax.text(-0.012, i, f"{a} · d{day} · {lab}", ha="right", va="center", fontsize=8.5, color=INK,
                transform=ax.get_yaxis_transform() if False else ax.transData)
        ax.text(1.14, i, f"{n:,}", ha="right", va="center", fontsize=8, color=MUTED, transform=yt)
        ax.text(1.24, i, f"{mt:,}", ha="right", va="center", fontsize=8, color=MUTED, transform=yt)
        ax.text(1.36, i, f"{ex:+.3f}", ha="right", va="center", fontsize=8.5, color=INK, transform=yt)
    for i in range(1, len(rows)):
        if rows[i][0] != rows[i - 1][0]:
            ax.axhline(i - 0.5, color=FAINT, lw=0.6)
    ax.set_xlim(0, 0.16); ax.set_ylim(-0.7, len(rows) - 0.3); ax.set_yticks([])
    ax.set_xlabel("second molecules matching another tape's history in the same cell (%)", fontsize=9)
    ax.tick_params(labelsize=8)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.text(1.14, len(rows) - 0.3, "tested", ha="right", fontsize=8, color=MUTED, weight="bold", transform=yt)
    ax.text(1.24, len(rows) - 0.3, "matched", ha="right", fontsize=8, color=MUTED, weight="bold", transform=yt)
    ax.text(1.36, len(rows) - 0.3, "excess\n(pts)", ha="right", fontsize=8, color=INK, weight="bold",
            transform=yt)
    ax.scatter([], [], s=46, color=COL_A, label="second molecule (S)")
    ax.scatter([], [], s=46, facecolor=SURF, edgecolor=MUTED, lw=1.5, label="top molecule of the same entries (baseline)")
    ax.legend(fontsize=8, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2)
    fig.text(0.03, 0.495, "b   K1: second molecules almost never carry another tape's history", fontsize=11.5,
             weight="bold", color=INK)
    fig.text(0.03, 0.455, "Reading rule (set before the run): excess = S − baseline; ≥ 5 pts ⇒ spliced copies dominate, "
             "≤ 5 pts ⇒ immaterial.\nThe 5-pt line would sit at x = 5%, about 30× beyond the right edge of this axis.  "
             "Only second molecules with ≥ 3 inserts are tested (chance identity ≈ q³ ≈ 5×10⁻⁶ per tape pair).",
             fontsize=8.5, color=MUTED)
    # side box: Tier A pairs + positive control
    tA = {a: js[a]["classes"]["tierA"]["d>=3"]["S"]["any"] for a in ("Mouse1", "Mouse2", "Mouse3")
          if "tierA" in js[a]["classes"]}
    pairs = {"Mouse1": 146, "Mouse2": 53, "Mouse3": 60}
    lines = ["Tier A (clone, tape) pairs with a majority", "of carriers matching another tape:", ""]
    for a in ("Mouse3", "Mouse1", "Mouse2"):
        lines.append(f"  {a}:  {tA[a].get('tierA_pairs_majority_matched', 0) or 0} of {pairs[a]} pairs")
    lines += ["", "Positive control: every second molecule", "(9,533) and every top molecule on Mouse3 is",
              "found on its own cell and tape by the same", "matching code (100%), so zero is a real zero.",
              "", "Same-cell matches only; matches to a random", "clone-mate or a random same-capture cell",
              "are equally rare (≤ 0.05%)."]
    fig.text(0.78, 0.40, "\n".join(lines), fontsize=8.5, color=INK, va="top", family="DejaVu Sans")
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
