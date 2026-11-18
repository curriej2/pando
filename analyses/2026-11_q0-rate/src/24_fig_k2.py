"""Q0 Step 1K, K2 teaching figure (Justin's request 2026-11-06): what UMI ownership omega does, and what K2 found.
(a) schematic: reads of one cell x tape grouped by UMI; a second real molecule owns its own UMIs (omega = 1), a PCR/
    sequencing derivative of the top molecule only ever appears as the minority inside the top molecule's UMIs
    (omega = 0) -- yet it passes Park's n_UMI >= 2 filter.
(b) the measured omega distribution on Mouse3 (top, Tier A second, unflagged strongest other row), 20 bins, log y:
    bimodal.  Relabelled 2026-11-10: "unflagged minor" -> "unflagged: strongest other row", with the class
    definitions printed in panel b (labels only; numbers unchanged).
(c) all arms: share of structures at omega < 0.05 / 0.05-0.95 / >= 0.95, per class.
(d) entries whose strongest DIFFERENT-history alternative owns its UMIs (src/25), flagged vs missed by the old flag
    (src/11: >= 3 UMIs, >= 20%).  (Corrected 2026-11-06; the first version counted any own-UMI minor row.)
Reads results/k2_<arm>.json only (aggregates; no barcodes).  Writes figures/q0_step1K2_ownership.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_step1K2_ownership.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
TOPC, SEPC, DERC, MIDC = "#104281", "#2a78d6", "#d9822b", "#bdbcb4"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]
CLS = [("top", "top molecule (baseline)"), ("tierA", "Tier A second copy"), ("flagged", "other flagged second"),
       ("minor", "unflagged: strongest other row")]


def bins3(h):
    n = sum(h)
    return 100 * h[0] / n, 100 * sum(h[1:19]) / n, 100 * sum(h[19:]) / n, n


def panel_a(fig):
    ax = fig.add_axes([0.03, 0.645, 0.94, 0.29]); ax.set_xlim(0, 20); ax.set_ylim(0, 8.2); ax.axis("off")
    # the three structures
    ax.text(0.0, 7.85, "Three structures parsed from one cell × tape A", fontsize=9.5, color=MUTED)
    structs = [("T", "top molecule", ["a1", "a2", "a3"], TOPC, None),
               ("S", "second molecule", ["b1", "a2", "c3"], SEPC, None),
               ("D", "PCR / sequencing copy of T", ["a1", "a2", "a3*"], DERC, 2)]
    for i, (lab, desc, ins, col, err) in enumerate(structs):
        y = 7.1 - i * 0.62
        ax.text(0.0, y, lab, fontsize=10, weight="bold", color=col, va="center")
        for j, s in enumerate(ins):
            ax.add_patch(Rectangle((0.45 + j * 0.62, y - 0.22), 0.55, 0.44, facecolor=col, edgecolor="white",
                                   lw=1.2, hatch="////" if (err is not None and j == err) else None))
            ax.text(0.45 + j * 0.62 + 0.275, y, s, ha="center", va="center", fontsize=7.5, color="white")
        ax.text(2.45, y, desc, fontsize=8.5, color=INK, va="center")
    ax.text(0.0, 5.05, "D differs from T at one insert (a3* = a\nmisread or polymerase error). It is made\n"
            "FROM T's molecules, so it carries T's UMIs.", fontsize=8.2, color=MUTED, va="top")

    # read grid by UMI
    x0, w = 7.0, 1.05
    umis = [("u1", [("T", 5), ("D", 1)]), ("u2", [("T", 4)]), ("u3", [("T", 6), ("D", 1)]), ("u4", [("T", 3)]),
            ("u5", [("S", 4)]), ("u6", [("S", 3)])]
    colmap = {"T": TOPC, "S": SEPC, "D": DERC}
    ax.text(x0 - 0.1, 7.85, "Sequenced reads, grouped by UMI (each square = one read)", fontsize=9.5, color=MUTED)
    yb = 1.55
    for k, (u, stack) in enumerate(umis):
        x = x0 + k * w
        yy = yb
        for s, n in stack:
            for _ in range(n):
                ax.add_patch(Rectangle((x + 0.2, yy), 0.62, 0.62, facecolor=colmap[s], edgecolor=SURF, lw=1.5))
                yy += 0.66
        ax.text(x + 0.51, yb - 0.32, u, ha="center", va="center", fontsize=8.5, color=INK)
        owner = max(stack, key=lambda t: t[1])[0]
        ax.text(x + 0.51, yb - 0.85, f"owner\n{owner}", ha="center", va="center", fontsize=7.8,
                color=colmap[owner], weight="bold")
    ax.annotate("D's lone read inside u1:\nT has 5 reads there,\nso T owns u1", xy=(x0 + 0.51, yb + 5 * 0.66 + 0.31),
                xytext=(x0 - 0.15, 6.85), fontsize=7.8, color=DERC, ha="right", va="center",
                arrowprops=dict(arrowstyle="-", color=DERC, lw=0.9))
    ax.text(x0 + 4 * w + 1.05, 4.75, "S's UMIs hold\nonly S's reads", fontsize=7.8, color=SEPC, ha="center")

    # the arithmetic
    xt = 14.0
    ax.text(xt, 7.85, "Ownership ω = UMIs a structure owns ÷ UMIs it appears in", fontsize=9.5, color=INK,
            weight="bold")
    ax.text(xt, 7.35, "(owner of a UMI = the structure with strictly the most reads in it; ties: no owner)",
            fontsize=7.8, color=MUTED)
    rows = [("", "appears in", "owns", "ω", "Park keeps it?\n(n_UMI ≥ 2)"),
            ("T", "u1 u2 u3 u4  (4)", "4", "1.0", "yes"),
            ("S", "u5 u6  (2)", "2", "1.0", "yes"),
            ("D", "u1 u3  (2)", "0", "0.0", "yes  ← the problem")]
    xs = [xt, xt + 0.5, xt + 3.0, xt + 3.8, xt + 4.5]
    for i, r in enumerate(rows):
        y = 6.55 - i * 0.62
        for j, c in enumerate(r):
            col = INK if i == 0 or j > 0 else colmap[r[0]]
            if i == 3 and j == 4:
                col = DERC
            ax.text(xs[j], y, c, fontsize=8.5 if i else 7.8, color=col if i else MUTED, va="center",
                    weight="bold" if (j == 0 or j == 3) and i else "normal")
    ax.text(xt, 3.55, "Why it separates them. Every UMI is stamped on ONE RNA\nmolecule before PCR. A real molecule "
            "brings its own\nUMIs and dominates them (ω ≈ 1). A copy made during PCR\nor sequencing inherits its "
            "parent's UMI and is always the\nminority inside it (ω ≈ 0).", fontsize=8.2, color=INK, va="top")
    ax.text(xt, 0.95, "A PCR template switch inside the array (K1's blind spot)\nalso inherits T's UMI, so it "
            "lands at ω ≈ 0 too.", fontsize=7.8, color=MUTED, va="top")
    fig.text(0.03, 0.952, "a   UMI ownership ω: does a structure bring its own UMIs, or borrow another molecule's?",
             fontsize=11.5, weight="bold", color=INK)


def panel_b(fig, js):
    d = js["Mouse3"]["classes"]
    edges = np.linspace(0, 1, 21)
    show = [("top", "top molecule (baseline)", TOPC), ("tierA", "Tier A second copy", SEPC),
            ("minor", "unflagged: strongest other row", DERC)]
    fig.text(0.03, 0.585, "b   Mouse3: ω is bimodal, so no threshold has to be tuned", fontsize=11.5, weight="bold",
             color=INK)
    fig.text(0.03, 0.563, "Structures per 0.05-wide ω bin, % of the class (log scale). Mass at 0 = derivative, at 1 = "
             "own molecule; the middle is ≤ 2% in every class.", fontsize=8.5, color=MUTED)
    fig.text(0.03, 0.549, "Classes: top = the winner (most UMIs).  Tier A / other flagged = the strongest edit-distinct "
             "alternative (≥ 2 nt at an in-alphabet site) on an entry the old flag (≥ 3 UMIs, ≥ 20%) flagged.  "
             "Unflagged = on an entry it did not flag,\nthe strongest other clean row of ANY relation to the top "
             "(1-nt variant, prefix, other monomer_num, or an edit-distinct row too weak to flag) — so the two "
             "groups are picked by different rules.", fontsize=8, color=MUTED, va="top")
    for i, (c, lab, col) in enumerate(show):
        h = np.array(d[c]["omega_hist"], float)
        pct = 100 * h / h.sum()
        ax = fig.add_axes([0.06 + i * 0.315, 0.39, 0.26, 0.125])
        ax.bar(edges[:-1], np.maximum(pct, 1e-3), width=0.046, align="edge", color=col, edgecolor=SURF, lw=0.5)
        ax.set_yscale("log"); ax.set_ylim(0.01, 150); ax.set_xlim(-0.02, 1.02)
        ax.set_yticks([0.01, 0.1, 1, 10, 100]); ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
        ax.tick_params(labelsize=8, colors=MUTED)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(FAINT)
        ax.set_xlabel("ownership ω", fontsize=8.5, color=INK)
        if i == 0:
            ax.set_ylabel("% of structures", fontsize=8.5, color=INK)
        lo, mid, hi, n = bins3(d[c]["omega_hist"])
        ax.set_title(f"{lab}  (n = {n:,})", fontsize=9, color=INK, loc="left")
        ax.text(0.5, 60, f"ω < 0.05: {lo:.1f}%   ω ≥ 0.95: {hi:.1f}%", ha="center", fontsize=8, color=INK)


def panel_c(fig, js):
    fig.text(0.03, 0.315, "c   Every arm: second copies own their UMIs; in the mice the unflagged strongest other row does not",
             fontsize=11.5, weight="bold", color=INK)
    fig.text(0.03, 0.293, "Reading rule (set before the run): Tier A median ω ≥ 0.8 ⇒ separate molecules, ≤ 0.2 ⇒ PCR "
             "derivatives; abandon if the top molecules' median ω < 0.8 (not triggered: 1.0 in every arm).",
             fontsize=8.5, color=MUTED)
    ax = fig.add_axes([0.20, 0.035, 0.36, 0.235])
    rows = []
    for a, day in ARMS:
        for c, lab in CLS:
            v = js[a]["classes"].get(c, {})
            if not v.get("omega_hist"):
                continue
            lo, mid, hi, n = bins3(v["omega_hist"])
            rows.append((a, day, lab, lo, mid, hi, n, v["omega_median"]))
    rows = rows[::-1]
    for i, (a, day, lab, lo, mid, hi, n, med) in enumerate(rows):
        ax.barh(i, lo, color=DERC, height=0.72, edgecolor=SURF, lw=1)
        ax.barh(i, mid, left=lo, color=MIDC, height=0.72, edgecolor=SURF, lw=1)
        ax.barh(i, hi, left=lo + mid, color=SEPC, height=0.72, edgecolor=SURF, lw=1)
        ax.text(-1.5, i, f"{a} · d{day} · {lab}", ha="right", va="center", fontsize=7.8, color=INK)
        ax.text(101.5, i, f"{n:,}", ha="left", va="center", fontsize=7.5, color=MUTED)
        ax.text(118, i, f"{med:.1f}", ha="left", va="center", fontsize=7.8, color=INK)
    for i in range(1, len(rows)):
        if rows[i][0] != rows[i - 1][0]:
            ax.axhline(i - 0.5, color=FAINT, lw=0.6)
    ax.text(101.5, len(rows) - 0.2, "structures", fontsize=7.5, color=MUTED, weight="bold")
    ax.text(118, len(rows) - 0.2, "median ω", fontsize=7.5, color=INK, weight="bold")
    ax.set_xlim(0, 100); ax.set_ylim(-0.6, len(rows) + 0.3); ax.set_yticks([])
    ax.set_xlabel("% of structures in the class", fontsize=8.5)
    ax.tick_params(labelsize=8, colors=MUTED)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(FAINT)
    hs = [Patch(color=DERC, label="ω < 0.05  (borrows its UMIs: derivative)"), Patch(color=MIDC, label="0.05–0.95"),
          Patch(color=SEPC, label="ω ≥ 0.95  (owns its UMIs: own molecule)")]
    ax.legend(handles=hs, fontsize=7.8, frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=3,
              handlelength=1.2, columnspacing=1.0)


def panel_d(fig, js):
    """Corrected 2026-11-06 (src/25): counts only alternatives with a DIFFERENT history (edit-distinct from the top);
    the first version counted any own-UMI minor row, most of which share the top's inserts (prefix rows)."""
    fig.text(0.715, 0.268, "d   Different histories winner-take-all discards", fontsize=11.5, weight="bold", color=INK)
    fig.text(0.715, 0.228, "Cell × tape entries whose strongest alternative has a\nDIFFERENT history (≥ 2 nt at a site) and owns "
             "its UMIs\n(ω ≥ 0.95), as % of all entries; hatched = the old flag\n(≥ 3 UMIs, ≥ 20%) missed it.",
             fontsize=8, color=MUTED, va="center")
    ax = fig.add_axes([0.765, 0.035, 0.10, 0.10])
    for i, (a, day) in enumerate(ARMS[::-1]):
        d = json.load(open(os.path.join(RES, f"k2_minor_{a}.json")))
        o, n = d["own_umi_different_histories"], d["entries"]
        kept, missed = 100 * o["flagged"] / n, 100 * o["missed_by_flag"] / n
        ax.barh(i, kept, color=SEPC, height=0.66, edgecolor=SURF, lw=1)
        ax.barh(i, missed, left=kept, color=SURF, height=0.66, edgecolor=SEPC, lw=1, hatch="////")
        ax.text(-0.3, i, f"{a}", ha="right", va="center", fontsize=8, color=INK)
        ax.text(kept + missed + 0.3, i, f"{kept + missed:.1f}% of entries\n{o['missed_pct']:.0f}% of them missed",
                ha="left", va="center", fontsize=7.2, color=INK)
    ax.set_xlim(0, 13); ax.set_ylim(-0.6, len(ARMS) - 0.4); ax.set_yticks([])
    ax.set_xlabel("% of cell × tape entries", fontsize=8)
    ax.tick_params(labelsize=7.5, colors=MUTED)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(FAINT)
    fig.text(0.715, 0.147, "solid = flagged    hatched = missed", fontsize=7.8, color=INK)
    fig.text(0.715, 0.192, "⚠ ω says 'own molecule', not 'own genome': ambient or doublet\nRNA also owns its UMIs. "
             "Origin needs lineage (K3).", fontsize=7.8, color=DERC, va="top")


def main():
    js = {a: json.load(open(os.path.join(RES, f"k2_{a}.json"))) for a, _ in ARMS}
    fig = plt.figure(figsize=(16, 15.5), dpi=200); fig.patch.set_facecolor(SURF)
    panel_a(fig); panel_b(fig, js); panel_c(fig, js); panel_d(fig, js)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
