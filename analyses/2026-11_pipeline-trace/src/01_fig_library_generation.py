"""Teaching figure P1: one cell -> one cDNA pool -> three libraries.

A cartoon, not a data figure. Every label is a design fact from the Park et al.
Methods ("Single-cell library preparation and sequencing", "Plasmid design and
cloning") or from Step1a's parser; items marked with a dagger are inferred from
the construct design / standard 10x protocol and are NOT stated in the Methods.
See notes/pipeline_trace.md section 2 and section 11, figure 1.

Usage: python 01_fig_library_generation.py   (writes ../figures/p1_library_generation.png)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, PathPatch, Rectangle
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "p1_library_generation.png")

# reference categorical palette, slots 1-3 (one hue per library, fixed order)
GEX, TAPE, CBC = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
DAG = "†"

LANE_Y = {"gex": 7.35, "tape": 4.85, "cbc": 2.45}   # after the split
BUNDLE_Y = 5.0                                        # before the split


def txt(ax, x, y, s, size=8.5, color=INK, ha="center", va="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **kw)


def box(ax, x0, y0, w, h, edge, fill=SURF, lw=1.6, r=0.08):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fill, ec=edge, lw=lw, zorder=3))


def curve(ax, x0, y0, x1, y1, color, lw=5):
    xm = (x0 + x1) / 2
    p = Path([(x0, y0), (xm, y0), (xm, y1), (x1, y1)],
             [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    ax.add_patch(PathPatch(p, fc="none", ec=color, lw=lw, capstyle="round", zorder=1))


def segbar(ax, x0, y, parts, h=0.22):
    """Draw a segmented molecule [(width, label, colour), ...] left to right."""
    x = x0
    for w, lab, col in parts:
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc=col, ec=SURF, lw=1.5, zorder=4))
        if lab:
            txt(ax, x + w / 2, y, lab, size=6.8, color="white" if col not in (FAINT, SURF) else INK,
                zorder=5)
        x += w
    return x


def transcript(ax, x0, y, kind):
    """Small transcript glyphs inside the cell."""
    if kind == "mrna":
        ax.plot([x0, x0 + 1.45], [y, y], color=GEX, lw=2.2, zorder=4)
        txt(ax, x0 + 1.5, y, "AAAA", size=6.5, color=GEX, ha="left")
        txt(ax, x0, y + 0.22, "endogenous mRNAs (all genes)", size=7, ha="left")
    elif kind == "tape":
        ax.plot([x0, x0 + 0.3], [y, y], color=TAPE, lw=2.2, zorder=4)
        x = segbar(ax, x0 + 0.3, y, [(0.18, "", MUTED)] + [(0.11, "", TAPE)] * 6
                   + [(0.24, "", INK), (0.16, "", MUTED)], h=0.18)
        ax.plot([x, x + 0.15], [y, y], color=TAPE, lw=2.2, zorder=4)
        txt(ax, x + 0.2, y, "AAAA", size=6.5, color=TAPE, ha="left")
        txt(ax, x0, y + 0.24, "mRFP–TAPE transcript ×166 tapes", size=7, ha="left")
        txt(ax, x0, y - 0.27, "R2N │ 6 sites │ TargetBC │ CS1", size=6.3, color=MUTED,
            ha="left")
    elif kind == "cbc":
        ax.plot([x0, x0 + 0.7], [y, y], color=CBC, lw=2.2, zorder=4)
        x = segbar(ax, x0 + 0.7, y, [(0.16, "", MUTED), (0.24, "", INK), (0.16, "", MUTED)], h=0.18)
        ax.plot([x, x + 0.25], [y, y], color=CBC, lw=2.2, zorder=4)
        txt(ax, x + 0.3, y, "AAAA", size=6.5, color=CBC, ha="left")
        txt(ax, x0, y + 0.24, "Puro–Luc–ClonalBC transcript", size=7, ha="left")
        txt(ax, x0, y - 0.27, "R2N │ ClonalBC │ CS1", size=6.3, color=MUTED, ha="left")
    elif kind == "peg":
        ax.plot([x0, x0 + 0.9], [y, y], color=MUTED, lw=1.6, ls=(0, (2, 1.5)), zorder=4)
        txt(ax, x0, y + 0.22, f"pegRNA (U6, Pol III): not captured{DAG}", size=7, color=MUTED,
            ha="left")


def main():
    fig = plt.figure(figsize=(17, 9.6), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 17.1)
    ax.set_ylim(0, 9.6)
    ax.axis("off")
    fig.patch.set_facecolor(SURF)

    txt(ax, 0.25, 9.32, "One cell → one cDNA pool → three libraries", size=15,
        ha="left", weight="bold")
    txt(ax, 0.25, 8.97, "Park et al. single-cell capture. The three read-outs share one cell "
        "barcode, are split by amplicon size, and are sequenced separately.", size=9.5,
        color=MUTED, ha="left")

    heads = [(1.55, "1  One cell"), (4.15, "2  One droplet (GEM)"), (6.45, "3  One cDNA pool"),
             (8.45, "4  Size selection"), (10.75, "5  Library construction"),
             (13.35, "6  Sequencing"), (15.85, "7  Reads per cell")]
    for x, h in heads:
        txt(ax, x, 8.5, h, size=10, weight="bold")

    # ---- the bundle: three read-outs travel together until the size split -------
    for dy, col in ((0.13, GEX), (0.0, TAPE), (-0.13, CBC)):
        ax.plot([2.9, 7.55], [BUNDLE_Y + dy] * 2, color=col, lw=2.4, zorder=1,
                solid_capstyle="round")

    # ---- 1. the cell ----------------------------------------------------------
    ax.add_patch(Ellipse((1.55, 5.0), 3.0, 4.4, fc="white", ec=INK, lw=1.4, zorder=2))
    transcript(ax, 0.47, 6.1, "mrna")
    transcript(ax, 0.47, 5.3, "tape")
    transcript(ax, 0.47, 4.4, "cbc")
    transcript(ax, 0.6, 3.6, "peg")
    txt(ax, 1.55, 2.1, "NCI-H1299 Founder-39\n166 TAPE integrations,\neach a polyadenylated "
        "mRFP transcript\ncarrying a 6-site array + TargetBC", size=7.3, color=MUTED)

    # ---- 2. the GEM ------------------------------------------------------------
    ax.add_patch(Circle((4.15, 5.55), 0.95, fc="#f3f2ee", ec=MUTED, lw=1.2, zorder=2))
    ax.add_patch(Circle((4.15, 5.55), 0.32, fc="#e2e1db", ec=INK, lw=1.0, zorder=3))
    for ang in range(0, 360, 30):
        import math
        a = math.radians(ang)
        ax.plot([4.15 + 0.32 * math.cos(a), 4.15 + 0.6 * math.cos(a)],
                [5.55 + 0.32 * math.sin(a), 5.55 + 0.6 * math.sin(a)], color=INK, lw=0.8,
                zorder=3)
    txt(ax, 4.15, 6.75, "gel bead + lysed cell", size=7.3, color=MUTED)
    txt(ax, 4.15, 4.35, "one bead oligo:", size=7.3, color=MUTED)
    segbar(ax, 3.02, 4.05, [(0.42, "Read1", MUTED), (0.82, "cell BC 16", INK),
                            (0.62, "UMI 12", "#55544f"), (0.4, "dT/CS1", FAINT)])
    txt(ax, 4.15, 3.25, "Reverse transcription stamps\nthe SAME cell barcode on every\n"
        "molecule from this cell, and a\ndifferent UMI on each molecule.\n"
        f"Capture: poly(dT) or CS1{DAG}", size=7.3)

    # ---- 3. the pool -------------------------------------------------------------
    ax.add_patch(FancyBboxPatch((5.75, 4.3), 1.4, 1.75, boxstyle="round,pad=0,rounding_size=0.15",
                                fc="white", ec=INK, lw=1.2, zorder=2))
    for i, (col, n) in enumerate(((GEX, 5), (TAPE, 3), (CBC, 2))):
        for j in range(n):
            y = 5.85 - 0.14 * (i * 3 + j) - 0.08 * i
            ax.plot([5.92 + 0.05 * (j % 2), 6.98 - (0.45 if col != GEX else 0)], [y, y],
                    color=col, lw=1.8, zorder=3)
    txt(ax, 6.45, 3.55, "Break emulsion, pool all\ncells. Amplify with Feature\ncDNA Primer 3 so "
        "the\nRead2N-carrying TAPE and\nClonalBC cDNA co-amplify", size=7.3)

    # ---- 4. the split ------------------------------------------------------------
    curve(ax, 7.55, BUNDLE_Y + 0.13, 9.45, LANE_Y["gex"], GEX)
    ax.plot([7.55, 8.55], [BUNDLE_Y - 0.06] * 2, color=TAPE, lw=5, zorder=1,
            solid_capstyle="round")
    ax.plot([7.55, 8.55], [BUNDLE_Y - 0.06] * 2, color=CBC, lw=1.4, zorder=1, ls=(0, (3, 2)))
    curve(ax, 8.55, BUNDLE_Y - 0.06, 9.45, LANE_Y["tape"], TAPE)
    curve(ax, 8.55, BUNDLE_Y - 0.06, 9.45, LANE_Y["cbc"], CBC)
    txt(ax, 8.05, 7.45, "LONG: transcriptome cDNA", size=7.3, color=GEX)
    txt(ax, 7.5, 4.55, "SHORT:\nbarcode amplicons", size=7.0, color=INK, ha="left")
    ax.add_patch(Circle((8.62, 5.32), 0.17, fc="white", ec=MUTED, lw=1, zorder=4))
    txt(ax, 8.62, 5.32, "?", size=9, color=MUTED, weight="bold", zorder=5)
    txt(ax, 8.45, 1.55, "SPRI size selection (10x v3.1 step 2.3).\nMethods: “separate three "
        "libraries by\namplicon size”. The standard step is a\n2-way split (long vs short)"
        f"{DAG}; how\nTAPE and ClonalBC part (?) is not stated.", size=7.0, color=MUTED)

    # ---- 5. library construction ---------------------------------------------------
    lib = {
        "gex": ("Transcriptome library",
                "fragment → ligate adaptors → index PCR\nDual Index TT\n"
                "fragmented: R2 reads a piece near the 3′ end"),
        "tape": ("TAPE + TargetBC library",
                 "Cell Multiplexing construction;\nPrimeSTAR GXL replaces Amp Mix; index NT\n"
                 f"NOT fragmented: whole array kept{DAG}  ③"),
        "cbc": ("ClonalBC library",
                "CRISPR Screening construction\nDual Index NN\n"
                f"not fragmented{DAG}"),
    }
    cols = {"gex": GEX, "tape": TAPE, "cbc": CBC}
    for k, (title, body) in lib.items():
        y = LANE_Y[k]
        box(ax, 9.5, y - 0.72, 2.55, 1.44, cols[k])
        txt(ax, 10.775, y + 0.45, title, size=8.6, weight="bold")
        txt(ax, 10.775, y - 0.15, body, size=7.0)

    # ---- 6. sequencing --------------------------------------------------------------
    seq = {
        "gex": ("Illumina NovaSeq 6000 / X Plus", "R1/i7/i5/R2 = 28/10/10/90", 90),
        "tape": ("Element AVITI24", "I1/I2/R1/R2 = 10/10/28/260", 260),
        "cbc": ("Illumina NovaSeq", "R1/i7/i5/R2 = 28/10/10/90", 90),
    }
    scale = 1.55 / 290  # plot units per nucleotide, same scale in every lane
    for k, (inst, geom, r2) in seq.items():
        y = LANE_Y[k]
        col = cols[k]
        ax.plot([12.05, 12.3], [y, y], color=col, lw=5, zorder=1)
        box(ax, 12.3, y - 0.72, 2.15, 1.44, col)
        txt(ax, 13.375, y + 0.45, inst, size=8.0, weight="bold")
        txt(ax, 13.375, y + 0.17, geom, size=7.0, color=MUTED)
        x0 = 12.42
        segbar(ax, x0, y - 0.18, [(28 * scale, "", INK)], h=0.16)
        txt(ax, x0 - 0.02, y - 0.42, "R1 28", size=6.3, color=MUTED, ha="left")
        ax.add_patch(Rectangle((x0 + 28 * scale + 0.05, y - 0.26), r2 * scale, 0.16, fc=col,
                               ec=SURF, lw=1, zorder=4))
        txt(ax, x0 + 28 * scale + 0.08 + r2 * scale, y - 0.18, f"R2 {r2}", size=6.6,
            color=INK, ha="left", weight="bold" if r2 == 260 else "normal")
        txt(ax, 13.375, y - 0.55, "R1 = cell BC 16 + UMI 12 · R2 = the insert",
            size=6.0, color=MUTED)

    # ---- 7. depth ----------------------------------------------------------------------
    depth = {"gex": 20000, "tape": 15000, "cbc": 2000}
    dscale = 1.2 / 20000
    for k, d in depth.items():
        y = LANE_Y[k]
        ax.plot([14.45, 14.85], [y, y], color=cols[k], lw=5, zorder=1)
        ax.add_patch(FancyBboxPatch((14.85, y - 0.14), max(d * dscale, 0.06), 0.28,
                                    boxstyle="round,pad=0,rounding_size=0.04", fc=cols[k],
                                    ec="none", zorder=3))
        txt(ax, 14.85 + d * dscale + 0.08, y, f"~{d:,}", size=8.5, ha="left")
    txt(ax, 15.85, 8.15, "median, approximate (Methods)", size=7.0, color=MUTED)
    txt(ax, 15.1, 4.35, "①", size=11, color=TAPE, ha="left")

    # ---- rejoin -------------------------------------------------------------------------
    for k in ("gex", "tape", "cbc"):
        y = LANE_Y[k]
        ax.plot([16.9, 16.95, 16.95], [y, y, 1.32], color=cols[k], lw=1.6, zorder=1)
    box(ax, 9.5, 0.25, 7.5, 1.05, INK, fill="white", lw=1.2)
    txt(ax, 9.65, 1.03, "Rejoined by cell barcode: Cell Ranger v9.0.1, GRCh38 + 2 custom "
        "features (TAPE_TargetBC, Luc_ClonalBC)", size=8.0, ha="left", weight="bold")
    txt(ax, 9.65, 0.56, "Cells are called and QC'd on the TRANSCRIPTOME (Seurat + Scrublet); that "
        "cell list then\nfilters the tape data (Step5 stage 0). The TAPE reads are never aligned: "
        "Step1a parses them as strings.  ②", size=7.3, ha="left")

    # ---- consequences + provenance --------------------------------------------------------
    txt(ax, 0.25, 1.52, "What follows from this design", size=8.8, weight="bold", ha="left")
    txt(ax, 0.25, 0.92,
        "①  Whether a tape is recovered depends on the TAPE library's depth, not the "
        "transcriptome's. Different library, instrument, depth.\n"
        "②  A cell can be deep in GEX and shallow in TAPE, or the reverse. The cell set "
        "is chosen on GEX alone.\n"
        "③  Each insert adds 7 nt (≤42 nt per array), so the TAPE amplicon's length "
        "varies with edit depth. A short-product PCR bias would\n"
        "     under-read deep tapes and bias the edit depth μ̂ down.  "
        "UNTESTED hypothesis.",
        size=7.3, ha="left")
    txt(ax, 0.25, 0.12, f"{DAG} inferred from the construct design, the standard 10x protocol "
        "or Step1a's parser; not stated in the Methods. Everything else: Methods, “Plasmid "
        "design and cloning” and “Single-cell library preparation and sequencing”.",
        size=6.5, color=MUTED, ha="left")

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
