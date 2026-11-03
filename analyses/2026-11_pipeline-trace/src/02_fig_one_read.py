"""Teaching figure P2: one TAPE read, and what Step1a makes of it.

Panel A draws a synthetic TAPE R2 to scale, built from Step1a's own constants plus the
array-end spacer seen in the repo's public demo (demo/tree_input/*/chars.csv, one
integration). Panel C runs PARK'S OWN parser (Step1a.process_chunk, imported unmodified;
pysam is stubbed because no BAM is opened) on five synthetic reads and prints what it
returns. Nothing from Jihye Park's data directory is read.

Usage: python 02_fig_one_read.py   (writes ../figures/p2_one_read.png)
"""
import importlib.util
import itertools
import os
import sys
import types

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "p2_one_read.png")
STEP1A = "/data1/choij10/justin/tools/lung-xenograft-lineage/Step1a_tape_from_BAM_pipeline.py"

TAPE, INK, MUTED, SURF = "#eb6834", "#2b2b29", "#6f6e68", "#fcfcfb"
MONO, KEY, FLANK, ANCH, SPAC, REST = "#f7c8b4", "#7a2e10", "#b9b8b0", "#55544f", "#dcdbd4", "#eeede8"
MONOFONT = "DejaVu Sans Mono"

SPACER = "AAGAGCTCGCTGTA"      # array end -> TargetBC anchor, from the public demo
R2_LEN = 260


def load_step1a():
    sys.modules.setdefault("pysam", types.ModuleType("pysam"))
    try:
        import tqdm  # noqa: F401
    except ImportError:
        m = types.ModuleType("tqdm")
        m.tqdm = lambda x, **k: x
        sys.modules["tqdm"] = m
    spec = importlib.util.spec_from_file_location("step1a", STEP1A)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S1A = load_step1a()
TBC = "ACGTACGTAC"   # placeholder TargetBC


def build(inserts, nsites=6, mend=None):
    """Synthetic R2: leading G + left flank (key + monomer 1), sites separated by
    monomers, array end, spacer, TargetBC anchor + barcode, right flank."""
    mend = S1A.MONOMER_END if mend is None else mend
    seg = [("G", "G", FLANK), ("CGGCCGC", "flank", FLANK), ("GGA", "key", KEY),
           (S1A.MONOMER, "monomer 1", MONO)]
    for i in range(nsites):
        if i < len(inserts) and inserts[i]:
            seg += [(inserts[i][:4], f"sym{i + 1}", TAPE), (inserts[i][4:], "key", KEY)]
        else:
            seg += [("", f"empty{i + 1}", None)]
        if i < nsites - 1:
            seg += [(S1A.MONOMER, f"monomer {i + 2}", MONO)]
    seg += [(mend, "array end", ANCH), (SPACER, "spacer", SPAC), (S1A.B4_TARGETBC, "anchor", ANCH),
            (TBC, "TargetBC", INK), (S1A.TARGET_REND, "flank", FLANK)]
    seq = "".join(s for s, _, _ in seg)
    return seg, seq + "A" * max(0, R2_LEN - len(seq))


def parse(seq):
    d = S1A.process_chunk([{"seq": seq, "cell": "C", "umi": "U"}])
    ((tbc, sites, mnum), rec), = d["C"].items()
    return tbc, sites, mnum, rec["note"]


def txt(ax, x, y, s, size=8.5, color=INK, ha="center", va="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **kw)


def bracket(ax, x0, x1, y, label, up=True, color=INK, size=7.5):
    d = 0.12 if up else -0.12
    ax.plot([x0, x0, x1, x1], [y, y + d, y + d, y], color=color, lw=1.0)
    xl, ha = ((x0 + x1) / 2, "center") if (x0 + x1) / 2 > 2.5 else (x0, "left")
    txt(ax, xl, y + d * 2.6, label, size=size, color=color, ha=ha,
        va="bottom" if up else "top")


def main():
    fig = plt.figure(figsize=(17, 10.4), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 17)
    ax.set_ylim(0, 10.4)
    ax.axis("off")
    fig.patch.set_facecolor(SURF)

    txt(ax, 0.25, 10.12, "One TAPE read, and what Step1a makes of it", size=15, ha="left",
        weight="bold")
    txt(ax, 0.25, 9.78, "A: a synthetic R2 for a tape with 3 edits, to scale (1 nt = 1 unit of "
        "the ruler).   B: the parse, step by step.   C: Park's own parser run on five reads.",
        size=9.5, color=MUTED, ha="left")

    # ---------------- A: the read to scale ----------------
    ins3 = ["ACGTGGA", "TTCAGGA", "GGCAGGA"]
    seg, seq = build(ins3)
    x0, sc, y, h = 0.6, 15.8 / R2_LEN, 7.55, 0.42
    txt(ax, 0.25, 9.35, "A", size=13, weight="bold", ha="left")
    pos, spans = 0, {}
    for s, lab, col in seg:
        if not s:   # an empty site: mark the junction
            xx = x0 + pos * sc
            ax.plot([xx, xx], [y - h / 2 - 0.1, y + h / 2 + 0.1], color=TAPE, lw=1.2, ls=":")
            txt(ax, xx, y + h / 2 + 0.22, "site " + lab[-1] + "\nempty", size=6.5, color=TAPE)
            continue
        ax.add_patch(Rectangle((x0 + pos * sc, y - h / 2), len(s) * sc, h, fc=col, ec=SURF,
                               lw=0.8, zorder=3))
        spans.setdefault(lab, []).append((pos, pos + len(s)))
        pos += len(s)
    end_cassette = pos
    ax.add_patch(Rectangle((x0 + pos * sc, y - h / 2), (R2_LEN - pos) * sc, h, fc=REST,
                           ec=SURF, lw=0.8, zorder=3))
    txt(ax, x0 + (pos + R2_LEN) / 2 * sc, y, "past the cassette: unused", size=6.8, color=MUTED)
    # site labels over the filled sites
    for i in range(3):
        a, _ = spans[f"sym{i + 1}"][0]
        txt(ax, x0 + (a + 3.5) * sc, y + h / 2 + 0.22, f"site {i + 1}\n{ins3[i][:4]}·GGA",
            size=6.5, color=TAPE, family=MONOFONT)
    # ruler
    for t in range(0, R2_LEN + 1, 20):
        xx = x0 + t * sc
        ax.plot([xx, xx], [y - h / 2 - 0.05, y - h / 2 - 0.13], color=MUTED, lw=0.7)
        txt(ax, xx, y - h / 2 - 0.25, str(t), size=6.3, color=MUTED)
    txt(ax, x0 + R2_LEN * sc + 0.15, y - h / 2 - 0.25, "nt", size=6.3, color=MUTED, ha="left")

    # Cell Ranger's custom-feature pattern, above
    bracket(ax, x0, x0 + 20 * sc, y + h / 2 + 0.75,
            "Cell Ranger: R2 must START with GCGGCCGCGGATGA + TGGTGA\n→ fx:Z:TAPE_TargetBC "
            "(one 'feature' for all 166 tapes)", size=6.8)
    # legend of element types, above right
    lx = 5.2
    for col, lab in ((FLANK, "flank"), (KEY, "key GGA"), (MONO, "monomer (14 nt, carries a PAM)"),
                     (TAPE, "symbol NNNN"), (ANCH, "anchor"), (INK, "TargetBC (10 nt)")):
        ax.add_patch(Rectangle((lx, 9.18), 0.22, 0.16, fc=col, ec="none"))
        txt(ax, lx + 0.28, 9.26, lab, size=7, ha="left")
        lx += 0.55 + len(lab) * 0.085

    # Step1a cuts, below
    yb = y - h / 2 - 0.55
    def sp(lab, k=0):
        return spans[lab][k]
    a_fend, b_fend = 0, sp("monomer 1")[1]
    bracket(ax, x0 + (a_fend + 1) * sc, x0 + b_fend * sc, yb, "① cut at left flank\n(key + monomer 1)",
            up=False, size=6.8)
    a_arr, b_arr = b_fend, sp("array end")[0]
    bracket(ax, x0 + a_arr * sc, x0 + b_arr * sc, yb,
            "④ split on every ≤2-mismatch copy of the monomer → Site1…Site6", up=False,
            size=6.8)
    a, b = sp("array end")
    bracket(ax, x0 + a * sc, x0 + b * sc, yb - 0.75, "③ trim here\n(array end)", up=False,
            size=6.8)
    a, b = sp("TargetBC")
    bracket(ax, x0 + sp("anchor")[0] * sc, x0 + b * sc, yb, "② TargetBC = 10 nt\nafter CATGCCCAAA",
            up=False, size=6.8)
    a, b = sp("flank", 1)
    bracket(ax, x0 + a * sc, x0 + b * sc, yb - 0.75, "① cut at\nright flank", up=False, size=6.8)
    a, b = sp("spacer")
    txt(ax, x0 + (a + b) / 2 * sc, y + h / 2 + 0.22, "spacer†", size=6.5, color=MUTED)

    # read-length arithmetic
    seg0, _ = build([])
    seg6, _ = build(["ACGTGGA"] * 6)
    L0 = sum(len(s) for s, _, _ in seg0)
    L6 = sum(len(s) for s, _, _ in seg6)
    for L, lab in ((L0, f"unedited read ends at {L0}"), (L6, f"6 edits: ends at {L6}")):
        xx = x0 + L * sc
        ax.plot([xx, xx], [y + h / 2 + 0.55, y + h / 2 + 0.95], color=INK, lw=1.0)
        txt(ax, xx, y + h / 2 + 1.05, lab, size=6.8, va="bottom")
    txt(ax, 14.3, 6.55, f"R2 = {R2_LEN} covers a fully edited 6-site "
        f"array\n(right flank at nt {L6}) with {R2_LEN - L6} nt to spare", size=7.4, ha="center",
        weight="bold")

    # ---------------- B: the parse, step by step ----------------
    txt(ax, 0.25, 5.25, "B", size=13, weight="bold", ha="left")
    steps = [
        ("①", "tape = seq.split(LEFT_FLANK)[1].split(RIGHT_FLANK)[0]",
         "no left flank → read discarded"),
        ("②", "TargetBC = tape.split('CATGCCCAAA')[1]",
         "anchor missing → note B4_TARGETBC; ≠10 nt → TARGETBC_LEN"),
        ("③", "tape = tape[:tape.find(ARRAY_END)]",
         "array end missing → NOT trimmed, note MONOMER_END"),
        ("④", "hits = every 14-mer within 2 mismatches of the monomer",
         "pieces = re.split(hits); Site1..6 = pieces, padded with ''"),
        ("", "monomer_num = len(hits) + 1",
         "no hit at all → Sites = NA×6, monomer_num = 1"),
        ("⑤", "count distinct UMIs per (cell, TargetBC, Sites, monomer_num)",
         "keep if n_UMI ≥ 2  →  one row of {sample}_TAPE_raw.csv"),
    ]
    yy = 4.85
    for num, code, what in steps:
        txt(ax, 0.3, yy, num, size=9.5, ha="left")
        txt(ax, 0.6, yy + 0.1, code, size=7.3, ha="left", family=MONOFONT)
        txt(ax, 0.6, yy - 0.17, what, size=7.0, color=MUTED, ha="left")
        yy -= 0.62
    txt(ax, 0.3, 0.95, "Step1a ignores the alignment entirely. The BAM is only a container for "
        "corrected cell barcodes (CB),\nUMIs (UB) and the fx tag. Every quantity in the edit "
        "table comes out of the string operations above.", size=7.2, ha="left")

    # ---------------- C: Park's parser on five reads ----------------
    txt(ax, 7.55, 5.25, "C", size=13, weight="bold", ha="left")
    txt(ax, 7.95, 5.25, "Step1a.process_chunk, imported unmodified, on synthetic reads", size=8.5,
        ha="left", color=MUTED)
    cases = [
        ("unedited, 6-site array", build([])[1], "captured, unedited (depth 0)"),
        ("3 edits", build(ins3)[1], "the normal case"),
        ("3 edits, array end missing 1 nt", build(ins3, mend=S1A.MONOMER_END[1:])[1],
         "Site6 = 51 nt of constant junk"),
        ("unedited, 4-site array†", build([], nsites=4)[1],
         "looks like 6 empty sites; 5-6 can never fill"),
        ("1 edit, 1-site array†", build(["ACGTGGA"], nsites=1)[1],
         "the 'unparsed' NA row"),
    ]
    cols_x = [7.6, 10.2, 13.55, 14.75]
    hy = 4.82
    for x, hname in zip(cols_x, ["read", "Site1 … Site6", "monomer_num", "note → reads as"]):
        txt(ax, x, hy, hname, size=7.8, ha="left", weight="bold")
    ax.plot([7.6, 16.85], [hy - 0.17, hy - 0.17], color=MUTED, lw=0.6)
    yy = hy - 0.52
    for lab, sq, meaning in cases:
        tbc, sites, mnum, note = parse(sq)
        assert tbc == TBC or note, (lab, tbc)
        shown = []
        for s in sites:
            if s == "":
                shown.append("·")
            elif len(s) > 9:
                shown.append(s[:5] + f"…({len(s)})")
            else:
                shown.append(s)
        txt(ax, cols_x[0], yy, lab, size=7.3, ha="left")
        txt(ax, cols_x[1], yy, " ".join(shown), size=6.6, ha="left", family=MONOFONT)
        txt(ax, cols_x[2] + 0.35, yy, str(mnum), size=8, ha="center", family=MONOFONT,
            weight="bold" if mnum != 6 else "normal")
        txt(ax, cols_x[3], yy + 0.1, note or "—", size=6.6, ha="left", family=MONOFONT,
            color=MUTED)
        txt(ax, cols_x[3], yy - 0.15, meaning, size=6.8, ha="left")
        yy -= 0.62
    txt(ax, 7.6, yy + 0.18, "· = empty string (\"\").  After Step5's pivot, rows 1, 4 and 5, "
        "and every tape with no row at all, all become \"None\".", size=6.8, ha="left",
        color=MUTED)

    # exhaustive over-split check, run here so the figure states what was computed
    ok = True
    for sym in map("".join, itertools.product("ACGT", repeat=4)):
        for p in range(6):
            ins = ["ACGTGGA"] * p + [sym + "GGA"]
            _, sites, mnum, _ = parse(build(ins)[1])
            ok &= (mnum == 6 and sites[p] == sym + "GGA")
    box_y = 0.35
    ax.add_patch(FancyBboxPatch((7.6, box_y), 9.25, 0.95, boxstyle="round,pad=0,rounding_size=0.06",
                                fc="white", ec=INK, lw=1.0))
    verdict = ("never over-counts" if ok else "DOES over-count")
    txt(ax, 7.75, box_y + 0.66, f"Checked: on a clean 6-site array the sliding window {verdict}.",
        size=7.8, ha="left", weight="bold")
    txt(ax, 7.75, box_y + 0.3, "All 256 symbols × 6 site positions: monomer_num = 6 and the site "
        "is returned intact. A 14-nt window can touch at most one\ninsert, so this is exhaustive for "
        "clean reads. monomer_num ≠ 6 needs an array that is not the 6-site design, or a "
        "damaged read.", size=6.9, ha="left")

    txt(ax, 0.25, 0.12, "† spacer taken from the repo's public demo (one integration); "
        "the 4- and 1-site arrays are hypothetical constructs, drawn to show what the parser "
        "would return. The constants (flanks, key, monomer, array end, anchor) are Step1a's own.",
        size=6.5, color=MUTED, ha="left")

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT), "| clean-array over-split check:", ok,
          "| read ends:", L0, L6)


if __name__ == "__main__":
    main()
