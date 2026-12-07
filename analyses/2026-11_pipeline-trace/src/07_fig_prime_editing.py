"""Teaching figure P6: how prime editing writes one symbol to one TAPE site.

A cartoon, not a data figure. No inputs, no fitted numbers.

Sources, panel by panel:
  (a) components          notes/sciphy_notes.md section 0.1 (table of pegRNA parts)
  (b) write cycle 1-4     notes/sciphy_notes.md section 0.1 ("Write cycle", Typewriter Fig 1b)
  (c) carriage return     notes/sciphy_notes.md section 0.2 (sequence arithmetic, key vs PAM)
  (d) heteroduplex fates  section 0.1 step 5 states MMR resolution in one line; the three-way
                          split and the replication/segregation consequence are STANDARD prime
                          editing biology but are NOT spelled out in our notes, and the DNA
                          Typewriter paper is not in refs/.  Marked (dagger) in the figure.

Park's construct inserts NNNN + GGA = 7 nt (4-nt symbol, M = 4^4 = 256, plus the 3-nt key),
from the plasmid name PB-U6-pegRNA-NNNNGGA-EF1a-mRFP-TAPE-TargetBC.  Section 0.2 works the
TAPE-1 example with a 2-nt symbol (NN + GGA = 5 nt); same monomer, same key, wider barcode.

Usage: python 07_fig_prime_editing.py   (writes ../figures/p6_prime_editing.png)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.path import Path
from matplotlib.patches import PathPatch

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "p6_prime_editing.png")

# palette: one hue per sequence element, fixed across every panel
KEY = "#1baf7a"      # the 3-nt key GGA
MONO = "#2a78d6"     # the 14-nt monomer TGATGGTGAGCACG
SYMB = "#eb6834"     # the 4-nt symbol barcode NNNN
PAM = "#8b5cc7"      # the TGG read by the Cas9 protein
DEAD = "#b9b8b2"     # a destroyed / inactive site
RNA = "#d4a017"      # pegRNA
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
DAG = "†"

MONOMER = "TGATGGTGAGCACG"      # 14 bp
K = "GGA"                        # 3 bp key
SYM = "NNNN"                     # 4 bp symbol barcode (Park); TAPE-1 uses NN

# --- the sequence arithmetic the figure asserts (section 0.2), checked at build time.
#     Panels b/c index into these strings by position, so a wrong slice would be silent.
_BEFORE = K + MONOMER * 3                      # key | m1 | m2 | m3
_AFTER = K + MONOMER + SYM + K + MONOMER * 2   # key | m1 | NNNN | GGA | m2 | m3
assert len(MONOMER) == 14 and len(K) == 3 and MONOMER[3:6] == "TGG"
assert _BEFORE[0:20] == "GGATGATGGTGAGCACGTGA", "site 1 protospacer"   # ACTIVE
assert _BEFORE[20:23] == "TGG", "site 1 PAM"
assert _BEFORE[14:34] == "ACGTGATGGTGAGCACGTGA", "site 2 protospacer"  # INACTIVE: ACG, not GGA
assert _BEFORE[14:17] == "ACG" and _BEFORE[14:17] != K
assert _AFTER[21:41] == _BEFORE[0:20], "new protospacer must be byte-for-byte the old one"
assert _AFTER[41:44] == "TGG", "new PAM"
assert _AFTER[7:27] == "GGTGAGCACGNNNNGGATGA", "destroyed old protospacer"


# ----------------------------------------------------------------- primitives
def txt(ax, x, y, s, size=8.5, color=INK, ha="center", va="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **kw)


def box(ax, x0, y0, w, h, edge, fill=SURF, lw=1.5, r=0.06, z=3, ls="-"):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h,
                                boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fill, ec=edge, lw=lw, zorder=z, linestyle=ls))


def arrow(ax, x0, y0, x1, y1, color=MUTED, lw=1.8, z=2, style="-|>", ms=9):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style,
                                 mutation_scale=ms, color=color, lw=lw, zorder=z,
                                 shrinkA=0, shrinkB=0))


def seq(ax, x0, y, blocks, cw=0.165, h=0.30, size=7.0, edge=SURF, alpha=1.0):
    """Draw a run of sequence as coloured per-base cells.

    blocks = [(string, facecolour, textcolour_or_None), ...]; returns the right edge.
    """
    x = x0
    for s, fc, tc in blocks:
        for ch in s:
            ax.add_patch(Rectangle((x, y - h / 2), cw, h, fc=fc, ec=edge, lw=0.5,
                                   zorder=4, alpha=alpha))
            txt(ax, x + cw / 2, y, ch, size=size, zorder=5,
                color=tc if tc else "white", family="monospace")
            x += cw
    return x


def strand(ax, x0, x1, y, color=INK, lw=1.4, z=2):
    ax.plot([x0, x1], [y, y], color=color, lw=lw, zorder=z, solid_capstyle="butt")


def brace(ax, x0, x1, y, label, color=MUTED, size=7.2, down=True, pad=0.10):
    """A flat span marker with a centred label."""
    d = -1 if down else 1
    ax.plot([x0, x0, x1, x1], [y, y + d * pad, y + d * pad, y],
            color=color, lw=1.0, zorder=3)
    txt(ax, (x0 + x1) / 2, y + d * (pad + 0.14), label, size=size, color=color, zorder=3)


def panel_tag(ax, letter, title, x=-0.02, y=1.0):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13.5, fontweight="bold",
            color=INK, ha="right", va="top")
    ax.text(x + 0.030, y, title, transform=ax.transAxes, fontsize=11.5,
            color=INK, ha="left", va="top")


def blank(ax, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.axis("off")


# ------------------------------------------------------------------- panel a
def panel_a(ax):
    blank(ax, (0, 10), (0, 2.75))
    panel_tag(ax, "a", "The components: a generic machine, and a pegRNA that carries the message")

    # --- the editor protein
    box(ax, 0.25, 1.05, 3.05, 0.95, MUTED, fill="#eef3fa", lw=1.8, r=0.12)
    txt(ax, 1.775, 1.84, "PEmax  (the machine)", size=9.2, color=INK)
    box(ax, 0.48, 1.22, 1.30, 0.44, MONO, fill="white", lw=1.4)
    txt(ax, 1.13, 1.52, "Cas9 H840A", size=7.4, color=MONO)
    txt(ax, 1.13, 1.34, "nickase", size=6.8, color=MUTED)
    box(ax, 1.92, 1.22, 1.22, 0.44, RNA, fill="white", lw=1.4)
    txt(ax, 2.53, 1.52, "M-MLV RT", size=7.4, color="#9c7612")
    txt(ax, 2.53, 1.34, "reverse transcr.", size=6.4, color=MUTED)
    txt(ax, 1.775, 0.84, "nickase, NOT nuclease", size=7.6, color=INK, style="italic")
    txt(ax, 1.775, 0.62, "no double-strand break $\\Rightarrow$ no NHEJ, no", size=6.9, color=MUTED)
    txt(ax, 1.775, 0.44, "deletion between sites, no tape excision", size=6.9, color=MUTED)

    box(ax, 0.25, 0.02, 3.05, 0.32, DEAD, fill="#f6f6f4", lw=1.2, r=0.08)
    txt(ax, 1.775, 0.18, "+ hMLH1dn  —  suppresses mismatch repair  ($\\approx$3$\\times$ boost)",
        size=7.0, color=MUTED)

    # --- the pegRNA
    px = 4.15
    txt(ax, px, 2.30, "pegRNA  (the symbol)", size=9.2, color=INK, ha="left")
    widths = [(1.55, "spacer\n20 nt", RNA), (1.05, "scaffold", "#c8a44a"),
              (0.95, "PBS", "#d98f2b"), (1.55, "RTT", SYMB)]
    x = px
    for w, lab, col in widths:
        ax.add_patch(FancyBboxPatch((x, 1.62), w, 0.46,
                                    boxstyle="round,pad=0,rounding_size=0.05",
                                    fc=col, ec="white", lw=1.6, zorder=4))
        txt(ax, x + w / 2, 1.85, lab, size=7.0, color="white", zorder=5)
        x += w
    txt(ax, px - 0.05, 1.85, "5'", size=7.5, color=MUTED, ha="right")
    txt(ax, x + 0.05, 1.85, "3'", size=7.5, color=MUTED, ha="left")

    roles = [(px + 0.775, "specifies WHERE\nCas9n nicks"),
             (px + 1.55 + 0.525, "binds\nCas9"),
             (px + 2.60 + 0.475, "anneals the\nnicked 3' end"),
             (px + 3.55 + 0.775, "encodes WHAT\nIS WRITTEN")]
    for cx, lab in roles:
        ax.plot([cx, cx], [1.60, 1.42], color=FAINT, lw=1.0, zorder=2)
        txt(ax, cx, 1.22, lab, size=6.8, color=MUTED, zorder=3)

    box(ax, px, 0.30, 5.55, 0.60, SYMB, fill="#fdf3ee", lw=1.5, r=0.10)
    txt(ax, px + 2.775, 0.70,
        "Every Typewriter pegRNA shares the SAME 20-nt spacer and differs only in its RTT.",
        size=7.6, color=INK)
    txt(ax, px + 2.775, 0.48,
        "$\\Rightarrow$ the symbol is a property of the writer, not of the address.",
        size=7.6, color=SYMB)


# ------------------------------------------------------------------- panel b
def panel_b(ax):
    blank(ax, (0, 10), (0.42, 9.10))
    panel_tag(ax, "b", "The write cycle: four steps, at one site")

    cw, x0 = 0.150, 0.55
    # top (PAM-containing) strand: key + monomer1 + monomer2
    base = [(K, KEY, None), (MONOMER, MONO, None),
            (MONOMER[:3], MONO, None), (MONOMER[3:6], PAM, None),
            (MONOMER[6:], MONO, None)]
    width = cw * (3 + 14 + 14)
    xr = x0 + width
    nick_x = x0 + cw * 17          # the monomer1 / monomer2 junction

    def dna(y, blocks, bottom_gap=None, label_53=True):
        seq(ax, x0, y, blocks, cw=cw)
        if label_53:
            txt(ax, x0 - 0.12, y, "5'", size=6.8, color=MUTED, ha="right")
            txt(ax, xr + 0.12, y, "3'", size=6.8, color=MUTED, ha="left")

    rows = [7.95, 5.85, 3.70, 1.45]

    # ---- step 1: R-loop and nick
    y = rows[0]
    dna(y, base)
    strand(ax, x0, xr, y - 0.40)
    txt(ax, x0 - 0.12, y - 0.40, "3'", size=6.8, color=MUTED, ha="right")
    brace(ax, x0, x0 + cw * 20, y + 0.18, "20-bp protospacer", color=MUTED, down=False)
    brace(ax, x0 + cw * 20, x0 + cw * 23, y + 0.18, "PAM", color=PAM, down=False)
    ax.plot([nick_x, nick_x], [y - 0.21, y + 0.21], color="#d13b3b", lw=2.6, zorder=8)
    txt(ax, nick_x, y + 0.62, "nick", size=7.4, color="#d13b3b", zorder=8)
    arrow(ax, nick_x, y + 0.52, nick_x, y + 0.26, color="#d13b3b", lw=1.6)
    txt(ax, xr + 0.42, y + 0.10, "1.  Cas9n nicks the PAM-containing strand,", size=8.2,
        color=INK, ha="left")
    txt(ax, xr + 0.42, y - 0.14, "3 bp 5' of the PAM — exactly the monomer$_1$/monomer$_2$ junction.",
        size=7.4, color=MUTED, ha="left")

    # ---- step 2: PBS anneals
    y = rows[1]
    dna(y, base)
    strand(ax, x0, xr, y - 0.40)
    ax.plot([nick_x, nick_x], [y - 0.21, y + 0.21], color="#d13b3b", lw=2.2, zorder=8)
    # pegRNA 3' extension drawn above, reaching down to the free 3'-OH
    p = Path([(nick_x + 0.08, y + 0.95), (nick_x + 0.95, y + 0.95),
              (nick_x + 0.30, y + 0.33), (nick_x - 0.02, y + 0.26)],
             [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    ax.add_patch(PathPatch(p, fc="none", ec=RNA, lw=2.4, zorder=6))
    box(ax, nick_x + 0.95, y + 0.72, 0.80, 0.42, "#d98f2b", fill="#d98f2b", lw=0, r=0.05)
    txt(ax, nick_x + 1.35, y + 0.93, "PBS", size=7.0, color="white", zorder=6)
    box(ax, nick_x + 1.75, y + 0.72, 1.25, 0.42, SYMB, fill=SYMB, lw=0, r=0.05)
    txt(ax, nick_x + 2.375, y + 0.93, "RTT", size=7.0, color="white", zorder=6)
    txt(ax, nick_x - 0.10, y + 0.40, "3'-OH", size=6.6, color="#d13b3b", ha="right", zorder=8)
    txt(ax, xr + 0.42, y + 0.10, "2.  The freed 3' end anneals to the pegRNA PBS.", size=8.2,
        color=INK, ha="left")
    txt(ax, xr + 0.42, y - 0.14, "The genome is now primed on an RNA template.", size=7.4,
        color=MUTED, ha="left")

    # ---- step 3: reverse transcription writes a 3' flap
    y = rows[2]
    seq(ax, x0, y, base[:2], cw=cw)
    flap_y = y + 0.62
    p = Path([(nick_x, y + 0.16), (nick_x + 0.10, flap_y - 0.22),
              (nick_x + 0.16, flap_y - 0.18), (nick_x + 0.26, flap_y - 0.15)],
             [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    ax.add_patch(PathPatch(p, fc="none", ec=INK, lw=1.3, zorder=5))
    seq(ax, nick_x + 0.26, flap_y, [(SYM, SYMB, None), (K, KEY, None)], cw=cw)
    brace(ax, nick_x + 0.26, nick_x + 0.26 + cw * 7, flap_y + 0.17,
          "new 3' flap — 7 nt written by RT", color=INK, down=False)
    # the displaced original 5' flap
    seq(ax, nick_x, y - 0.62, base[2:], cw=cw, alpha=0.45)
    txt(ax, nick_x + cw * 14 + 0.30, y - 0.62, "original 5' flap", size=6.8,
        color=MUTED, ha="left")
    strand(ax, x0, xr, y - 1.08)
    txt(ax, xr + 0.42, y + 0.10, "3.  RT copies the RTT into the genome as a 3' flap.", size=8.2,
        color=INK, ha="left")
    txt(ax, xr + 0.42, y - 0.14, "Insert = " + SYM + " + " + K +
        "  =  4-nt symbol ($M$ = 256) + 3-nt key, 7 nt.", size=7.4, color=MUTED, ha="left")

    # ---- step 4: flap resolution
    y = rows[3]
    newtop = [(K, KEY, None), (MONOMER, MONO, None), (SYM, SYMB, None), (K, KEY, None),
              (MONOMER, MONO, None)]
    seq(ax, x0, y, newtop, cw=cw)
    strand(ax, x0, x0 + cw * 38, y - 0.40)
    txt(ax, x0 - 0.12, y, "5'", size=6.8, color=MUTED, ha="right")
    brace(ax, x0 + cw * 17, x0 + cw * 24, y + 0.18, "inserted", color=INK, down=False)
    tx4 = x0 + cw * 38 + 0.40
    txt(ax, tx4, y + 0.34,
        "4.  The 5' flap is excised (FEN1 / EXO1)", size=8.2, color=INK, ha="left")
    txt(ax, tx4, y + 0.12, "and the 3' flap ligated in.", size=8.2, color=INK, ha="left")
    txt(ax, tx4, y - 0.14, "5' flaps are the preferred substrate —", size=7.4,
        color=MUTED, ha="left")
    txt(ax, tx4, y - 0.32, "which is why the NEW strand wins.", size=7.4,
        color=MUTED, ha="left")
    txt(ax, tx4, y - 0.62, "$\\Rightarrow$ but the insert is on", size=7.8,
        color="#d13b3b", ha="left")
    txt(ax, tx4, y - 0.82, "ONE STRAND ONLY.  See panel d.", size=7.8,
        color="#d13b3b", ha="left")

    for yy in rows[:-1]:
        ax.plot([0.30, 9.75], [yy - 1.05 if yy != rows[2] else yy - 1.42] * 2,
                color=FAINT, lw=0.8, zorder=1)


# ------------------------------------------------------------------- panel c
def panel_c(ax):
    blank(ax, (0, 10), (0, 4.75))
    panel_tag(ax, "c", "The carriage return: why the array fills strictly 5' $\\rightarrow$ 3'")

    cw, x0 = 0.132, 0.70

    # ---- before:  key | m1 split 11+3 to expose the ACG | m2 | m3
    #     indices:  0-2 | 3-13  14-16                     | 17-30 | 31-44
    #     site 1 protospacer 0-19, PAM 20-22   (active)
    #     site 2 protospacer 14-33, PAM 34-36  (starts ACG at 14-16 => dead)
    y = 3.52
    txt(ax, x0 - 0.18, y + 0.64, "BEFORE", size=8.2, color=INK, ha="left", fontweight="bold")
    before = [(K, KEY, None), (MONOMER[:11], MONO, None), (MONOMER[11:], MONO, None),
              (MONOMER[:3], MONO, None), (MONOMER[3:6], PAM, None), (MONOMER[6:], MONO, None),
              (MONOMER[:3], MONO, None), (MONOMER[3:6], PAM, None), (MONOMER[6:], MONO, None)]
    seq(ax, x0, y, before, cw=cw)
    brace(ax, x0, x0 + cw * 20, y + 0.18,
          "site 1 protospacer  GGATGATGGTGAGCACGTGA   ✓ ACTIVE", color=KEY, down=False)
    txt(ax, x0 + cw * 21.5, y + 0.64, "PAM", size=6.8, color=PAM)
    txt(ax, x0 + cw * 35.5, y + 0.64, "PAM", size=6.8, color=PAM)
    ax.plot([x0 + cw * 14, x0 + cw * 17], [y - 0.20] * 2, color="#d13b3b", lw=2.2, zorder=6)
    txt(ax, x0 + cw * 15.5, y - 0.36, "ACG", size=7.0, color="#d13b3b")
    txt(ax, x0 + cw * 18.3, y - 0.30,
        "$\\times$  site 2 is INACTIVE — its protospacer starts ACG where the key should be:",
        size=7.0, color=MUTED, ha="left")
    txt(ax, x0 + cw * 18.3, y - 0.50,
        "a 3/3 PAM-distal mismatch.  Only 0.6% of reads have site 2 edited without site 1.",
        size=7.0, color=MUTED, ha="left")

    arrow(ax, 1.75, 2.82, 1.75, 2.44, color=INK, lw=2.0, ms=12)
    txt(ax, 1.95, 2.63, "one write", size=7.6, color=INK, ha="left")

    # ---- after:  key | m1 | NNNN | GGA | m2 | m3
    #    indices:  0-2 | 3-16 | 17-20 | 21-23 | 24-37 | 38-51
    #    old site dead over 7-26 (seed destroyed); new protospacer 21-40, PAM 41-43
    y = 2.02
    txt(ax, x0 - 0.18, y + 0.64, "AFTER", size=8.2, color=INK, ha="left", fontweight="bold")
    after = [(K, KEY, None), (MONOMER, MONO, None), (SYM, SYMB, None), (K, KEY, None),
             (MONOMER[:3], MONO, None), (MONOMER[3:6], MONO, None), (MONOMER[6:], MONO, None),
             (MONOMER[:3], MONO, None), (MONOMER[3:6], PAM, None), (MONOMER[6:], MONO, None)]
    seq(ax, x0, y, after, cw=cw)
    brace(ax, x0 + cw * 7, x0 + cw * 27, y + 0.18,
          "old site: PAM-proximal seed destroyed  $\\times$  DEAD FOREVER",
          color="#d13b3b", down=False)
    brace(ax, x0 + cw * 21, x0 + cw * 41, y - 0.20,
          "new protospacer  GGATGATGGTGAGCACGTGA   ✓ byte-for-byte identical, one monomer along",
          color=KEY)
    txt(ax, x0 + cw * 42.5, y + 0.64, "PAM", size=6.8, color=PAM)
    txt(ax, x0 + cw * 18.5, y + 0.70, "the inserted GGA is the next site's key",
        size=7.0, color=SYMB)

    # ---- the arithmetic
    box(ax, 0.55, 0.14, 5.05, 1.14, MUTED, fill="#f7f7f5", lw=1.3, r=0.10)
    txt(ax, 3.075, 1.14, "The whole trick is 3 + 14 + 3 = 20", size=8.6, color=INK)
    terms = [(0.98, "3", KEY, "key"),
             (1.72, "14", MONO, "monomer$_n$"),
             (2.76, "3", MONO, "monomer$_{n+1}$[1..3]")]
    for x, num, col, lab in terms:
        txt(ax, x, 0.86, num, size=11.5, color=col)
        txt(ax, x, 0.66, lab, size=6.3, color=MUTED)
    for x in (1.30, 2.24):
        txt(ax, x, 0.86, "+", size=9.5, color=MUTED)
    txt(ax, 3.44, 0.86, "=", size=9.5, color=MUTED)
    txt(ax, 3.64, 0.86, "20 bp protospacer,", size=8.4, color=INK, ha="left")
    txt(ax, 3.64, 0.66, "PAM $=$ monomer$_{n+1}$[4..6]", size=7.2, color=PAM, ha="left")
    txt(ax, 3.075, 0.42,
        "A monomer is exactly 3 bp short.  The key supplies them — and every insert ends in GGA,",
        size=6.9, color=MUTED)
    txt(ax, 3.075, 0.25,
        "so the key is a token handed one position down the array per write.", size=6.9, color=MUTED)

    box(ax, 5.90, 0.14, 3.85, 1.14, PAM, fill=SURF, lw=1.3, r=0.10)
    txt(ax, 7.825, 1.14, "key $\\neq$ PAM — do not conflate", size=8.4, color=INK)
    txt(ax, 6.08, 0.86, "PAM  TGG", size=7.4, color=PAM, ha="left")
    txt(ax, 7.10, 0.88, "read by the Cas9 protein; sits 3' of the", size=6.7,
        color=MUTED, ha="left")
    txt(ax, 7.10, 0.72, "protospacer; must be NGG; part of the monomer", size=6.7,
        color=MUTED, ha="left")
    txt(ax, 6.08, 0.42, "key  GGA", size=7.4, color=KEY, ha="left")
    txt(ax, 7.10, 0.44, "base-pairs spacer nt 1–3; sits 5' of the monomer;", size=6.7,
        color=MUTED, ha="left")
    txt(ax, 7.10, 0.28, "arbitrary by design; belongs to no monomer", size=6.7,
        color=MUTED, ha="left")


# ------------------------------------------------------------------- panel d
def panel_d(ax):
    blank(ax, (0, 10), (-0.80, 6.15))
    panel_tag(ax, "d", "Why division is required: the edit starts on one strand only " + DAG)

    cw, hx, hy = 0.155, 0.95, 4.62
    # top strand, flat part: GGA | CACG | TGAT  (11 nt, pairs with the bottom strand)
    flat = [(K, KEY, None), (MONOMER[-4:], MONO, None), (MONOMER[:4], MONO, None)]
    seq(ax, hx, hy, flat, cw=cw)
    seq(ax, hx, hy - 0.58, flat, cw=cw, alpha=0.55)
    for i in range(11):
        xx = hx + cw * (i + 0.5)
        ax.plot([xx, xx], [hy - 0.17, hy - 0.41], color=FAINT, lw=0.9, zorder=2)
    txt(ax, hx - 0.14, hy, "5'", size=6.8, color=MUTED, ha="right")
    txt(ax, hx - 0.14, hy - 0.58, "3'", size=6.8, color=MUTED, ha="right")

    # the 7 inserted nt have no partner -> they loop OUT of the top strand
    xj = hx + cw * 7
    ly = hy + 0.62
    seq(ax, xj - cw * 3.5, ly, [(SYM, SYMB, None), (K, KEY, None)], cw=cw)
    for dx in (-cw * 3.5, cw * 3.5):
        ax.plot([xj, xj + dx], [hy + 0.16, ly - 0.16], color=INK, lw=1.3, zorder=3)
    brace(ax, xj - cw * 3.5, xj + cw * 3.5, ly + 0.17,
          "the 7 inserted nt have NO PARTNER — they loop out", color=SYMB, down=False)

    tx = hx + cw * 13.5
    txt(ax, tx, hy + 0.46, "HETERODUPLEX", size=9.0, color="#d13b3b", ha="left")
    for i, s in enumerate([
            "The insert exists on the edited strand only; the other strand still",
            "reads unedited.  This state is PROVISIONAL — the information is",
            "physically present but only half-written, and nothing yet",
            "guarantees it survives."]):
        txt(ax, tx, hy + 0.16 - 0.24 * i, s, size=7.3, color=MUTED, ha="left")

    # ---- the three fates
    ytop, ybot = 3.25, 0.30
    cols = [(1.60, 1.35), (4.75, 1.35), (8.00, 1.75)]
    for cx, _ in cols:
        arrow(ax, cx, ytop + 0.34, cx, ytop - 0.02, color=MUTED, lw=1.6, ms=10)

    # fate 1 -- MMR erases
    cx, hw = cols[0]
    box(ax, cx - hw, ybot, 2 * hw, ytop - ybot, DEAD, fill="#f4f4f2", lw=1.4, r=0.10,
        ls=(0, (4, 2)))
    txt(ax, cx, ytop - 0.32, "1.  MMR erases it", size=8.4, color=MUTED)
    for i, s in enumerate(["Repair reads the NICK as", "'this strand is the wrong one' —",
                           "and the edited strand is", "precisely the nicked one."]):
        txt(ax, cx, ytop - 0.65 - 0.22 * i, s, size=7.0, color=MUTED)
    seq(ax, cx - 0.78, 1.50, [(K, DEAD, INK), (MONOMER[:4], DEAD, INK),
                              (MONOMER[4:7], DEAD, INK)], cw=0.156, alpha=0.7)
    txt(ax, cx, 1.15, "edit lost", size=7.8, color="#d13b3b")
    box(ax, cx - 1.18, 0.42, 2.36, 0.34, KEY, fill="#eefaf5", lw=1.2, r=0.06)
    txt(ax, cx, 0.59, "suppressed by hMLH1dn", size=7.0, color="#128a5f")

    # fate 2 -- MMR fixes
    cx, hw = cols[1]
    box(ax, cx - hw, ybot, 2 * hw, ytop - ybot, MONO, fill="#f2f7fd", lw=1.4, r=0.10)
    txt(ax, cx, ytop - 0.32, "2.  MMR fixes it", size=8.4, color=INK)
    for i, s in enumerate(["Repair runs the other way:", "the unedited strand is rewritten",
                           "from the edited one as the", "template."]):
        txt(ax, cx, ytop - 0.65 - 0.22 * i, s, size=7.0, color=MUTED)
    for dy in (0.0, -0.32):
        seq(ax, cx - 0.86, 1.52 + dy,
            [(K, KEY, None), (SYM, SYMB, None), (K, KEY, None)], cw=0.156)
    txt(ax, cx, 0.82, "both strands edited —", size=7.6, color=INK)
    txt(ax, cx, 0.62, "no division needed", size=7.6, color=INK)

    # fate 3 -- replication
    cx, hw = cols[2]
    box(ax, cx - hw, ybot, 2 * hw, ytop - ybot, SYMB, fill="#fdf5f0", lw=1.7, r=0.10)
    txt(ax, cx, ytop - 0.32, "3.  Replication resolves it", size=8.4, color=INK)
    txt(ax, cx, ytop - 0.65, "The fork separates the two parental strands;", size=7.0,
        color=MUTED)
    txt(ax, cx, ytop - 0.87, "each then templates a daughter duplex.", size=7.0, color=MUTED)
    for dx, lab, col, edited in [(-0.88, "daughter 1", SYMB, True),
                                 (0.88, "daughter 2", DEAD, False)]:
        ox = cx + dx
        arrow(ax, cx, ytop - 1.05, ox, ytop - 1.20, color=MUTED, lw=1.3, ms=8)
        ax.add_patch(FancyBboxPatch((ox - 0.72, 1.18), 1.44, 0.86,
                                    boxstyle="round,pad=0,rounding_size=0.30",
                                    fc="white", ec=col, lw=1.6, zorder=3))
        blocks = ([(K, KEY, None), (SYM, SYMB, None), (K, KEY, None)] if edited
                  else [(K, KEY, None), (MONOMER[:4], DEAD, INK), (MONOMER[4:7], DEAD, INK)])
        for dy in (0.0, -0.30):
            seq(ax, ox - 0.62, 1.78 + dy, blocks, cw=0.124, h=0.24, size=5.6)
        txt(ax, ox, 1.02, lab, size=7.0, color=MUTED)
        txt(ax, ox, 0.82, "EDITED" if edited else "unedited", size=7.4,
            color=SYMB if edited else MUTED)
    txt(ax, cx, 0.44, "one write $\\rightarrow$ the edit ends up in ONE of the two daughters",
        size=7.2, color=SYMB)

    txt(ax, 5.0, -0.34,
        DAG + "  Panel d: the MMR step is notes section 0.1 step 5.  The three-way split, and the "
        "segregation consequence in fate 3, are standard prime-editing", size=6.8, color=MUTED)
    txt(ax, 5.0, -0.56,
        "biology but are NOT spelled out in our notes, and the DNA Typewriter paper is not in "
        "refs/.  Check against the paper before quoting.", size=6.8, color=MUTED)


# ----------------------------------------------------------------------- main
def main():
    fig = plt.figure(figsize=(14.0, 20.5), facecolor="white")
    gs = fig.add_gridspec(4, 1, height_ratios=[2.75, 8.68, 4.75, 6.95],
                          left=0.035, right=0.985, top=0.962, bottom=0.018, hspace=0.14)
    fig.suptitle("Prime editing at one TAPE site: components, write cycle, carriage return, "
                 "and why it takes a division to finish",
                 fontsize=14.5, color=INK, y=0.988)
    panel_a(fig.add_subplot(gs[0]))
    panel_b(fig.add_subplot(gs[1]))
    panel_c(fig.add_subplot(gs[2]))
    panel_d(fig.add_subplot(gs[3]))
    fig.savefig(OUT, dpi=200, facecolor="white")
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
