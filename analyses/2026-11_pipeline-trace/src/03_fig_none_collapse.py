"""Teaching figure P3: five situations, one token -- how Step5 makes "None".

A toy TAPE_raw table for ONE cell is pushed through the same pandas calls Step5 makes:
  load        pd.read_csv(path)                          (default NA parsing)
  stage 2     df.loc[df.groupby(["cBC","TargetBC"])["n_UMI"].idxmax()]
  stage 5     melt -> fillna("None") -> pivot -> fillna("None")
and every grid in the figure is drawn from the resulting data frames, not typed in.
For contrast, Step7a's reading (keep_default_na=False, all-"NA" = dropout) is applied
to the same toy table. No real data is read.

Run with Park's environment (pandas 2.3.3, the version Step5 runs under):
  /data1/choij10/justin/envs/park-cass/bin/python 03_fig_none_collapse.py
"""
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "p3_none_collapse.png")

TAPE, INK, MUTED, SURF = "#eb6834", "#2b2b29", "#6f6e68", "#fcfcfb"
NONE_FILL, NAN_FILL, EMPTY_FILL, NA_FILL = "#d9d8d1", "#ecebe5", "#ffffff", "#f3d9cc"
MONO = "DejaVu Sans Mono"
SITES = [f"Site{i}" for i in range(1, 7)]

# one cell (AAAC-1), five tapes. Tape E has two raw rows that compete at stage 2.
RAW = """cBC,TargetBC,Site1,Site2,Site3,Site4,Site5,Site6,n_reads,n_UMI,monomer_num,note
AAAC-1,tapeA,ACGTGGA,TTCAGGA,,,,,9,5,6,
AAAC-1,tapeB,,,,,,,2,2,6,
AAAC-1,tapeC,NA,NA,NA,NA,NA,NA,100,37,1,
AAAC-1,tapeE,GGCAGGA,,,,,,6,4,6,
AAAC-1,tapeE,NA,NA,NA,NA,NA,NA,20,9,1,
"""
TAPES = ["tapeA", "tapeB", "tapeC", "tapeD", "tapeE"]
MEANING = {
    "tapeA": ("2 edits", TAPE),
    "tapeB": ("captured, unedited", INK),
    "tapeC": ("captured, array unparsed", INK),
    "tapeD": ("not captured (no row)", INK),
    "tapeE": ("2 rows compete", INK),
}


def step5(raw_text):
    df = pd.read_csv(io.StringIO(raw_text))                       # Step5 load
    loaded = df.copy()
    top = df.loc[df.groupby(["cBC", "TargetBC"])["n_UMI"].idxmax()]   # stage 2
    lost = df.drop(top.index)
    filtered_csv = top.to_csv(index=False)                         # what TAPE_filtered holds
    top = top.assign(CellID="AAAC-1_Mouse2-LV")
    long = top.melt(id_vars=["CellID", "TargetBC"], value_vars=SITES, var_name="Site",
                    value_name="Insert")
    long["Insert"] = long["Insert"].fillna("None")
    long["Feature"] = long["TargetBC"] + "." + long["Site"]
    wide = long.pivot(index="CellID", columns="Feature", values="Insert")
    wide = wide.reindex(columns=[f"{t}.{s}" for t in TAPES for s in SITES]).fillna("None")
    return loaded, lost, filtered_csv, wide


def step7a(raw_text):
    """Step7a's reading of the same rows: '' = unedited, all-'NA' or no row = dropout."""
    df = pd.read_csv(io.StringIO(raw_text), dtype=str, keep_default_na=False)
    df["n_UMI"] = df["n_UMI"].astype(int)
    top = df.loc[df.groupby(["cBC", "TargetBC"])["n_UMI"].idxmax()]
    out = {}
    for t in TAPES:
        r = top[top.TargetBC == t]
        if r.empty or (r[SITES].to_numpy() == "NA").all():
            out[t] = "dropout"
        else:
            v = [x for x in r[SITES].iloc[0] if x]
            out[t] = "depth %d" % len(v) + (" (unedited)" if not v else "")
    return out


def txt(ax, x, y, s, size=8, color=INK, ha="center", va="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **kw)


def cell(ax, x, y, w, h, value, kind):
    fill = {"sym": TAPE, "empty": EMPTY_FILL, "NA": NA_FILL, "NaN": NAN_FILL,
            "None": NONE_FILL}[kind]
    ls = (0, (2, 1.5)) if kind == "empty" else "-"
    ax.add_patch(Rectangle((x, y - h / 2), w, h, fc=fill, ec=MUTED if kind == "empty" else SURF,
                           lw=0.7, ls=ls, zorder=3))
    shown = value[:4] if kind == "sym" else {"empty": "\"\"", "NA": "NA", "NaN": "NaN", "None": "None"}[kind]
    txt(ax, x + w / 2, y, shown, size=5.9, family=MONO,
        color="white" if kind == "sym" else (MUTED if kind in ("empty", "NaN") else INK),
        style="italic" if kind == "NaN" else "normal", zorder=4)


def kind_of(v):
    if isinstance(v, float):
        return "NaN"
    if v == "None":
        return "None"
    if v == "NA":
        return "NA"
    if v == "":
        return "empty"
    return "sym"


def main():
    loaded, lost, filtered_csv, wide = step5(RAW)
    raw_str = pd.read_csv(io.StringIO(RAW), dtype=str, keep_default_na=False)
    p7 = step7a(RAW)

    fig = plt.figure(figsize=(17, 8.5), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 17)
    ax.set_ylim(1.3, 9.8)
    ax.axis("off")
    fig.patch.set_facecolor(SURF)
    txt(ax, 0.25, 9.52, "Five situations, one token: how Step5 makes “None”", size=15,
        ha="left", weight="bold")
    txt(ax, 0.25, 9.17, "One cell, five tapes. Every grid below is the output of the pandas calls "
        "Step5 makes (pandas 2.3.3, Park's environment), run on this toy table.", size=9.5,
        color=MUTED, ha="left")

    cw, ch = 0.43, 0.36
    col_x = {"raw": 1.55, "load": 6.9, "wide": 11.85}
    heads = {"raw": "1  {sample}_TAPE_raw.csv  (as written by Step1a)",
             "load": "2  after pd.read_csv + stage 2  (= TAPE_filtered.csv)",
             "wide": "3  after stage 5  (= EditTable_filtered.csv)"}
    for k, x in col_x.items():
        txt(ax, x - 0.05, 8.55, heads[k], size=9.3, ha="left", weight="bold")
    for k, x in col_x.items():
        for j in range(6):
            txt(ax, x + j * cw + cw / 2, 8.2, f"S{j + 1}", size=6.5, color=MUTED)
    txt(ax, col_x["raw"] + 6 * cw + 0.3, 8.2, "n_UMI", size=6.5, color=MUTED)
    txt(ax, col_x["raw"] + 6 * cw + 0.85, 8.2, "mon#", size=6.5, color=MUTED)
    txt(ax, col_x["load"] + 6 * cw + 0.3, 8.2, "n_UMI", size=6.5, color=MUTED)
    txt(ax, col_x["load"] + 6 * cw + 0.85, 8.2, "mon#", size=6.5, color=MUTED)

    # row layout: tape E gets two raw lines
    rows_y, y = {}, 7.7
    for t in TAPES:
        n = max(1, int((raw_str.TargetBC == t).sum()))
        rows_y[t] = [y - i * 0.46 for i in range(n)]
        y -= 0.46 * n + 0.42

    for t in TAPES:
        ys = rows_y[t]
        lab, col = MEANING[t]
        txt(ax, 0.25, ys[0] + 0.02, "tape " + t[-1], size=8.5, ha="left", weight="bold")
        txt(ax, 0.25, ys[0] - 0.24, lab, size=6.4, ha="left", color=MUTED, wrap=True)
        # column 1: raw strings exactly as the file holds them
        rr = raw_str[raw_str.TargetBC == t]
        if rr.empty:
            ax.add_patch(Rectangle((col_x["raw"], ys[0] - ch / 2), 6 * cw, ch, fc="none",
                                   ec=MUTED, lw=0.8, ls=(0, (3, 2))))
            txt(ax, col_x["raw"] + 3 * cw, ys[0], "no row", size=7, color=MUTED)
        for i, (_, r) in enumerate(rr.iterrows()):
            for j, s in enumerate(SITES):
                cell(ax, col_x["raw"] + j * cw, ys[i], cw, ch, r[s], kind_of(r[s]))
            txt(ax, col_x["raw"] + 6 * cw + 0.3, ys[i], r["n_UMI"], size=7, family=MONO)
            txt(ax, col_x["raw"] + 6 * cw + 0.85, ys[i], r["monomer_num"], size=7, family=MONO,
                weight="bold" if r["monomer_num"] == "1" else "normal")
        # column 2: loaded + stage 2 survivors (losers struck through)
        lr = loaded[loaded.TargetBC == t]
        if lr.empty:
            ax.add_patch(Rectangle((col_x["load"], ys[0] - ch / 2), 6 * cw, ch, fc="none",
                                   ec=MUTED, lw=0.8, ls=(0, (3, 2))))
            txt(ax, col_x["load"] + 3 * cw, ys[0], "no row", size=7, color=MUTED)
        for i, (idx, r) in enumerate(lr.iterrows()):
            for j, s in enumerate(SITES):
                cell(ax, col_x["load"] + j * cw, ys[i], cw, ch, r[s], kind_of(r[s]))
            txt(ax, col_x["load"] + 6 * cw + 0.3, ys[i], str(r["n_UMI"]), size=7, family=MONO)
            txt(ax, col_x["load"] + 6 * cw + 0.85, ys[i], str(r["monomer_num"]), size=7,
                family=MONO, weight="bold" if r["monomer_num"] == 1 else "normal")
            if idx in lost.index:
                ax.plot([col_x["load"] - 0.05, col_x["load"] + 6 * cw + 1.05], [ys[i], ys[i]],
                        color=TAPE, lw=1.8, zorder=6)
                txt(ax, col_x["load"] + 6 * cw + 1.15, ys[i], "dropped: fewer UMIs", size=6.4,
                    color=TAPE, ha="left")
        # column 3: the wide edit table, this cell's 6 columns for this tape
        for j, s in enumerate(SITES):
            v = wide.loc["AAAC-1_Mouse2-LV", f"{t}.{s}"]
            cell(ax, col_x["wide"] + j * cw, ys[0], cw, ch, v, kind_of(v))
        same = all(wide.loc["AAAC-1_Mouse2-LV", f"{t}.{s}"] == "None" for s in SITES)
        if same:
            txt(ax, col_x["wide"] + 6 * cw + 0.15, ys[0], "None × 6", size=7, ha="left",
                color=MUTED)

    # brace on the right: four different situations, identical output
    ys_none = [rows_y[t][0] for t in ("tapeB", "tapeC", "tapeD", "tapeE")]
    xb = col_x["wide"] + 6 * cw + 1.05
    ax.plot([xb, xb + 0.12, xb + 0.12, xb], [ys_none[0] + 0.2, ys_none[0] + 0.2,
            ys_none[-1] - 0.2, ys_none[-1] - 0.2], color=INK, lw=1.0)
    txt(ax, xb + 0.22, (ys_none[0] + ys_none[-1]) / 2,
        "four different\nsituations,\nidentical rows", size=7.8, ha="left", weight="bold")

    # column footers
    fy = 2.85
    txt(ax, col_x["raw"] - 0.05, fy, "Three kinds of non-edit are distinct here:\n"
        "\"\" = captured, unedited site;  NA×6 + mon# 1 = TargetBC seen,\n"
        "array unparsed;  no row = not captured.", size=7.3, ha="left")
    txt(ax, col_x["load"] - 0.05, fy, "① The bare pd.read_csv makes '' AND 'NA' NaN on "
        "load.\nWritten back out, an unparsed row looks unedited;\nonly mon# = 1 still tells them "
        "apart.\n② Stage 2 keeps the max-UMI row: tape E's real call\nloses to an unparsed "
        "row with more UMIs.", size=7.3, ha="left")
    txt(ax, col_x["wide"] - 0.05, fy, "③ Stage 5 fills every NaN and every absent\n"
        "(cell, tape) with \"None\". mon# and n_UMI are gone.\nTape A's trailing sites are "
        "\"None\" too:\nthe same token also means \"site not yet edited\".", size=7.3, ha="left")

    # who reads what
    by = 1.42
    ax.add_patch(FancyBboxPatch((0.25, by), 16.5, 0.95, boxstyle="round,pad=0,rounding_size=0.06",
                                fc="white", ec=INK, lw=1.0))
    p7s = ",  ".join(f"{t[-1]}: {p7[t]}" for t in TAPES)
    txt(ax, 0.4, by + 0.68, "Who reads which layer", size=8.5, ha="left", weight="bold")
    txt(ax, 0.4, by + 0.32,
        "Park's trees (Step7a) rebuild from TAPE_raw with keep_default_na=False, so \"\" = unedited "
        "and NA / no row = dropout:  " + p7s + ".\nOur analyses read the EditTable: one token, "
        "hence the zero-truncated fits.  Our planned TAPE_filtered rebuild must read TAPE_raw "
        "with keep_default_na=False (or use mon# = 1).", size=7.2, ha="left")

    # legend
    lx = 9.9
    for kind, lab in (("sym", "symbol"), ("empty", "'' (empty)"), ("NA", "'NA' string"),
                      ("NaN", "NaN (pandas)"), ("None", "'None' string")):
        cell(ax, lx, 9.2, 0.43, 0.26, "ACGT", kind)
        txt(ax, lx + 0.5, 9.2, lab, size=7, ha="left")
        lx += 1.4

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))
    print("TAPE_filtered as Step5 writes it:\n" + filtered_csv)
    print("Step7a reading:", p7)


if __name__ == "__main__":
    main()
