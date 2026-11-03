"""Figure 4: the Step5 filter funnel and the decomposition of "None", drawn from
results/funnel_<group>.json (written by 04_funnel.py). No data is read here.

Usage: python 05_fig_funnel.py   (writes ../figures/p4_funnel.png)
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
OUT = os.path.join(HERE, "..", "figures", "p4_funnel.png")
GROUPS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
LABEL = {"Initial": "Pre-TX (Initial), day 10", "Subclone": "Subclone, day 24",
         "Mouse1": "Mouse 1, day 45", "Mouse2": "Mouse 2, day 45", "Mouse3": "Mouse 3, day 45"}

INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BAR, U_COL, P_COL, E_COL = "#2a78d6", "#2a78d6", "#eb6834", "#1baf7a"


def load():
    return {g: json.load(open(os.path.join(RES, f"funnel_{g}.json"))) for g in GROUPS}


def funnel_rows(j):
    f = j["funnel"]
    T = j["T"]
    return [
        ("Cell Ranger called cells", sum(j["cellranger_called_cells"].values())),
        ("… with ≥1 TAPE row (n_UMI ≥ 2)", f["C_called"]["cells"]),
        ("… on ≥1 of the 166 tapes (stage 1)", f["S1_166_tapes"]["cells"]),
        (f"… with ≥{T} tapes (stage 4)", f["S4_tape_floor"]["cells"]),
        ("… in the edit table (+ transcriptome QC)", f["F_ours"]["cells"]),
    ]


def main():
    J = load()
    fig = plt.figure(figsize=(17, 10), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.015, 0.975, "Where Park's tape data goes: the Step5 funnel, and what “None” "
             "is made of", fontsize=15, weight="bold", color=INK, va="top")
    fig.text(0.015, 0.945, "Rebuilt from the raw TAPE tables with Park's own Step5 logic; the "
             "rebuild reproduces our edit tables exactly for 4 of 5 groups (Initial fails the "
             "pre-set gate).", fontsize=9.5, color=MUTED, va="top")

    # ---------------- A: funnels ----------------
    fig.text(0.015, 0.905, "A   Cells surviving each step (log scale; % = kept vs the bar above)",
             fontsize=11, weight="bold", color=INK)
    top, h = 0.865, 0.152
    for i, g in enumerate(GROUPS):
        j = J[g]
        ax = fig.add_axes([0.205, top - (i + 1) * h + 0.018, 0.235, h - 0.03])
        rows = funnel_rows(j)
        vals = [v for _, v in rows]
        y = np.arange(len(rows))[::-1]
        ax.barh(y, vals, color=BAR, height=0.62, alpha=0.9)
        ax.set_xscale("log")
        ax.set_xlim(1e3, 2e5)
        ax.set_yticks(y)
        ax.set_yticklabels([r for r, _ in rows], fontsize=7)
        ax.tick_params(axis="x", labelsize=6.5, colors=MUTED)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for k, (yy, v) in enumerate(zip(y, vals)):
            pct = "" if k == 0 else f"  ({v / vals[k - 1]:.0%})"
            ax.text(v * 1.08, yy, f"{v:,}{pct}", fontsize=6.8, va="center", color=INK)
        title = LABEL[g] + ("   ⚠ gate failed" if not j["gate_pass"] else "   ✓ gate passed")
        ax.set_title(title, fontsize=8.6, loc="left", color=INK if j["gate_pass"] else P_COL,
                     weight="bold", pad=2)
        if i < len(GROUPS) - 1:
            ax.set_xticklabels([])
    fig.text(0.205, 0.075, "cells (log scale)", fontsize=7.5, color=MUTED)

    # ---------------- B: decomposition of None ----------------
    axb = fig.add_axes([0.56, 0.555, 0.41, 0.28])
    pas = [g for g in GROUPS if J[g]["gate_pass"]]
    yb = np.arange(len(pas))[::-1]
    piU = [100 * J[g]["decomposition"]["CellID"]["pi_U"] for g in pas]
    piP = [100 * J[g]["decomposition"]["CellID"]["pi_P"] for g in pas]
    axb.barh(yb, piU, color=U_COL, height=0.55, label="captured, unedited (U)")
    axb.barh(yb, piP, left=piU, color=P_COL, height=0.55, label="captured, array unparsed (P)")
    for yy, u, p, g in zip(yb, piU, piP, pas):
        d = J[g]["decomposition"]["CellID"]
        axb.text(u + p + 0.08, yy, f"{u + p:.2f}%   (U {u:.2f} + P {p:.2f};  "
                 f"call erased P* {100 * d['pi_Pstar']:.3f})", fontsize=7.2, va="center")
    axb.axvline(2, color=MUTED, lw=1, ls="--")
    axb.text(2.04, -0.6, "2%", fontsize=6.8, color=MUTED, va="bottom")
    axb.set_xlim(0, 6)
    axb.set_yticks(yb)
    axb.set_yticklabels([LABEL[g] for g in pas], fontsize=8)
    axb.set_xlabel("% of all-“None” cell × tape entries that were in fact captured",
                   fontsize=8)
    axb.tick_params(labelsize=7)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.legend(fontsize=7.2, frameon=False, loc="lower right")
    fig.text(0.56, 0.905, "B   What “None” is made of", fontsize=11, weight="bold",
             color=INK)
    fig.text(0.56, 0.86, "The rest of each group's all-None entries (100% − bar) had no "
             "raw row: not captured.\nReading rule: <2% the assumption holds · 2–10% marginal · "
             ">10% decisive.", fontsize=7.6, color=MUTED)
    ini = J["Initial"]["gate"]["cBC"]
    fig.text(0.56, 0.47, f"Initial not shown: its rebuild differs from our edit table in "
             f"{ini['mismatched_entries']:,} of {ini['total_site_entries']:,} site entries\n"
             "(Initial_2 exists only as a pre-fx-filter file), so by the pre-set rule it is "
             "excluded.", fontsize=7.2, color=P_COL)

    # ---------------- C: UMI depth of the stage-2 winner, by class ----------------
    axc = fig.add_axes([0.56, 0.1, 0.41, 0.28])
    fig.text(0.56, 0.415, "C   UMIs behind each cell × tape call (stage-2 winner): median "
             "and IQR", fontsize=11, weight="bold", color=INK)
    for k, (cls, col, lab) in enumerate((("E", E_COL, "edited"), ("U", U_COL, "unedited"),
                                         ("P", P_COL, "unparsed"))):
        for i, g in enumerate(pas):
            q = J[g]["decomposition"]["CellID"][f"n_UMI_{cls}_winners"]
            x = i + (k - 1) * 0.22
            axc.plot([x, x], [q["q25"], q["q75"]], color=col, lw=2.2, solid_capstyle="round")
            axc.plot(x, q["median"], "o", color=col, ms=6.5, mec=SURF, mew=1.2,
                     label=lab if i == 0 else None)
            if cls == "P":
                axc.text(x + 0.06, q["q75"] + 0.4, f"n={q['n']}", fontsize=6.3, color=P_COL)
    axc.set_xticks(range(len(pas)))
    axc.set_xticklabels([LABEL[g].split(",")[0] for g in pas], fontsize=8)
    axc.set_ylabel("UMIs per cell × tape entry", fontsize=8)
    axc.set_ylim(0, 20)
    axc.tick_params(labelsize=7)
    for s in ("top", "right"):
        axc.spines[s].set_visible(False)
    axc.legend(fontsize=7.2, frameon=False, ncol=3, loc="upper left")

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
