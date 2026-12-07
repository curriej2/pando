"""Figure for Q0 Step D1 Part B (approved 2026-12-06).  Reads results/mixture_bias.json ONLY -- no data,
no refit, no quadrature.

  a  S3_het against the assumed day-45 spread CV(r): where `63`'s estimator lands when the truth has NO
     deceleration at all.  Starts at the null 1.000.  Where it crosses the observed S3 is the heterogeneity
     that would fake the ENTIRE observed slowdown (CV*).  Lognormal solid, gamma dashed (family check);
     the three day-10 settings as a band (the pre-registered expectation is that they barely separate).
  b  the same for S2 (day 24 vs day 10) -- the CHECKABLE case, because both arms' CVs are measured.
Usage: python 76_mixture_figs.py   (writes ../figures/q0_D1b_mixture_bias.png)
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures", "q0_D1b_mixture_bias.png")
J = json.load(open(os.path.join(HERE, "..", "results", "mixture_bias.json")))
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
LN, GM, OBS, MEAS = "#eb6834", "#2a78d6", "#1f7a52", "#8a2f8a"
MEASURED_CV = 0.129


def curve(key, field):
    c = sorted(J["sweep"][key]["curve"], key=lambda d: d["cv"])
    return np.array([d["cv"] for d in c]), np.array([d[field] for d in c])


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8, colors=INK)
    ax.set_facecolor(SURF)
    ax.grid(axis="y", color=FAINT, lw=0.6, alpha=0.7)
    ax.set_axisbelow(True)


def panel(ax, field, sobs_key, day, title):
    sobs = J["observed"][sobs_key]
    # the three day-10 settings, as a band around the primary (cv10 = 0.129)
    band = np.array([curve(f"lognormal|cv10={c}", field)[1] for c in (0.129, 0.198, 0.5)])
    x, y = curve("lognormal|cv10=0.129", field)
    ax.fill_between(x, band.min(0), band.max(0), color=LN, alpha=0.16, lw=0,
                    label="span of day-10 spread 0.129 / 0.198 / 0.500")
    ax.plot(x, y, color=LN, lw=2.2, zorder=4, label="lognormal cell-rate spread")
    xg, yg = curve("gamma|cv10=0.129", field)
    ax.plot(xg, yg, color=GM, lw=1.6, ls=(0, (4, 2)), zorder=4, label="gamma (shape check)")
    ax.axhline(1.0, color=MUTED, lw=1.0, ls=":", zorder=2)
    ax.annotate("null 1.000 — mixing manufactures no slowdown", (0.012, 1.0), xytext=(0, 5),
                textcoords="offset points", fontsize=8, color=MUTED)
    ax.axhline(sobs, color=OBS, lw=1.4, zorder=3)
    ax.annotate(f"observed {sobs_key.split('_')[0]} = {sobs:.3f}", (0.015, sobs), xytext=(0, 6),
                textcoords="offset points", fontsize=9, color=OBS, ha="left", weight="bold")
    ax.axvline(MEASURED_CV, color=MEAS, lw=1.2, ls=(0, (2, 2)), zorder=3)
    ax.annotate("CV = 0.129\nmeasured in vitro (Part A)", (MEASURED_CV, 0.30), xytext=(7, 0),
                textcoords="offset points", fontsize=8.5, color=MEAS, va="center",
                transform=ax.get_xaxis_transform())
    sh = float(np.interp(MEASURED_CV, x, y))
    ax.plot([MEASURED_CV], [sh], "o", ms=7, mfc="white", mec=MEAS, mew=1.8, zorder=6)
    phi = (1 - sh) / (1 - sobs)
    ax.annotate(f"{sh:.3f}  (Φ = {phi:.2f})", (MEASURED_CV, sh), xytext=(9, -16),
                textcoords="offset points", fontsize=9, color=MEAS, weight="bold")
    if y.min() <= sobs <= y.max():
        star = float(np.interp(-sobs, -y, x))
        ax.plot([star], [sobs], "o", ms=7, mfc="white", mec=OBS, mew=1.8, zorder=6)
        ax.annotate(f"CV* = {star:.2f}\nwhat it would take to fake all of it", (star, sobs),
                    xytext=(-10, 20), textcoords="offset points", fontsize=8.5, color=OBS, ha="right")
    ax.set_xlim(0, 1.0)
    ax.set_ylim(min(0.0, y.min() - 0.05), 1.08)
    ax.set_xlabel(f"assumed spread of per-cell editing speed at day {day},  CV(r)   (0 = every cell identical)",
                  fontsize=9, color=INK)
    ax.set_ylabel(f"{sobs_key.split('_')[0]} returned with NO true deceleration\n(1 = no slowdown; lower = mixing fakes slowdown)",
                  fontsize=9, color=INK)
    ax.set_title(title, fontsize=10, color=INK, loc="left", pad=9)
    ax.legend(fontsize=7.8, frameon=False, loc="upper right", borderaxespad=0.8)


def main():
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 7.4), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.013, 0.968, "Fig D1-b.  How much of the apparent slowdown can pooling cells of different speed manufacture?",
             fontsize=14.5, weight="bold", color=INK)
    fig.text(0.013, 0.878,
             "Each curve is where `63`'s estimator lands when the truth has NO deceleration anywhere and cells differ only in speed.  "
             "Deterministic quadrature through the production estimator — no simulator, no random draws.\n"
             "READ IT AS:  start at the null 1.000.  The further the curve has to be pushed right before it reaches the observed value, "
             "the more secure that observed slowdown is.  Φ = share of the observed slowdown that mixing alone explains.\n"
             "The day-10 spread band is invisible because it barely matters: moving the day-10 CV from 0.129 to 0.500 shifts CV* by only 0.83 → 0.82.",
             fontsize=9.2, color=MUTED, linespacing=1.55)
    panel(axes[0], "S3_het", "S3_restricted", 45,
          "a   S₃ — day-45 mice vs day 10\n     ⚠ the day-45 CV is ASSUMED — Part A showed it cannot be measured")
    panel(axes[1], "S2_het", "S2_restricted", 24,
          "b   S₂ — day-24 colonies vs day 10\n     the CHECKABLE case: both arms' CVs were measured, at 0.129")
    for a in axes:
        style(a)
    dec = J.get("decomposition", {})
    k = "0.129" if "0.129" in dec else (list(dec)[0] if dec else None)
    if k:
        d = dec[k]
        sh = d.get("censoring_share")
        fig.text(0.013, 0.012,
                 f"B-3, at CV = {k}:  of the slowdown mixing manufactures, "
                 f"{100 * sh:.0f}% comes from capacity censoring (fast cells' tapes are full and say only '≥ capacity') and "
                 f"{100 * (1 - sh):.0f}% from zero-truncation (unedited entries are invisible, which hides slow cells' tapes at day 10).",
                 fontsize=8.8, color=MUTED)
    fig.subplots_adjust(left=0.058, right=0.988, top=0.775, bottom=0.115, wspace=0.20)
    fig.savefig(OUT, facecolor=SURF)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
