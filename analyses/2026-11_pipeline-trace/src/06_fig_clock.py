"""Figure 5: Park's recorder clock and where its data actually sit (proposal approved 2026-11-03).

Plots Park's PUBLISHED clock (demo/tree_input/clock/clock_params.json + clock_fit_points.csv in their
public repo). Nothing is fitted. Writes ../figures/p5_clock.png and ../results/clock_arithmetic.json
(the window shares and the inverse-clock dates of the published points).

Notation: E(t) = A (1 - exp(-t/tau)), mean filled sites per tape with >= 1 edit (sites/tape); t in days
since Cre; inverse t(E) = -tau ln(1 - E/A), defined only for E < A.
"""
import csv
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CLOCK = "/data1/choij10/justin/tools/lung-xenograft-lineage/demo/tree_input/clock"
OUT = os.path.join(HERE, "..", "figures", "p5_clock.png")
RES = os.path.join(HERE, "..", "results", "clock_arithmetic.json")

INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
BULK, MICE, SHADE1, SHADE2 = "#2a78d6", "#eb6834", "#ecebe5", "#f4f3ef"
WINDOWS = [(0, 3), (3, 10), (10, 21), (21, 34), (34, 45)]
N_SITES = 6


def E(t, A, tau):
    return A * (1 - np.exp(-np.asarray(t, float) / tau))


def t_of(e, A, tau):
    return -tau * math.log(1 - e / A) if e < A else None


def main():
    P = json.load(open(os.path.join(CLOCK, "clock_params.json")))
    A, tau, f = P["A"], P["tau"], P["f_rescale"]
    sens = P["sensitivity_bounds"]
    rows = list(csv.DictReader(open(os.path.join(CLOCK, "clock_fit_points.csv"))))
    pts = {}
    for r in rows:
        pts.setdefault(r["series"], []).append(r)

    # ---------------- arithmetic (results JSON) ----------------
    E45 = float(E(45, A, tau))
    shares = []
    for a, b in WINDOWS:
        rec = float(E(b, A, tau) - E(a, A, tau)) / E45
        shares.append({"window_days": [a, b], "record_share": rec, "time_share": (b - a) / 45})
    inv = {}
    for r in rows:
        if r["series"] in ("single_cell_in_vitro", "in_vivo_validation", "in_vivo_validation_pooled",
                           "bulk_in_vitro_rescaled"):
            v = float(r["value"])
            key = f"{r['series']}:{r['group'] or 'bulk'}:day{r['day']}"
            inv[key] = {"value_sites_per_tape": v, "true_day": float(r["day"]),
                        "clock_day": t_of(v, A, tau), "above_A": v >= A}
    out = {"A": A, "tau": tau, "f_rescale": f, "E45": E45,
           "rate_sites_per_tape_per_day": {d: (A / tau) * math.exp(-d / tau) for d in (0, 10, 24, 45)},
           "window_shares": shares, "inverse_clock_of_published_points": inv,
           "source": "Park repo demo/tree_input/clock (published fit; nothing refitted)"}
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(out, open(RES, "w"), indent=1)

    # ---------------- figure ----------------
    fig = plt.figure(figsize=(17, 8.6), dpi=200)
    fig.patch.set_facecolor(SURF)
    fig.text(0.015, 0.965, "Park's recorder clock: where the measurements are, and where the curve is "
             "doing the work", fontsize=15, weight="bold", color=INK, va="top")
    fig.text(0.015, 0.93, f"Published fit E(t) = A(1 − e^(−t/τ)), A = {A} sites/tape, "
             f"τ = {tau} d. Nothing refitted here. E = mean filled sites per tape among tapes "
             "with ≥1 edit.", fontsize=9.5, color=MUTED, va="top")

    # ---- panel a ----
    ax = fig.add_axes([0.05, 0.1, 0.5, 0.74])
    ax.axvspan(0, 10, color=SHADE1, zorder=0)
    ax.axvspan(10, 17, color=SHADE2, zorder=0)
    ax.text(5, 5.75, "no measurement\nof any kind", ha="center", fontsize=8.5, color=MUTED)
    ax.text(13.5, 5.75, "one single-cell\npoint (day 10)", ha="center", fontsize=8.5, color=MUTED)
    t = np.linspace(0, 47, 400)
    ax.plot(t, E(t, A, tau), color=INK, lw=2.2, label="Park's clock (joint fit)", zorder=3)
    sc, bk = sens["single_cell_only"], sens["bulk_only_raw"]
    ax.plot(t, E(t, sc["A"], sc["tau"]), color=MUTED, lw=1.2, ls="--", zorder=2,
            label=f"Park's dating band: single-cell-only fit (A {sc['A']}) / bulk-only fit (A {bk['A']})")
    ax.plot(t, E(t, bk["A"], bk["tau"]), color=MUTED, lw=1.2, ls="--", zorder=2)
    ax.axhline(A, color=INK, lw=0.9, ls=":", zorder=1)
    ax.text(0.6, A + 0.06, f"asymptote A = {A}", fontsize=7.8, color=INK)
    ax.axhline(N_SITES, color=FAINT, lw=1.2, zorder=1)
    ax.text(18, N_SITES + 0.05, "N = 6 sites per tape", fontsize=7.8, color=MUTED)
    for d, lab in ((3, "day 3\nbottleneck"), (10, "day 10\ntransplant")):
        ax.axvline(d, color=FAINT, lw=1, zorder=1)
        ax.text(d + 0.3, 0.25, lab, fontsize=7.5, color=MUTED)

    raw = {int(r["day"]): float(r["value"]) for r in pts["bulk_in_vitro_raw"]}
    resc = {int(r["day"]): float(r["value"]) for r in pts["bulk_in_vitro_rescaled"]}
    for d in raw:
        ax.annotate("", xy=(d, resc[d]), xytext=(d, raw[d]),
                    arrowprops=dict(arrowstyle="->", color=BULK, lw=0.9), zorder=4)
    ax.plot(list(raw), list(raw.values()), "o", mfc=SURF, mec=BULK, mew=1.4, ms=7, zorder=5,
            label=f"bulk amplicon, all tapes (raw); arrow = × f = {f}")
    ax.plot(list(resc), list(resc.values()), "o", color=BULK, ms=7, zorder=5,
            label="bulk amplicon, rescaled (fitted)")
    anc = [(int(r["day"]), float(r["value"])) for r in pts["single_cell_in_vitro"]]
    ax.plot(*zip(*anc), "s", color=INK, ms=8, zorder=6, label="single-cell anchors, day 10 / 24 (fitted)")
    for d, v in anc:
        ax.text(d + 0.7, v - 0.22, f"{v}", fontsize=7.5, color=INK)
    mice = [(r["group"], float(r["value"])) for r in pts["in_vivo_validation"]]
    for k, (g, v) in enumerate(mice):
        ax.plot(45 + (k - 1) * 0.6, v, "D", color=MICE, ms=7, zorder=7,
                label="day-45 mice, held out (not fitted)" if k == 0 else None)
    ax.set_xlim(0, 47)
    ax.set_ylim(0, 6.3)
    ax.set_xticks([0, 3, 10, 17, 24, 31, 38, 45])
    ax.set_xlabel("day since recording started (Cre)", fontsize=9)
    ax.set_ylabel("mean filled sites per edited tape  E", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7.4, frameon=False, loc="lower right")
    fig.text(0.05, 0.87, "a   The curve and the points it was fitted to", fontsize=11, weight="bold",
             color=INK)

    # inset: day-45 zoom
    axi = fig.add_axes([0.3, 0.27, 0.17, 0.2])
    axi.plot(t, E(t, A, tau), color=INK, lw=1.8)
    axi.axhline(A, color=INK, lw=0.9, ls=":")
    axi.plot(45, float(E(45, A, tau)), "o", mfc=SURF, mec=INK, ms=5)
    for k, (g, v) in enumerate(mice):
        x = 45 + (k - 1) * 0.6
        axi.plot(x, v, "D", color=MICE, ms=6)
        axi.text(x + 0.25, v, f"{g.replace('Mouse', 'M')} {v:.3f}", fontsize=6.5, va="center")
    axi.set_xlim(38, 47.5)
    axi.set_ylim(4.7, 5.1)
    axi.tick_params(labelsize=6.5)
    axi.set_title(f"day 45 zoom: curve predicts {E45:.3f}; 2 of 3 mice sit above A", fontsize=7,
                  color=MICE)

    # ---- panel b ----
    axb = fig.add_axes([0.63, 0.1, 0.34, 0.74])
    x = np.arange(len(WINDOWS))
    rs = [100 * s["record_share"] for s in shares]
    ts = [100 * s["time_share"] for s in shares]
    axb.bar(x - 0.19, rs, 0.36, color=INK, label="% of the day-45 record written in this window")
    axb.bar(x + 0.19, ts, 0.36, color=FAINT, label="% of the 45 days elapsed in this window")
    for xi, r_, t_ in zip(x, rs, ts):
        axb.text(xi - 0.19, r_ + 0.8, f"{r_:.1f}", ha="center", fontsize=8, color=INK)
        axb.text(xi + 0.19, t_ + 0.8, f"{t_:.1f}", ha="center", fontsize=8, color=MUTED)
    axb.set_xticks(x)
    axb.set_xticklabels([f"day {a}–{b}" for a, b in WINDOWS], fontsize=8.5)
    axb.set_ylabel("percent", fontsize=9)
    axb.set_ylim(0, 45)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.tick_params(labelsize=8)
    axb.legend(fontsize=7.8, frameon=False, loc="upper right")
    fig.text(0.63, 0.87, "b   Where the record is spent (from A, τ alone)", fontsize=11,
             weight="bold", color=INK)
    fig.text(0.63, 0.845, "Dark above grey = a well-resolved window; dark below grey = a starved one. "
             "Equal = a constant-rate recorder.", fontsize=7.6, color=MUTED)

    fig.savefig(OUT, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(OUT))
    print(json.dumps({"shares": [(s["window_days"], round(100 * s["record_share"], 1),
                                  round(100 * s["time_share"], 1)) for s in shares],
                      "inverse": {k: (round(v["clock_day"], 2) if v["clock_day"] else None, v["above_A"])
                                  for k, v in inv.items()}}, indent=0))


if __name__ == "__main__":
    main()
