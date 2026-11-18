"""Q0 figure (Justin's request 2026-11-06): how prevalent are two viable states of one tape history, one edit apart, in the
same cell?  Justin's rule (2026-11-06): when both qualify (>= 2 UMIs, omega >= 0.95) and depths differ by one with all shared
inserts identical, keep the DEEPER and drop the shallower.
(a) schematic: RNA lag -- transcripts from before and after the tape's latest edit coexist; winner-take-all picks by UMIs.
(b) per arm: % of cell x tape entries holding such a pair, split by what the rule does to Park's call.
(c) per arm: depth the rule restores, averaged over ALL entries (edits per tape), vs harvest day.
Revised 2026-11-10 (Justin): panel b adds, under each prefix bar, a thin bar = % of entries holding >= 1 own-UMI
EDIT-DISTINCT second molecule (clean non-top, n_UMI >= 2, omega >= 0.95, >= 2 nt at an in-alphabet site; src/30
results/k2_genuine_<arm>.json "genuine_by_class_entries_pct"["edit-distinct"]) -- the second molecules the prefix rule
does NOT explain, left to the copy vs ambient handling.  Not a partition: one entry can hold both.  Prefix numbers unchanged.
Reads results/k2_prefix_<arm>.json (src/26), k2_genuine_<arm>.json (src/30); aggregates.
Writes figures/q0_prefix_lag.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures", "q0_prefix_lag.png")
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
OLD, NEW, GREY, EDC = "#d9822b", "#2a78d6", "#bdbcb4", "#7b4f9e"
ARMS = [("Initial", 10), ("Subclone", 24), ("Mouse1", 45), ("Mouse2", 45), ("Mouse3", 45)]


def load(a):
    d = json.load(open(os.path.join(RES, f"k2_prefix_{a}.json")))
    n = d["entries"]
    t = {tuple(map(int, k.split("->"))): v for k, v in d["deeper"]["transitions_dT_to_dX"].items()}
    plus1 = sum(v for (x, y), v in t.items() if y - x == 1)
    plus2 = sum(v for (x, y), v in t.items() if y - x >= 2)
    own = d["entries_with_own_prefix_pct"] * n / 100
    shal_only = own - (plus1 + plus2)
    g = json.load(open(os.path.join(RES, f"k2_genuine_{a}.json")))
    assert g["entries"] == n, (a, g["entries"], n)
    p_ed = g["genuine_by_class_entries_pct"]["edit-distinct"]
    return {"n": n, "p_plus1": 100 * plus1 / n, "p_plus2": 100 * plus2 / n, "p_shal": 100 * shal_only / n,
            "dbar1": sum((y - x) * v for (x, y), v in t.items() if y - x == 1) / n,
            "dbar_all": d["delta_bar_edits_per_tape"], "mean_dT": d["mean_dT"], "p_ed": p_ed}


def mol(ax, x, y, ins, col, w=0.55, h=0.42):
    for j, s in enumerate(ins):
        ax.add_patch(Rectangle((x + j * (w + 0.06), y - h / 2), w, h, facecolor=col, edgecolor="white", lw=1.2))
        ax.text(x + j * (w + 0.06) + w / 2, y, s, ha="center", va="center", fontsize=7.5, color="white")


def panel_a(fig):
    ax = fig.add_axes([0.03, 0.56, 0.94, 0.36]); ax.set_xlim(0, 20); ax.set_ylim(0, 6.4); ax.axis("off")
    fig.text(0.03, 0.935, "a   Two states of one tape in one cell: transcripts from before and after the latest edit",
             fontsize=11.5, weight="bold", color=INK)
    # DNA timeline
    y0 = 5.4
    ax.annotate("", xy=(11.2, y0), xytext=(0.4, y0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.3))
    ax.text(0.4, y0 + 0.45, "the tape in the genome (DNA)", fontsize=9, color=MUTED)
    ax.text(11.3, y0, "harvest", fontsize=8.5, color=INK, va="center")
    mol(ax, 1.2, y0 - 0.7, ["a1", "a2"], OLD)
    ax.plot([5.4, 5.4], [y0 - 0.25, y0 + 0.25], color=INK, lw=1.5)
    ax.text(5.4, y0 + 0.45, "edit: a3 written", fontsize=8.5, color=INK, ha="center")
    mol(ax, 6.2, y0 - 0.7, ["a1", "a2", "a3"], NEW)
    # transcripts
    ax.text(0.4, 3.75, "RNA made before the edit is still in the cell at harvest; RNA made after carries one more insert",
            fontsize=8.5, color=MUTED)
    for k, x in enumerate([1.0, 2.6]):
        mol(ax, x, 3.05 - 0.55 * (k % 2), ["a1", "a2"], OLD, w=0.42, h=0.34)
    for k, x in enumerate([6.0, 7.9, 9.6]):
        mol(ax, x, 3.05 - 0.55 * (k % 2), ["a1", "a2", "a3"], NEW, w=0.42, h=0.34)
    ax.text(0.4, 1.75, "each RNA molecule gets its own UMI ⇒ both states OWN their UMIs (ω ≥ 0.95, K2)", fontsize=8.5,
            color=INK)
    # what the pipelines do
    xt = 12.6
    ax.text(xt, 5.85, "What happens to this cell × tape", fontsize=9.5, color=INK, weight="bold")
    ax.text(xt, 5.3, "Park (winner-take-all): keep the state with MORE UMIs", fontsize=8.5, color=INK)
    ax.text(xt + 0.3, 4.85, "→ older a1 a2 wins when its RNA happens to be more abundant;\n   in Initial the winner is the "
            "shallower state 58% of the time", fontsize=8, color=MUTED, va="top")
    ax.text(xt, 3.85, "Rule adopted (Justin, 2026-11-06):", fontsize=8.5, color=INK, weight="bold")
    ax.text(xt + 0.3, 3.45, "both qualify (≥ 2 UMIs, ω ≥ 0.95), all shared inserts identical,\n"
            "depths differ by ONE  ⇒  keep the deeper, drop the shallower", fontsize=8, color=INK, va="top")
    ax.text(xt + 0.3, 2.45, "the deeper state is the tape's DNA at harvest; the shallower one is\nan echo of an earlier "
            "state, not a second record", fontsize=8, color=MUTED, va="top")
    ax.text(xt, 1.45, "Not excluded: a second copy one edit behind (lineage test, K3).\nSteps of ≥ 2 edits are outside "
            "the rule (11–19% of deeper cases).", fontsize=7.8, color=OLD, va="top")


def panel_b(fig, D):
    fig.text(0.03, 0.50, "b   How much of the second-molecule problem the prefix rule solves",
             fontsize=11.5, weight="bold", color=INK)
    fig.text(0.03, 0.488, "% of all evaluable cell × tape entries (denominator per arm in brackets). Both bars count only\nsecond "
             "molecules that OWN their UMIs (≥ 2 UMIs, ω ≥ 0.95).", fontsize=8.5, color=MUTED, va="top")
    fig.text(0.03, 0.452, "Thick bar: a prefix pair (T's insert at every shared site, different depth) — the prefix rule "
             "resolves it; only blue changes Park's call.\nThin bar: an EDIT-DISTINCT second molecule (≥ 2 nt at an in-alphabet "
             "site) — the prefix rule cannot resolve it, so it goes to the\ncopy vs ambient handling. One entry can hold both; "
             "the bars are not a partition.", fontsize=8, color=MUTED, va="top")
    ax = fig.add_axes([0.13, 0.06, 0.36, 0.265])
    for i, (a, day) in enumerate(ARMS[::-1]):
        v = D[a]
        segs = [(v["p_plus1"], NEW), (v["p_plus2"], OLD), (v["p_shal"], GREY)]
        left = 0
        for w, c in segs:
            ax.barh(i + 0.12, w, left=left, color=c, height=0.46, edgecolor=SURF, lw=1)
            left += w
        ax.barh(i - 0.3, v["p_ed"], color=EDC, height=0.2, edgecolor=SURF, lw=0.6)
        ax.text(-0.3, i + 0.12, f"{a} · d{day}", ha="right", va="center", fontsize=8.5, color=INK)
        ax.text(-0.3, i - 0.22, f"({v['n'] / 1e6:.2f} M)" if v["n"] >= 1e6 else f"({v['n'] / 1e3:,.0f} k)", ha="right",
                va="center", fontsize=7.5, color=MUTED)
        ax.text(left + 0.25, i + 0.12, f"prefix pair: {left:.2f}%  (call changes in {v['p_plus1']:.2f}%)", va="center",
                fontsize=8, color=INK)
        ax.text(v["p_ed"] + 0.25, i - 0.3, f"edit-distinct: {v['p_ed']:.2f}%", va="center", fontsize=8, color=EDC)
    ax.set_xlim(0, 27); ax.set_ylim(-0.6, len(ARMS) - 0.4); ax.set_yticks([])
    ax.set_xlabel("% of cell × tape entries holding such a second molecule", fontsize=8.5)
    ax.tick_params(labelsize=8, colors=MUTED)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(FAINT)
    hs = [Patch(color=NEW, label="winner one edit shallower → rule takes the deeper (call changes)"),
          Patch(color=OLD, label="winner ≥ 2 edits shallower → outside the rule"),
          Patch(color=GREY, label="winner already the deeper → rule drops the shallower (call unchanged)"),
          Patch(color=EDC, label="thin: edit-distinct second molecule → copy vs ambient handling (not the prefix rule)")]
    ax.legend(handles=hs, fontsize=7.8, frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1)


def panel_c(fig, D):
    fig.text(0.58, 0.50, "c   Depth the rule restores, by harvest day", fontsize=11.5, weight="bold", color=INK)
    fig.text(0.58, 0.478, "Mean over ALL entries of (deeper − winner), edits per tape; 0 = no change.",
             fontsize=8.5, color=MUTED)
    ax = fig.add_axes([0.62, 0.06, 0.33, 0.38])
    jit = {"Mouse1": -1.2, "Mouse2": 0, "Mouse3": 1.2}
    for a, day in ARMS:
        v = D[a]; x = day + jit.get(a, 0)
        ax.plot([x, x], [v["dbar1"], v["dbar_all"]], color=FAINT, lw=1.2, zorder=1)
        ax.scatter(x, v["dbar1"], s=60, color=NEW, edgecolor=SURF, lw=1, zorder=3)
        ax.scatter(x, v["dbar_all"], s=50, facecolor=SURF, edgecolor=OLD, lw=1.5, zorder=3)
        if day < 45:
            ax.text(x + 1.0, v["dbar_all"] + 0.006, f"{a}\n{v['dbar1']:.3f}", fontsize=7.5, color=INK, va="bottom")
    ax.text(43.5, 0.022, "Mouse1 / 2 / 3\n" + " / ".join(f"{D[m]['dbar1']:.3f}" for m in ("Mouse1", "Mouse2", "Mouse3")),
            fontsize=7.5, color=INK, ha="right", va="bottom")
    ax.set_xlim(5, 50); ax.set_ylim(-0.005, 0.17); ax.set_xticks([10, 24, 45])
    ax.set_xlabel("harvest day", fontsize=8.5); ax.set_ylabel("edits per tape restored", fontsize=8.5)
    ax.tick_params(labelsize=8, colors=MUTED)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(FAINT)
    ax.scatter([], [], s=60, color=NEW, label="one-edit rule (adopted)")
    ax.scatter([], [], s=50, facecolor=SURF, edgecolor=OLD, lw=1.5, label="any step (deepest state)")
    ax.legend(fontsize=7.8, frameon=False, loc="upper right")
    ax.text(0.98, 0.70, "Pre-set materiality for the rate clock:\nday-10 minus day-45 ≥ 0.1 ⇒ material,\n< 0.03 ⇒ immaterial.\n"
            f"One-edit rule: {D['Initial']['dbar1']:.3f} − ≤ {max(D[m]['dbar1'] for m in ('Mouse1', 'Mouse2', 'Mouse3')):.3f}"
            " ⇒ just\nbelow material (between the lines).",
            transform=ax.transAxes, fontsize=7.6, color=INK, ha="right", va="top")


def main():
    D = {a: load(a) for a, _ in ARMS}
    fig = plt.figure(figsize=(16, 11), dpi=200); fig.patch.set_facecolor(SURF)
    panel_a(fig); panel_b(fig, D); panel_c(fig, D)
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
