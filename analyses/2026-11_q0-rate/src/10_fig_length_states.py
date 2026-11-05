"""Fig L: tape length and editing state across the experiment (proposal approved 2026-11-05, notes/q0_draft.md).
Plots only Step 1M aggregates (results/closed_<arm>.json, closed_pertape_<arm>.tsv.gz); no reads, no new data pass.

Entry = Step5 winner row per (cell, tape), our EditTable cells, 166 tapes; parsed (unparsed NA rows dropped upstream).
m = monomer_num (sites present), d = called depth (sites filled).  Kept = non-read-through and junk-free.
States: U d=0 | O m=6,1<=d<6 | F m=6=d | C m=d<6 (closed short) | P 1<=d<m<6 (short, open) | X m>=7 | excluded = RT + junk.
Sites left:  r = m - d (U, O, P),  r = 0 (C, F);  our 6-site model's r6 = 6 - d (0 for F);  m >= 7 excluded from both.
Writes figures/q0_L_{a..e}_*.png and results/length_states_summary.json (aggregates only).
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
ARMS = [("Initial", 10, "in vitro"), ("Subclone", 24, "in vitro"), ("Mouse1", 45, "in vivo"),
        ("Mouse2", 45, "in vivo"), ("Mouse3", 45, "in vivo")]
INK, MUTED, FAINT, SURF = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb"
SCOL = {"U": "#d9d8d2", "O": "#8fb3de", "P": "#f0b27a", "C": "#c0392b", "F": "#104281", "X": "#9b7fbf",
        "excl": "#eeeeea"}
SNAME = {"U": "unedited", "O": "open, 6 sites", "P": "short, still open", "C": "closed short",
         "F": "full, 6 of 6", "X": "> 6 sites", "excl": "excluded (read-through / junk)"}
FOCAL = {"GTTGCGTGTT": ("typical tape", "#2a78d6"), "TTTGGTTCAC": ("outlier tape", "#d0602e")}
FOOT = ("Entries = the dominant (winner) molecule per cell × tape, captured tapes only.  Arms are different "
        "populations, not one population followed in time.  A tape closed after one edit parses as 'unparsed' and is "
        "not shown.")


def xlabels():
    return [f"{a}\nday {d}\n({v})" for a, d, v in ARMS]


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8.5)


def main():
    js = {a: json.load(open(os.path.join(RES, f"closed_{a}.json"))) for a, _, _ in ARMS}
    pt = {a: pd.read_csv(os.path.join(RES, f"closed_pertape_{a}.tsv.gz"), sep="\t").set_index("tape")
          for a, _, _ in ARMS}
    summ = {}

    # ---------- L-a: composition ----------
    comp = {}
    for a, _, _ in ARMS:
        j = js[a]
        tot = j["parsed_entries"]
        c = {s: 100 * j["state_counts"][s] / tot for s in ["U", "O", "P", "C", "F", "X"]}
        c["excl"] = 100 * (tot - j["kept_nonrt_junkfree"]) / tot
        comp[a] = c
    summ["composition_pct_of_parsed_entries"] = comp
    fig, ax = plt.subplots(figsize=(10, 6.2), dpi=200)
    fig.patch.set_facecolor(SURF)
    order = ["U", "O", "P", "C", "F", "X", "excl"]
    x = np.arange(len(ARMS))
    bottom = np.zeros(len(ARMS))
    for s in order:
        v = np.array([comp[a][s] for a, _, _ in ARMS])
        ax.bar(x, v, bottom=bottom, color=SCOL[s], width=0.62, label=SNAME[s], edgecolor="white", lw=0.6)
        for i, vi in enumerate(v):
            if vi >= 4:
                ax.text(x[i], bottom[i] + vi / 2, f"{vi:.0f}", ha="center", va="center", fontsize=8,
                        color="white" if s in ("C", "F") else INK)
        bottom += v
    pc = [comp[a]["P"] + comp[a]["C"] for a, _, _ in ARMS]
    for i, v in enumerate(pc):
        ax.text(x[i], 101.5, f"short: {v:.0f}%", ha="center", fontsize=8.5, color=SCOL["C"], weight="bold")
    ax.set_xticks(x); ax.set_xticklabels(xlabels(), fontsize=8.5)
    ax.set_ylim(0, 106); ax.set_ylabel("% of parsed entries (cell × tape)", fontsize=9)
    ax.legend(handles=ax.get_legend_handles_labels()[0][::-1], labels=[SNAME[s] for s in order][::-1],
              fontsize=8, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    style(ax)
    ax.set_title("L-a  What state are the tapes in?   (short = P + C; a 6-site model expects 0)", fontsize=10.5,
                 loc="left", color=INK)
    fig.text(0.01, 0.01, FOOT, fontsize=7, color=MUTED, wrap=True)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(os.path.join(FIG, "q0_L_a_state_composition.png"), dpi=200, facecolor=SURF)
    plt.close(fig)

    # ---------- L-b: m x d heatmaps ----------
    rows = [2, 3, 4, 5, 6, 7]                                   # 7 = ">= 7"
    fig, axs = plt.subplots(1, len(ARMS), figsize=(17, 4.4), dpi=200, sharey=True)
    fig.patch.set_facecolor(SURF)
    heat = {}
    for ax, (a, day, v) in zip(axs, ARMS):
        jm = js[a]["joint_m_by_d"]
        kept = js[a]["kept_nonrt_junkfree"]
        H = np.zeros((len(rows), 7))
        for m, dd in jm.items():
            mi = min(int(m), 7)
            if mi < 2:
                continue
            for d, n in dd.items():
                H[rows.index(mi), int(d)] += n
        H = 100 * H / kept
        heat[a] = H.round(3).tolist()
        Hm = np.ma.masked_where(np.array([[d > (m if m < 7 else 6) for d in range(7)] for m in rows]), H)
        im = ax.imshow(Hm, cmap="Blues", vmin=0, vmax=40, aspect="auto", origin="lower")
        for i, m in enumerate(rows):
            for d in range(7):
                if Hm.mask[i, d]:
                    ax.add_patch(plt.Rectangle((d - 0.5, i - 0.5), 1, 1, color="#f2f1ec"))
                    continue
                val = H[i, d]
                if val >= 0.5:
                    ax.text(d, i, f"{val:.0f}" if val >= 1 else f"{val:.1f}", ha="center", va="center",
                            fontsize=7, color="white" if val > 22 else INK)
                if d == m and m < 7:
                    ax.add_patch(plt.Rectangle((d - 0.5, i - 0.5), 1, 1, fill=False, ec=SCOL["C"] if m < 6
                                               else SCOL["F"], lw=1.6))
        ax.add_patch(plt.Rectangle((-0.5, rows.index(6) - 0.5), 7, 1, fill=False, ec=MUTED, lw=0.8, ls="--"))
        ax.set_xticks(range(7)); ax.set_xlabel("sites filled, d", fontsize=8.5)
        ax.set_title(f"{a} · day {day}", fontsize=9.5, color=INK)
        ax.tick_params(labelsize=8)
    axs[0].set_yticks(range(len(rows))); axs[0].set_yticklabels([str(r) for r in rows[:-1]] + ["≥7"])
    axs[0].set_ylabel("sites present, m (monomer_num)", fontsize=8.5)
    cb = fig.colorbar(im, ax=axs, fraction=0.012, pad=0.01); cb.set_label("% of kept entries", fontsize=8)
    fig.suptitle("L-b  Sites present × sites filled.  Outlined diagonal = full (closed); dashed row = 6 sites, "
                 "where a 6-site model puts everything", fontsize=10.5, x=0.01, ha="left", color=INK)
    fig.savefig(os.path.join(FIG, "q0_L_b_length_by_depth.png"), dpi=200, facecolor=SURF, bbox_inches="tight")
    plt.close(fig)
    summ["joint_m_by_d_pct_of_kept"] = {"rows_m": ["2", "3", "4", "5", "6", ">=7"], "cols_d": list(range(7)),
                                        "values": heat}

    # ---------- L-b2: the same heatmaps with row / column marginals (Justin 2026-11-05) ----------
    fig, axs = plt.subplots(1, len(ARMS), figsize=(19, 5.0), dpi=200, sharey=True)
    fig.patch.set_facecolor(SURF)
    marg = {}
    for ax, (a, day, v) in zip(axs, ARMS):
        H = np.array(heat[a])
        rs, cs = H.sum(axis=1), H.sum(axis=0)                 # % with m sites present / % with d sites filled
        marg[a] = {"by_m": rs.round(2).tolist(), "by_d": cs.round(2).tolist(), "total": round(float(H.sum()), 2)}
        mask = np.array([[d > (m if m < 7 else 6) for d in range(7)] for m in rows])
        Hm = np.ma.masked_where(mask, H)
        im = ax.imshow(Hm, cmap="Blues", vmin=0, vmax=40, aspect="auto", origin="lower",
                       extent=(-0.5, 6.5, -0.5, len(rows) - 0.5))
        for i, m in enumerate(rows):
            for d in range(7):
                if mask[i, d]:
                    ax.add_patch(plt.Rectangle((d - 0.5, i - 0.5), 1, 1, color="#f2f1ec"))
                    continue
                val = H[i, d]
                if val >= 0.5:
                    ax.text(d, i, f"{val:.0f}" if val >= 1 else f"{val:.1f}", ha="center", va="center",
                            fontsize=7, color="white" if val > 22 else INK)
                if d == m and m < 7:
                    ax.add_patch(plt.Rectangle((d - 0.5, i - 0.5), 1, 1, fill=False, ec=SCOL["C"] if m < 6
                                               else SCOL["F"], lw=1.6))
        ax.add_patch(plt.Rectangle((-0.5, rows.index(6) - 0.5), 7, 1, fill=False, ec=MUTED, lw=0.8, ls="--"))
        # marginals: a Σ column on the right (by m) and a Σ row on top (by d)
        for i in range(len(rows)):
            ax.add_patch(plt.Rectangle((6.6, i - 0.5), 1.1, 1, color="#ecebe5"))
            ax.text(7.15, i, f"{rs[i]:.1f}", ha="center", va="center", fontsize=7, color=INK, weight="bold")
        for d in range(7):
            ax.add_patch(plt.Rectangle((d - 0.5, len(rows) - 0.4), 1, 0.9, color="#ecebe5"))
            ax.text(d, len(rows) + 0.05, f"{cs[d]:.1f}", ha="center", va="center", fontsize=7, color=INK,
                    weight="bold")
        ax.text(7.15, len(rows) + 0.05, "Σ", ha="center", va="center", fontsize=8, color=MUTED)
        ax.set_xlim(-0.5, 7.75); ax.set_ylim(-0.5, len(rows) + 0.55)
        ax.set_xticks(range(7)); ax.set_xlabel("sites filled, d", fontsize=8.5)
        ax.set_title(f"{a} · day {day}", fontsize=9.5, color=INK, pad=4)
        ax.tick_params(labelsize=8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[0].set_yticks(range(len(rows))); axs[0].set_yticklabels([str(r) for r in rows[:-1]] + ["≥7"])
    axs[0].set_ylabel("sites present, m (monomer_num)", fontsize=8.5)
    cb = fig.colorbar(im, ax=axs, fraction=0.012, pad=0.01); cb.set_label("% of kept entries", fontsize=8)
    fig.suptitle("L-b (with marginals)  Grey column = % of entries with m sites present (row total); grey row = % "
                 "with d sites filled (column total).  Each panel sums to 100%.", fontsize=10.5, x=0.01, ha="left",
                 color=INK)
    fig.savefig(os.path.join(FIG, "q0_L_b2_length_by_depth_marginals.png"), dpi=200, facecolor=SURF,
                bbox_inches="tight")
    plt.close(fig)
    summ["joint_m_by_d_marginals_pct_of_kept"] = marg

    # ---------- L-c: sites left ----------
    left = {}
    for a, _, _ in ARMS:
        jm = js[a]["joint_m_by_d"]
        n = r = r6 = 0
        for m, dd in jm.items():
            m = int(m)
            if m >= 7 or m < 2:
                continue
            for d, c in dd.items():
                d = int(d)
                n += c
                r += c * (0 if d == m else m - d)
                r6 += c * (6 - d)
        left[a] = {"r_true": r / n, "r_6site_model": r6 / n, "gap": (r6 - r) / n, "entries": n}
    summ["sites_left_per_tape"] = left
    fig, ax = plt.subplots(figsize=(8.5, 5.4), dpi=200)
    fig.patch.set_facecolor(SURF)
    for i, (a, _, _) in enumerate(ARMS):
        L = left[a]
        ax.plot([i, i], [L["r_true"], L["r_6site_model"]], color=FAINT, lw=3, zorder=1)
        ax.scatter(i, L["r_6site_model"], s=60, color="white", edgecolor=INK, lw=1.5, zorder=3)
        ax.scatter(i, L["r_true"], s=60, color=SCOL["C"], zorder=3)
        ax.text(i + 0.12, (L["r_true"] + L["r_6site_model"]) / 2, f"gap {L['gap']:.2f}", fontsize=8.5,
                color=INK, va="center")
    ax.scatter([], [], s=60, color="white", edgecolor=INK, lw=1.5, label="what a 6-site model assumes is left (6 − d)")
    ax.scatter([], [], s=60, color=SCOL["C"], label="actually left (m − d; 0 if full or closed)")
    ax.set_xticks(range(len(ARMS))); ax.set_xticklabels(xlabels(), fontsize=8.5)
    ax.set_ylabel("writable sites left (sites per tape)", fontsize=9)
    ax.set_ylim(0, max(v["r_6site_model"] for v in left.values()) * 1.15)
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    style(ax)
    ax.set_title("L-c  How much recording capacity is left?   (gap = capacity a 6-site model wrongly counts)",
                 fontsize=10, loc="left", color=INK)
    fig.text(0.01, 0.01, "Kept entries with m ≤ 6.  " + FOOT, fontsize=6.8, color=MUTED, wrap=True)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(os.path.join(FIG, "q0_L_c_sites_left.png"), dpi=200, facecolor=SURF)
    plt.close(fig)

    # ---------- L-d: per-tape slope chart ----------
    def s_of(df):
        ed = df[["O", "F", "C", "P"]].sum(axis=1)
        return 100 * (df["P"] + df["C"]) / ed.where(ed >= 50)
    mice = sum(pt[a][["U", "O", "F", "C", "P", "X"]] for a in ["Mouse1", "Mouse2", "Mouse3"])
    S = pd.DataFrame({"d10": s_of(pt["Initial"]), "d24": s_of(pt["Subclone"]), "d45": s_of(mice)}).dropna()
    summ["per_tape_short_share_pct"] = {"tapes": int(len(S)), "median": S.median().round(2).to_dict(),
                                        "q10": S.quantile(0.1).round(2).to_dict(),
                                        "q90": S.quantile(0.9).round(2).to_dict()}
    fig, ax = plt.subplots(figsize=(7.5, 6), dpi=200)
    fig.patch.set_facecolor(SURF)
    xs = [0, 1, 2]
    for z, r in S.iterrows():
        if z in FOCAL:
            continue
        ax.plot(xs, r.values, color=FAINT, lw=0.7, alpha=0.8)
    ax.plot(xs, S.median().values, color=INK, lw=2.6, label="median tape")
    for z, (lab, col) in FOCAL.items():
        if z in S.index:
            ax.plot(xs, S.loc[z].values, color=col, lw=2, marker="o", label=lab)
    ax.set_xticks(xs); ax.set_xticklabels(["day 10\nInitial", "day 24\nSubclone", "day 45\nmice pooled"], fontsize=8.5)
    ax.set_ylabel("short share s (% of the tape's edited entries with m < 6)", fontsize=9)
    ax.set_ylim(0, 100)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    style(ax)
    ax.set_title(f"L-d  Each tape's short share over time ({len(S)} tapes, ≥ 50 edited entries per arm)",
                 fontsize=10, loc="left", color=INK)
    fig.text(0.01, 0.01, "Flat lines = fixed per-tape length; a shared rise = an experiment-wide process.  "
             "Arms are different populations.", fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(os.path.join(FIG, "q0_L_d_per_tape_short_share.png"), dpi=200, facecolor=SURF)
    plt.close(fig)

    # ---------- L-e: capture check ----------
    fig, ax = plt.subplots(figsize=(9, 5), dpi=200)
    fig.patch.set_facecolor(SURF)
    cols = ["#8fb3de", "#2a78d6", "#5a5a56", "#104281", "#c0392b"]
    capq = {}
    for (a, day, _), col in zip(ARMS, cols):
        q = js[a]["capture_quintiles"]
        y = [100 * q[str(i)]["closed_share"] for i in range(1, 6)]
        capq[a] = [round(v, 2) for v in y]
        ax.plot(range(1, 6), y, marker="o", color=col, lw=1.8, label=f"{a} (day {day})")
    summ["closed_share_by_capture_quintile_pct"] = capq
    ax.set_xticks(range(1, 6)); ax.set_xticklabels(["1\nlowest", "2", "3", "4", "5\nhighest"], fontsize=8.5)
    ax.set_xlabel("cell capture quintile (total tape UMIs, ranked within arm)", fontsize=9)
    ax.set_ylabel("closed short, % of sub-full edited entries", fontsize=9)
    ax.set_ylim(0, 100)
    ax.legend(fontsize=8, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    style(ax)
    ax.set_title("L-e  Is 'closed short' a capture artefact?  (flat = no)", fontsize=10, loc="left", color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "q0_L_e_capture_check.png"), dpi=200, facecolor=SURF)
    plt.close(fig)

    json.dump(summ, open(os.path.join(RES, "length_states_summary.json"), "w"), indent=1)
    print(json.dumps({"composition": {a: {k: round(v, 1) for k, v in c.items()} for a, c in comp.items()},
                      "sites_left": {a: {k: (round(v, 3) if isinstance(v, float) else v) for k, v in L.items()}
                                     for a, L in left.items()},
                      "per_tape": summ["per_tape_short_share_pct"]}, indent=1))


if __name__ == "__main__":
    main()
