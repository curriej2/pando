#!/usr/bin/env python3
r"""
05_park_report.py -- Table A of the benchmark (engine CLAUDE.md section 12): Park's published pipeline on the 1,200 simulated
clones. Per clone: k_sel = Park's automated seeding count (Step7g: walk out from k_min while bootstrap support >= 0.95), the
truth m^F (Fitch, lung root, on the true tree), and RF(7d parsimony tree, truth) / 2(n-2) (0 = identical, 1 = no shared clade).
Reading rule: k_sel = m^F correct; k_sel < m^F under-count (the "single founder" false negative when m^F >= 2); k_sel > m^F
over-count. A cell with < 50% correct is a failure region (target for later runs of ours).
Writes results/park_tableA.tsv, results/park_perclone.tsv, figures/fig_park_confusion.png.
"""
from __future__ import annotations

import json
import pathlib
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
SIMS = ROOT / "results" / "sims"
TREES = ROOT / "park_out" / "work" / "trees"
FIG = ROOT / "figures"
PATTERNS = ["E", "L", "EE", "EL", "LL", "EEE", "EEL", "ELL", "LLL"]


def newick_clades(text, n):
    text = re.sub(r":[0-9eE.+\-]+", "", text.strip().rstrip(";"))
    pos, out = 0, set()

    def node():
        nonlocal pos
        if text[pos] == "(":
            pos += 1
            m = node()
            while text[pos] == ",":
                pos += 1
                m |= node()
            pos += 1
            while pos < len(text) and text[pos] not in ",)":
                pos += 1
            out.add(m)
            return m
        mm = re.match(r"[^,()]+", text[pos:])
        pos += len(mm.group(0))
        return 1 << int(mm.group(0).rsplit("_c", 1)[1])

    root = node()
    out.discard(root)
    return frozenset(x for x in out if bin(x).count("1") > 1)


def true_clades(parent, n):
    mask = [0] * len(parent)
    for v in range(n):
        mask[v] = 1 << v
    for v in range(len(parent) - 1):                                 # library convention: children before parents
        mask[parent[v]] |= mask[v]
    return frozenset(mask[v] for v in range(n, len(parent) - 1))


def main():
    rows = [dict(zip(h, l.rstrip("\n").split("\t"))) for h in [None] for l in []]
    lines = (SIMS / "manifest.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    per = []
    for l in lines[1:]:
        r = dict(zip(head, l.split("\t")))
        meta = json.loads((TREES / f"{r['clone']}_Sim" / "meta.json").read_text())
        arr = np.load(SIMS / f"{r['clone']}.npz")
        n = int(r["n"])
        rf = len(newick_clades((TREES / f"{r['clone']}_Sim" / "mp_tree.nwk").read_text(), n) ^ true_clades(arr["parent"], n))
        per.append(dict(r, k_sel=int(meta["seeding_count_selected"]), k_min=int(meta["step7f_k_min"]),
                        rf_norm=rf / (2 * (n - 2)), mp_score=meta["mp_score_final"]))
    keys = ["clone", "gen", "rho", "rho_L", "n_L", "pattern", "rep", "clock", "ours", "m", "mF", "n", "n_liver", "k_sel",
            "k_min", "rf_norm", "mp_score"]
    with open(ROOT / "results" / "park_perclone.tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for p in per:
            fh.write("\t".join(str(p[k]) for k in keys) + "\n")
    cells = {}
    for p in per:
        setting = f"rho {p['rho']}" if p["gen"] == "a" else f"rho_L {p['rho_L']}, n_L {p['n_L']}"
        cells.setdefault((p["gen"], setting, p["clock"], p["pattern"]), []).append(p)
    out = ["gen\tsetting\tclock\tpattern\tclones\tmF_median\tcorrect_pct\tunder_pct\tover_pct\tRF_norm_median"]
    for key in sorted(cells, key=lambda k: (k[0], k[1], k[2], PATTERNS.index(k[3]))):
        ps = cells[key]
        kf = np.array([(p["k_sel"], int(p["mF"])) for p in ps])
        out.append("\t".join(map(str, key)) + f"\t{len(ps)}\t{np.median(kf[:, 1]):g}\t{100 * np.mean(kf[:, 0] == kf[:, 1]):.0f}"
                   f"\t{100 * np.mean(kf[:, 0] < kf[:, 1]):.0f}\t{100 * np.mean(kf[:, 0] > kf[:, 1]):.0f}"
                   f"\t{np.median([p['rf_norm'] for p in ps]):.3f}")
    (ROOT / "results" / "park_tableA.tsv").write_text("\n".join(out) + "\n")
    print("\n".join(out))
    # figure: per (gen-setting, clock) panel, stacked bars of correct / under / over by pattern
    FIG.mkdir(exist_ok=True)
    panels = sorted({(k[0], k[1], k[2]) for k in cells})
    fig, axes = plt.subplots(len(panels) // 2, 2, figsize=(12, 2.6 * (len(panels) // 2)), sharey=True)
    for ax, (g, s, c) in zip(axes.flat, panels):
        pats = [pt for pt in PATTERNS if (g, s, c, pt) in cells]
        x = np.arange(len(pats))
        vals = np.array([[np.mean([p["k_sel"] == int(p["mF"]) for p in cells[(g, s, c, pt)]]),
                          np.mean([p["k_sel"] < int(p["mF"]) for p in cells[(g, s, c, pt)]]),
                          np.mean([p["k_sel"] > int(p["mF"]) for p in cells[(g, s, c, pt)]])] for pt in pats])
        bottom = np.zeros(len(pats))
        for j, (lab, col) in enumerate((("correct", "#1f4e8c"), ("under-count", "#d9822b"), ("over-count", "#888888"))):
            ax.bar(x, vals[:, j], bottom=bottom, color=col, edgecolor="white", linewidth=1.5, label=lab)
            bottom += vals[:, j]
        ax.axhline(0.5, color="black", lw=0.6, ls=":")
        ax.set_xticks(x, pats, fontsize=8)
        ax.set_title(f"generator {g}, {s}, clock {c}", fontsize=9)
        ax.set_ylim(0, 1)
    axes.flat[0].legend(fontsize=7, loc="lower left")
    for ax in axes[:, 0]:
        ax.set_ylabel("share of clones")
    fig.suptitle("Park's selected seeding count vs the truth (Fitch count on the true tree), by migration timing "
                 "(E = days 12–20, L = days 31–40)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_park_confusion.png", dpi=150)


if __name__ == "__main__":
    main()
