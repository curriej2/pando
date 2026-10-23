#!/usr/bin/env python3
r"""
25_fig_profiles.py -- collect 24_profile_shapes.py, classify each profile by the pre-registered reading rule, draw.

Approved by Justin 2026-10-21 (../CLAUDE.md section 9). Reading rule (fixed before the run):
  shelf on a side      P at that grid end > -0.5 nats         (the prior sets that tail)
  pinned               P < -1.92 at both grid ends
  exact symmetry       |P| < 1e-4 across the whole grid
  trade                some grid point with S < -1.92 while P > -0.5
  width / prior SD     < 0.2 prior negligible, > 1 prior dominates, between: report sensitivity
  abandon              best minus second-best start > 0.5 nats at > 10% of a profile's points, or a truth check fails
P = profile drop, S = slice drop (nats, <= 0); the 95% width is the extent of {P >= -1.92} in sampled units (open if it
touches a grid end). Prior SDs from notes G.4.41: u_Lambda 0.5, u_Gamma 1.0 (no proposed prior for the others).

Outputs: results/profile_shapes_summary.json; figures/fig_profiles_main.png (Lam, Gam, three symmetry checks),
figures/fig_profiles_tape_cell.png (r, alpha, beta), figures/fig_height_slices.png.
usage: 25_fig_profiles.py [--smoke]
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
FIG = HERE.parent / "figures"
PRIOR = {"logLam": (math.log(4), 0.5), "logGam": (math.log(0.06), 1.0), "sym_Lr": (math.log(4), 0.5)}
LABEL = {"logLam": r"$\log\Lambda_T$ (edits/tape)", "logGam": r"$\log\Gamma_T$ (silencing exposure)",
         "logr_fast": r"$\log r_z$, fastest tape", "logr_med": r"$\log r_z$, median tape",
         "logr_slow": r"$\log r_z$, slowest tape", "alpha_miss": r"$\alpha_c$, most-missing cell",
         "alpha_med": r"$\alpha_c$, median cell", "beta_hi": r"$\beta_z$, highest-dropout tape",
         "beta_med": r"$\beta_z$, median tape", "sym_ab": r"symmetry: shift $\alpha+c$, $\beta-c$",
         "sym_Lr": r"symmetry: $\log\Lambda_T$, mean $\log r$ free",
         "sym_W": r"symmetry: rate-shape log ratio, heights free"}
C_P, C_S, C_PR = "#1f4e8c", "#d9822b", "#888888"


def width95(grid, P):
    ok = P >= -1.92
    if not ok.any():
        return None, False
    idx = np.where(ok)[0]
    lo_i, hi_i = idx[0], idx[-1]
    open_ = lo_i == 0 or hi_i == len(grid) - 1

    def cross(i, j):                      # linear interpolation of the -1.92 crossing between grid i (in) and j (out)
        return grid[i] + (grid[j] - grid[i]) * (P[i] + 1.92) / (P[i] - P[j])
    lo = grid[0] if lo_i == 0 else cross(lo_i, lo_i - 1)
    hi = grid[-1] if hi_i == len(grid) - 1 else cross(hi_i, hi_i + 1)
    return float(hi - lo), bool(open_)


def classify(d):
    g, P, S = np.array(d["grid"]), np.array(d["P"]), np.array(d["S"])
    tags = []
    if np.max(np.abs(P)) < 1e-4:
        tags.append("exact symmetry")
    else:
        left, right = P[0] > -0.5, P[-1] > -0.5
        if left and right:
            tags.append("flat across grid")
        elif left:
            tags.append("left shelf")
        elif right:
            tags.append("right shelf")
        elif P[0] < -1.92 and P[-1] < -1.92:
            tags.append("pinned")
        else:
            tags.append("weakly bounded")
        if np.any((S < -1.92) & (P > -0.5)):
            tags.append("trade")
    w, open_ = width95(g, P)
    w_method = "grid"
    if w is None:
        # narrower than the grid spacing: parabola through the three highest grid points (disclosed fallback,
        # added after seeing the smoke run; a curvature estimate, not a measured crossing)
        i = int(np.argmax(P))
        i = min(max(i, 1), len(g) - 2)
        c2 = np.polyfit(g[i - 1:i + 2], P[i - 1:i + 2], 2)[0]
        if c2 < 0:
            w, w_method = float(2 * math.sqrt(1.92 / -c2)), "parabola"
    prior_sd = PRIOR.get(d["profile"], (None, None))[1]
    return dict(task=d["task"], profile=d["profile"], Lam_T=d["Lam_T"], Hbar=d["Hbar"], index=d["index"],
                cls=", ".join(tags), P_left=float(P[0]), P_right=float(P[-1]),
                width95=w, width_open=open_, width_method=w_method, prior_sd=prior_sd,
                width_over_prior_sd=(None if (w is None or prior_sd is None) else w / prior_sd),
                truth_check=d["truth_check_pass"],
                frac_best_alone=d.get("frac_points_best_alone_gt_0p5"),
                max_best_minus_second=float(np.max(d["best_minus_second"])) if "best_minus_second" in d else None,
                frac_AB_gt_0p5=d["frac_points_disagree_gt_0p5"], max_AB=d["max_sweep_disagreement"],
                abandon=bool((d.get("frac_points_best_alone_gt_0p5", 0) > 0.10) or not d["truth_check_pass"]),
                seconds=d["seconds"])


def panel(ax, d, show_prior=True):
    g, P, S = np.array(d["grid"]), np.array(d["P"]), np.array(d["S"])
    ax.axhline(-1.92, color="#bbbbbb", lw=1, zorder=0)
    if show_prior and d["profile"] in PRIOR:
        mu, s = PRIOR[d["profile"]]
        gg = np.linspace(g[0], g[-1], 200)
        ax.plot(gg, -(gg - mu) ** 2 / (2 * s * s), ls=":", color=C_PR, lw=1.5, label="log prior (§G.4.41)")
    ax.plot(g, np.maximum(S, -10.5), ls="--", color=C_S, lw=1.5, label="slice (others at truth)")
    ax.plot(g, np.maximum(P, -10.5), color=C_P, lw=2, marker="o", ms=3, label="profile (others re-fitted)")
    if np.isfinite(d["phi_true"]) and g[0] <= d["phi_true"] <= g[-1]:
        ax.axvline(d["phi_true"], color="black", lw=0.8, ls=(0, (2, 2)))
    ax.set_ylim(-10.5, 0.6)
    ax.set_xlim(g[0], g[-1])
    ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)


def grid_fig(rows, by, cols, path, title):
    fig, axes = plt.subplots(len(rows), len(cols), figsize=(3.3 * len(cols), 2.3 * len(rows) + 1.2), squeeze=False)
    for i, prof in enumerate(rows):
        for j, ds in enumerate(cols):
            ax = axes[i, j]
            d = by.get((prof, ds))
            if d is None:
                ax.set_axis_off()
                continue
            panel(ax, d)
            c = classify(d)
            ax.text(0.02, 0.04, c["cls"], transform=ax.transAxes, fontsize=7.5, color="#333333")
            if i == 0:
                ax.set_title(rf"$\Lambda_T$={ds[0]}, $\bar H$={ds[1]:g}", fontsize=10)
            if j == 0:
                ax.set_ylabel("drop from max (nats)", fontsize=8)
            ax.set_xlabel(LABEL[prof], fontsize=8)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, fontsize=9, frameon=False, bbox_to_anchor=(0.5, 0.995))
    fig.suptitle(title, y=0.965, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def height_fig(ds_list, by, path):
    fig, axes = plt.subplots(3, len(ds_list), figsize=(3.3 * len(ds_list), 7.5), squeeze=False)
    for j, ds in enumerate(ds_list):
        d = by.get(("logLam", ds))
        if d is None or "height_slices" not in d:
            continue
        for i, hs in enumerate(d["height_slices"]):
            ax = axes[i, j]
            g = np.array(hs["grid"]); L = np.array(hs["loglik"])
            ax.axhline(-1.92, color="#bbbbbb", lw=1, zorder=0)
            ax.plot(1 - g, np.maximum(L - L.max(), -10.5), color=C_S, ls="--", lw=1.5)
            ax.axvline(1 - hs["t_true"], color="black", lw=0.8, ls=(0, (2, 2)))
            ax.set_ylim(-10.5, 0.6)
            ax.set_xlim(1 - hs["t_hi"], 1 - hs["t_lo"])
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=8)
            ax.set_xlabel(f"height of node {hs['node']} (true-time quantile {hs['quantile']}, "
                          f"{hs['n_desc_tips']} tips)", fontsize=7.5)
            if j == 0:
                ax.set_ylabel("slice drop (nats)", fontsize=8)
            if i == 0:
                ax.set_title(rf"$\Lambda_T$={ds[0]}, $\bar H$={ds[1]:g}", fontsize=10)
    fig.suptitle("Node-height slices (all else at truth); x-range = between the node's children and its parent",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    tag = "smoke_" if a.smoke else ""
    files = sorted((RES / "profile_shapes").glob(f"{tag}task*.json"))
    if not a.smoke:
        files = [f for f in files if not f.name.startswith("smoke_")]
    ds = [json.loads(f.read_text()) for f in files]
    by = {(d["profile"], (d["Lam_T"], d["Hbar"])): d for d in ds}
    cols = sorted({(d["Lam_T"], d["Hbar"]) for d in ds})
    rows_c = [classify(d) for d in ds]
    summary = dict(note="Profile/slice likelihood shapes on ONE simulated clone (library tree n=210, rho=0.1, "
                        "theta=0.3, k=30). Classes, not posterior widths (profile != marginal). "
                        "Reading rule in 25_fig_profiles.py docstring.",
                   tasks=len(ds), abandon_any=any(r["abandon"] for r in rows_c), rows=rows_c)
    FIG.mkdir(exist_ok=True)
    (RES / f"{tag}profile_shapes_summary.json").write_text(json.dumps(summary, indent=1))
    grid_fig(["logLam", "logGam", "sym_Lr", "sym_ab", "sym_W"], by, cols, FIG / f"{tag}fig_profiles_main.png",
             "Likelihood shape: editing amount, silencing exposure, three symmetry checks")
    grid_fig(["logr_fast", "logr_med", "logr_slow", "alpha_miss", "alpha_med", "beta_hi", "beta_med"], by, cols,
             FIG / f"{tag}fig_profiles_tape_cell.png", "Likelihood shape: tape speeds, cell and tape dropout offsets")
    height_fig(cols, by, FIG / f"{tag}fig_height_slices.png")
    for r in rows_c:
        print(f"{r['profile']:11s} Lam={r['Lam_T']} H={r['Hbar']:<4g} {r['cls']:28s} "
              f"P_left={r['P_left']:9.3f} P_right={r['P_right']:9.3f} w95={r['width95']} "
              f"w/sd={r['width_over_prior_sd']} best-alone={r['frac_best_alone']} truth={r['truth_check']}")


if __name__ == "__main__":
    main()
