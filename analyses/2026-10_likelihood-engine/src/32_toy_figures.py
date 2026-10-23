#!/usr/bin/env python3
r"""
32_toy_figures.py -- the toy's figures (../CLAUDE.md section 10, approved 2026-10-22), from whatever draws exist in
results/toy/ (each configuration truncated to its shortest chain, as in 31_toy_report.py).

fig_toy_c1.png       C1: quantile-quantile, NUTS with the likelihood off vs 29_exact_prior, for 3 node heights (root,
                     median-depth node, shallowest node) and the 9 parameter coordinates. Blue = correct target;
                     orange = node Jacobian dropped (the provoked failure; node panels only).
fig_toy_heights.png  posterior vs truth for the 209 node heights, stage D, both clones: median and equal-tailed 95%
                     interval against the true height; intervals that miss the truth in orange.
fig_toy_params.png   prior vs posterior per parameter, stage D, both clones, truth as a vertical line. Each curve is
                     scaled to its own peak (posteriors are 10-100x narrower than priors).
fig_toy_shelf.png    the shelf: Hbar posterior over its Beta(1, 10) prior, as densities per unit log10 Hbar (on one
                     scale, so the prior's left-tail slope is visible in the posterior); profile data edge 0.47% marked.
fig_toy_traces.png   stage D, Hbar 0.10: traces of log pi, mu, mean logit, Lam_T (5 chains); the mode-start chain's
                     warm-up log pi against the D/2 expectation; energy histograms (E-BFMI).
"""
from __future__ import annotations

import importlib.util
import json
import math
import pathlib
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
TOY = HERE.parent / "results" / "toy"
FIG = HERE.parent / "figures"
C_A, C_B, C_PR, C_T = "#1f4e8c", "#d9822b", "#888888", "black"
CHAIN_COLS = ["#1f4e8c", "#d9822b", "#6a9f3a", "#8c3b8c", "#555555"]
EDGE = 0.0047                                    # profile data edge at Lam_T 5.5, Hbar 0 (README Session 27)


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def runs(tasks):
    out = []
    for t in tasks:
        j, z = TOY / f"task{t:02d}.json", TOY / f"task{t:02d}.npz"
        if j.exists() and z.exists():
            meta = json.loads(j.read_text())
            if meta.get("n_done"):
                with np.load(z) as f:
                    out.append((meta, {k: f[k] for k in f.files}))
    return out


def stacked(rs, key):
    m = min(len(a["logdensity"]) for _, a in rs)
    return np.stack([a[key][:m] for _, a in rs])


def ids(rows, **kw):
    return [i for i, r in enumerate(rows) if all(r[k] == v for k, v in kw.items())]


def fig_c1(rows, S, X, T31):
    B = S.p24.build(210, 5.5, 0.10, False)
    b, d, rho = S.tree_rc(210)
    rng = np.random.default_rng(31)
    H = X.draw_heights(B["parent"], 210, b, d, rho, 20000, rng)
    exact = {f"h{j}": H[:, j] for j in range(H.shape[1])}
    exact.update(X.draw_params(S.PRIOR, 210, S.K, 20000, rng))
    qs = {}
    for kind in ("C1", "C1_nojac"):
        rs = runs(ids(rows, kind=kind))
        m = min(len(a["logdensity"]) for _, a in rs)
        arr = {k: np.stack([a[k][:m] for _, a in rs]) for k in rs[0][1] if k.startswith(("der_h", "pos_"))}
        qs[kind] = T31.c1_quantities(arr)
    means = H.mean(0)
    nodes = [int(np.argmax(means)), int(np.argsort(means)[len(means) // 2]), int(np.argmin(means))]
    names = [f"h{j}" for j in nodes] + ["log_Lam", "log_sigma_r", "log_r0", "log_Gam", "mu", "log_sigma_a", "alpha0",
                                        "log_sigma_b", "beta0"]
    labels = {f"h{nodes[0]}": "root height", f"h{nodes[1]}": "median-depth node height",
              f"h{nodes[2]}": "shallowest node height", "log_Lam": r"$\log\Lambda_T$", "log_sigma_r": r"$\log\sigma_r$",
              "log_r0": r"$\log r_1$", "log_Gam": r"$\log\Gamma_T$", "mu": r"$\mu$", "log_sigma_a": r"$\log\sigma_\alpha$",
              "alpha0": r"$\alpha_1$", "log_sigma_b": r"$\log\sigma_\beta$", "beta0": r"$\beta_1$"}
    p = np.linspace(0.005, 0.995, 199)
    fig, axes = plt.subplots(3, 4, figsize=(13, 9.5))
    for ax, name in zip(axes.flat, names):
        qe = np.quantile(exact[name], p)
        ax.plot(qe, qe, color=C_PR, lw=1, zorder=0)
        ax.plot(qe, np.quantile(qs["C1"][name], p), color=C_A, lw=2, label="NUTS, correct target")
        if name.startswith("h"):
            ax.plot(qe, np.quantile(qs["C1_nojac"][name], p), color=C_B, lw=2, label="NUTS, Jacobian dropped")
        ax.set_title(labels[name], fontsize=10)
        ax.set_xlabel("exact-sampler quantile", fontsize=8)
        ax.set_ylabel("NUTS quantile", fontsize=8)
        ax.tick_params(labelsize=7)
    axes.flat[0].legend(fontsize=7.5, loc="upper left")
    fig.suptitle("C1 — likelihood off: NUTS against the exact prior sampler (quantiles 0.5%–99.5%; on the grey diagonal = "
                 "same distribution)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_toy_c1.png", dpi=150)
    plt.close(fig)


def fig_heights(rows):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True)
    for ax, hbar in zip(axes, (0.10, 0.0)):
        rs = runs(ids(rows, kind="main", hbar=hbar, stage="D"))
        h = stacked(rs, "der_h").reshape(-1, 209)
        tv = np.asarray(rs[0][0]["true"]["h"])
        lo, med, hi = np.quantile(h, [0.025, 0.5, 0.975], axis=0)
        miss = (tv < lo) | (tv > hi)
        for sel, col in ((~miss, C_A), (miss, C_B)):
            ax.errorbar(tv[sel], med[sel], yerr=[med[sel] - lo[sel], hi[sel] - med[sel]], fmt="o", ms=2.5, lw=0.8,
                        color=col, alpha=0.8)
        ax.plot([0, 1], [0, 1], color=C_PR, lw=1, zorder=0)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("true node height (fraction of the experiment; founder = 1)")
        ax.set_title(f"clone $\\bar H$={hbar:g}, stage D: {np.mean(~miss):.0%} of 209 true heights inside their 95% "
                     f"interval\n(orange = outside; {h.shape[0]:,} draws)", fontsize=9.5)
    axes[0].set_ylabel("posterior median and 95% interval")
    fig.tight_layout()
    fig.savefig(FIG / "fig_toy_heights.png", dpi=150)
    plt.close(fig)


def prior_draws(S, size, rng):
    P, k, n = S.PRIOR, S.K, 210
    Lam = np.exp(rng.normal(*P["uL"], size))
    sr = np.exp(rng.normal(*P["usr"], size))
    eta = rng.normal(size=(size, k))
    mu = rng.normal(*P["mu"], size)
    sa = rng.exponential(P["m_sa"], size)
    sb = np.exp(rng.normal(*P["usb"], size))
    return dict(gm_absrate=Lam * np.exp(sr * eta.mean(1)), sigma_r=sr, sigma_a=sa, sigma_b=sb, mu=mu,
                mean_logit=mu + sa * rng.normal(size=(size, n)).mean(1) + sb * rng.normal(size=(size, k)).mean(1))


def fig_params(rows, S):
    pr = prior_draws(S, 200000, np.random.default_rng(32))
    post = {hbar: runs(ids(rows, kind="main", hbar=hbar, stage="D")) for hbar in (0.10, 0.0)}
    spec = [("gm_absrate", "per-tape rate, geometric mean (edits per tape per experiment)", True),
            ("sigma_r", r"$\sigma_r$, SD of log tape speed", True),
            ("sigma_a", r"$\sigma_\alpha$, SD of cell dropout offsets (logit)", True),
            ("sigma_b", r"$\sigma_\beta$, SD of tape dropout offsets (logit)", True),
            ("mean_logit", "mean dropout logit (cells + tapes)", False),
            ("mu", r"$\mu$, centre of the tape-offset distribution (hyperparameter; no realised truth)", False)]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
    for ax, (key, label, logx) in zip(axes.flat, spec):
        f = np.log10 if logx else (lambda v: v)
        xp = f(pr[key][np.isfinite(f(pr[key]))]) if logx else pr[key]
        lo, hi = np.quantile(xp, [0.002, 0.998])
        bins = np.linspace(lo, hi, 161)
        c, e = np.histogram(xp, bins)
        ax.plot(0.5 * (e[1:] + e[:-1]), c / c.max(), color=C_PR, lw=1.5, label="prior")
        for hbar, col in ((0.10, C_A), (0.0, C_B)):
            x = f(stacked(post[hbar], f"der_{key}").ravel())
            c, e = np.histogram(x, np.linspace(x.min(), x.max(), 41))
            ax.plot(0.5 * (e[1:] + e[:-1]), c / c.max(), color=col, lw=2, label=f"posterior, clone $\\bar H$={hbar:g}")
        tv = post[0.10][0][0]["true"].get(key)
        if tv is not None:
            ax.axvline(f(tv), color=C_T, lw=0.8, ls=(0, (2, 2)), label="truth")
        ax.set_xlabel(("log10 " if logx else "") + label, fontsize=8.5)
        ax.set_yticks([])
        ax.tick_params(labelsize=7.5)
    axes.flat[0].legend(fontsize=7.5)
    fig.suptitle("Stage D: prior (grey) vs posterior per parameter; each curve scaled to its own peak", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_toy_params.png", dpi=150)
    plt.close(fig)


def fig_shelf(rows):
    fig, ax = plt.subplots(figsize=(8, 4.8))
    u = np.linspace(-6, 0, 1201)
    H = 10.0 ** u
    ax.plot(u, 10 * (1 - H) ** 9 * H * math.log(10), color=C_PR, lw=1.5, label=r"prior Beta(1, 10) on $\bar H$")
    for (hbar, stage), col, ls in (((0.0, "D"), C_B, "-"), ((0.0, "C"), C_B, "--"), ((0.10, "D"), C_A, "-")):
        x = np.log10(stacked(runs(ids(rows, kind="main", hbar=hbar, stage=stage)), "der_Hbar").ravel())
        c, e = np.histogram(x, np.linspace(-6, 0, 121), density=True)
        ax.plot(0.5 * (e[1:] + e[:-1]), c, color=col, ls=ls, lw=2,
                label=f"posterior, clone $\\bar H$={hbar:g}, stage {stage} (median {10 ** np.median(x):.2%}, "
                      f"95% upper {10 ** np.quantile(x, 0.95):.2%})")
    ax.axvline(math.log10(EDGE), color=C_T, lw=0.8, ls=(0, (2, 2)))
    ax.text(math.log10(EDGE), ax.get_ylim()[1] * 0.97, " profile data edge 0.47%\n (−1.92 nats)", fontsize=7.5, va="top")
    ax.axvline(-1, color=C_A, lw=0.8, ls=(0, (2, 2)))
    ax.set_xlabel(r"log10 silenced fraction $\bar H$")
    ax.set_ylabel(r"density per unit log10 $\bar H$")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.set_title("Silenced fraction: no-silencing clone (shelf) and silencing clone, over the prior", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_toy_shelf.png", dpi=150)
    plt.close(fig)


def fig_traces(rows):
    tasks = ids(rows, kind="main", hbar=0.10, stage="D")
    rs = runs(tasks)
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.5))
    for ax, (key, lab) in zip(axes.flat[:4], (("logdensity", r"$\log\pi$ (nats)"),
                                             ("der_mu", r"$\mu$ (tape-offset centre)"),
                                             ("der_mean_logit", "mean dropout logit"),
                                             ("der_Lam", r"$\Lambda_T$ (median-tape edits per experiment)"))):
        x = stacked(rs, key)
        for c in range(x.shape[0]):
            ax.plot(x[c], color=CHAIN_COLS[c], lw=0.5, alpha=0.8, label=f"chain {c}" + (" (mode start)" if c == 4 else ""))
        ax.set_title(lab, fontsize=9.5)
        ax.set_xlabel("draw", fontsize=8)
        ax.tick_params(labelsize=7.5)
    axes.flat[0].legend(fontsize=6.5, ncol=2)
    ax = axes.flat[4]
    meta, a = rs[-1]
    D = meta["D"]
    w = a["warm_logdensity"]
    typ = float(stacked(rs, "logdensity").mean())
    ax.plot(w, color=CHAIN_COLS[4], lw=0.8, label="mode-start chain, warm-up")
    ax.axhline(meta["logdensity_mode"], color=C_T, lw=0.8, label="log π at the mode")
    ax.axhspan(meta["logdensity_mode"] - D / 2 - math.sqrt(D / 2), meta["logdensity_mode"] - D / 2 + math.sqrt(D / 2),
               color=C_PR, alpha=0.3, label=f"mode − D/2 ± √(D/2), D={D} (Gaussian expectation)")
    ax.axhline(typ, color=C_A, lw=1, ls="--", label="mean log π of the draws (all chains)")
    ax.set_ylim(typ - 80, meta["logdensity_mode"] + 30)
    ax.set_title(f"warm-up from the mode: drop {meta['logdensity_mode'] - typ:.0f} nats vs D/2 = {D / 2:.0f}", fontsize=9.5)
    ax.set_xlabel("warm-up iteration", fontsize=8)
    ax.legend(fontsize=6.5, loc="upper right")
    ax.tick_params(labelsize=7.5)
    ax = axes.flat[5]
    E = stacked(rs, "energy")
    dE = np.diff(E, axis=1).ravel()
    Ec = (E - E.mean(axis=1, keepdims=True)).ravel()
    bins = np.linspace(min(Ec.min(), dE.min()), max(Ec.max(), dE.max()), 81)
    ax.hist(Ec, bins, density=True, histtype="step", color=C_A, lw=1.5, label="marginal energy, centred")
    ax.hist(dE, bins, density=True, histtype="step", color=C_B, lw=1.5, label="energy transition ΔE")
    ebfmi = (np.diff(E, axis=1) ** 2).mean(1) / E.var(1)
    ax.set_title(f"energy; E-BFMI per chain (pass ≥ 0.3):\n{', '.join(f'{v:.2f}' for v in ebfmi)}", fontsize=9.5)
    ax.set_xlabel("nats", fontsize=8)
    ax.legend(fontsize=7)
    ax.tick_params(labelsize=7.5)
    fig.suptitle(f"Stage D, clone $\\bar H$=0.10, {E.shape[1]} draws per chain", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_toy_traces.png", dpi=150)
    plt.close(fig)


def main():
    T = load("toy", HERE / "30_toy.py")
    S, X = T.S, T.X
    T31 = load("toy_report", HERE / "31_toy_report.py")
    rows = T.task_table()
    FIG.mkdir(exist_ok=True)
    fig_heights(rows)
    fig_params(rows, S)
    fig_shelf(rows)
    fig_traces(rows)
    fig_c1(rows, S, X, T31)
    print("wrote", ", ".join(f"fig_toy_{s}.png" for s in ("c1", "heights", "params", "shelf", "traces")))


if __name__ == "__main__":
    main()
