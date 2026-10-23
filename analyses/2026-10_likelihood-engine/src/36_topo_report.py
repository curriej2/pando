#!/usr/bin/env python3
r"""
36_topo_report.py -- checks and dashboard of the k = 30 topology toy (../CLAUDE.md section 11), from whatever iterations
exist in results/topo_toy/ (chains checkpoint every 100 iterations).

T-C1 (tasks 0-3, likelihood off; first 10% of iterations dropped):
  * smaller side of the root split, mean and 2nd moment vs the closed form P(i) = 2/(n-1), i < n/2 (+ 1/(n-1) at n/2);
  * the 209 sorted branching heights (j-th largest), mean and 2nd moment vs 20,000 exact iid draws from the tree prior;
  * the 9 parameter coordinates vs their exact prior draws (29_exact_prior.draw_params).
  z = (NUTS - exact) / sqrt(MCSE^2 + SE_exact^2);  PASS worst |z| <= 3.5.
T-D (tasks 4-9; 2 chains per start type: truth, perturbed, random):
  RF = rooted Robinson-Foulds distance to the true tree (0 = identical, max 2(n-2) = 416).
  Stationary band = central 95% of RF over the second halves of the truth-start chains.
  Burn-in = first iteration after which the chain's 100-iteration running median of RF stays inside the band (the
  proposal's "stays inside" applied to a running median, since 5% of stationary draws fall outside a 95% band by
  construction) -- 'not reached' if the final running median is outside.
  ASDSF = mean over clades with frequency >= 0.1 in any chain of the SD of clade frequency across chains (second halves);
  < 0.01 converged, < 0.05 acceptable (MrBayes convention). Reported for truth+perturbed chains (the pre-registered rule)
  and for all six.
  Projection to k = 166: iterations to mix x s/iteration x 5.5 (linear-in-k, unmeasured) -- a LOWER bound.
Writes results/topo_toy_summary.json, figures/fig_topo_rf.png, figures/fig_topo_clades.png.
"""
from __future__ import annotations

import importlib.util
import json
import math
import pathlib
import sys

import numpy as np
import arviz_stats as az
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
TOY = RES / "topo_toy"
FIG = HERE.parent / "figures"
COL = {"truth": "#1f4e8c", "perturbed": "#d9822b", "random": "#6a9f3a"}


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def read(task):
    j, z = TOY / f"task{task:02d}.json", TOY / f"task{task:02d}.npz"
    if not (j.exists() and z.exists()):
        return None
    meta = json.loads(j.read_text())
    if not meta.get("n_iter"):
        return None
    with np.load(z) as f:
        return meta, {k: f[k] for k in f.files}


def zscore(x, exact):
    """x: (chains, draws); exact: 1-d exact draws or a float (closed form)."""
    se2 = 0.0 if np.ndim(exact) == 0 else np.var(exact) / np.size(exact)
    mu = exact if np.ndim(exact) == 0 else np.mean(exact)
    return float((x.mean() - mu) / math.sqrt(float(az.mcse(x)) ** 2 + se2))


def check_tc1(T, X, S, tasks=range(4)):
    runs = [r for r in (read(t) for t in tasks) if r]
    if not runs:
        return None
    m = min(a["rf"].size for _, a in runs)
    lo = m // 10
    st = lambda key: np.stack([a[key][lo:m] for _, a in runs])
    n = runs[0][0]["n"]
    tests = []
    # root split, closed form
    i = np.arange(1, n // 2 + 1)
    P = np.where(i < n / 2, 2.0, 1.0) / (n - 1)
    rm = st("root_min").astype(float)
    tests.append(("root split min, mean", zscore(rm, float(np.sum(i * P)))))
    tests.append(("root split min, 2nd moment", zscore(rm ** 2, float(np.sum(i ** 2 * P)))))
    # sorted heights vs exact iid draws
    model = S.Toy(S.p24.build(n, 5.5, 0.10, False), "D", likelihood=False)
    rng = np.random.default_rng(36)
    b, d, rho = model.tree
    r = b - d
    c = rho * b / r
    m1 = 1.0 + c * math.expm1(r)
    u = rng.random((20000, n - 1))
    ex = np.sort(np.log1p((1.0 / (1.0 - u * (1.0 - 1.0 / m1)) - 1.0) / c) / r, axis=1)[:, ::-1]
    hs = np.sort(np.stack([a["h"][lo:m] for _, a in runs]).astype(float), axis=2)[..., ::-1]
    for j in range(n - 1):
        tests.append((f"sorted height {j + 1}, mean", zscore(hs[..., j], ex[:, j])))
        tests.append((f"sorted height {j + 1}, 2nd moment", zscore(hs[..., j] ** 2, ex[:, j] ** 2)))
    # parameters
    exact = X.draw_params(S.PRIOR, n, S.K, 20000, rng)
    q = dict(log_Lam=st("p_uL"), log_sigma_r=st("p_usr"), log_r0=np.exp(st("p_usr")) * st("p_eta0"),
             log_Gam=st("p_uG"), mu=st("p_mu"), log_sigma_a=st("p_usa"), alpha0=np.exp(st("p_usa")) * st("p_eta_a0"),
             log_sigma_b=st("p_usb"), beta0=st("p_mu") + np.exp(st("p_usb")) * st("p_zeta0"))
    for name, x in q.items():
        tests.append((f"{name}, mean", zscore(x, exact[name])))
        tests.append((f"{name}, 2nd moment", zscore(x ** 2, exact[name] ** 2)))
    worst = max(tests, key=lambda t: abs(t[1]))
    return dict(chains=len(runs), iterations_per_chain=m, dropped=lo, tests=len(tests), worst=worst,
                n_abs_z_gt_3p5=sum(abs(t[1]) > 3.5 for t in tests), PASS=abs(worst[1]) <= 3.5,
                root_split_tests=tests[:2],
                divergent=int(sum(a["divergent"][:m].sum() for _, a in runs)),
                accept_narrow=float(sum(a["acc_n"][:m].sum() for _, a in runs) / sum(a["tried_n"][:m].sum() for _, a in runs)),
                accept_wide=rate(runs, m, "w"), accept_slide=rate(runs, m, "s"))


def rate(runs, m, s):
    tried = sum(a[f"tried_{s}"][:m].sum() for _, a in runs if f"tried_{s}" in a)
    return float(sum(a[f"acc_{s}"][:m].sum() for _, a in runs if f"acc_{s}" in a) / tried) if tried else None


def clade_freqs(parents, hs, n, T):
    from collections import Counter
    cnt = Counter()
    for p, hh in zip(parents, hs):
        h = np.zeros(len(p))
        h[n:] = hh
        cnt.update(T.clades(p.astype(np.int64), h, n))
    return {k: v / len(parents) for k, v in cnt.items()}


def asdsf(freqs):
    keys = set().union(*freqs)
    keep = [k for k in keys if max(f.get(k, 0.0) for f in freqs) >= 0.1]
    if not keep:
        return float("nan")
    return float(np.mean([np.std([f.get(k, 0.0) for f in freqs], ddof=1) for k in keep]))


def running_median(x, w=100):
    if x.size < w:
        return np.full(x.size, np.median(x))
    out = np.array([np.median(x[max(0, i - w + 1):i + 1]) for i in range(x.size)])
    return out


def dashboard(T, S, X, tasks=range(4, 10)):
    runs = {t: read(t) for t in tasks}
    runs = {t: r for t, r in runs.items() if r}
    if not runs:
        return None, None
    n = next(iter(runs.values()))[0]["n"]
    by = {}
    for t, (meta, a) in runs.items():
        by.setdefault(meta["start"], []).append((t, meta, a))
    out = dict(chains={})
    # stationary band from the truth-start chains' second halves
    tr = [a["rf"][a["rf"].size // 2:] for _, _, a in by.get("truth", [])]
    band = tuple(np.quantile(np.concatenate(tr), [0.025, 0.975])) if tr else (np.nan, np.nan)
    out["band_rf"] = band
    true_parent = np.asarray(S.p24.build(n, 5.5, 0.10, False)["parent"], np.int64)
    halves = {}
    for start, lst in by.items():
        for t, meta, a in lst:
            it = a["rf"].size
            rmed = running_median(a["rf"].astype(float))
            outside = np.where((rmed < band[0]) | (rmed > band[1]))[0]
            burn = 0 if outside.size == 0 else (None if outside[-1] == it - 1 else int(outside[-1] + 1))
            spi = (meta["seconds"] - meta["warm_seconds"]) / max(it, 1)
            half = slice(it // 2, it)
            halves[t] = (start, a["parent"][half], a["h"][half])
            out["chains"][t] = dict(start=start, iterations=int(it), s_per_iter=round(spi, 2), rf_start=meta["rf_start"],
                                    rf_end_median=float(np.median(a["rf"][-max(1, it // 10):])), burn_in=burn,
                                    accept_narrow=float(a["acc_n"].sum() / a["tried_n"].sum()),
                                    accept_wide=float(a["acc_w"].sum() / a["tried_w"].sum()) if a["tried_w"].sum() else None,
                                    accept_slide=float(a["acc_s"].sum() / a["tried_s"].sum()) if "tried_s" in a and a["tried_s"].sum() else None,
                                    ess_rf_per_hour=float(az.ess(a["rf"][half].astype(float)[None, :])) /
                                    max((meta["seconds"] - meta["warm_seconds"]) * (it - it // 2) / max(it, 1) / 3600, 1e-9),
                                    retune_seconds=meta.get("retune_seconds"),
                                    divergent=int(a["divergent"].sum()),
                                    divergent_second_half=int(a["divergent"][half].sum()),
                                    nuts_accept=float(a["accept_nuts"].mean()), mean_steps=float(a["n_steps"].mean()),
                                    ess_rf_second_half=float(az.ess(a["rf"][half].astype(float)[None, :])),
                                    step_size=meta["step_size"])
    fr = {t: clade_freqs(p, h, n, T) for t, (start, p, h) in halves.items()}
    tp = [fr[t] for t in fr if halves[t][0] in ("truth", "perturbed")]
    out["asdsf_truth_perturbed"] = asdsf(tp) if len(tp) >= 2 else None
    out["asdsf_all"] = asdsf(list(fr.values())) if len(fr) >= 2 else None
    # clade recovery, pooled over truth + perturbed second halves
    hh = np.zeros(len(true_parent))
    model = S.Toy(S.p24.build(n, 5.5, 0.10, False), "D")
    hh[:] = 1.0 - np.asarray(model.true["t"])
    true_cl = T.clades(true_parent, hh, n)
    if tp:
        pooled = {}
        for f in tp:
            for k, v in f.items():
                pooled[k] = pooled.get(k, 0.0) + v / len(tp)
        out["true_clades_p_gt_half"] = float(np.mean([pooled.get(k, 0.0) > 0.5 for k in true_cl]))
        out["false_clades_p_gt_half"] = int(sum(1 for k, v in pooled.items() if v > 0.5 and k not in true_cl))
        out["n_true_clades"] = len(true_cl)
    return out, (by, fr, halves, band)


def figures(by, fr, halves, band, tag=""):
    FIG.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(9, 5))
    for start, lst in by.items():
        for i, (t, meta, a) in enumerate(lst):
            ax.plot(np.arange(1, a["rf"].size + 1), a["rf"], color=COL[start], lw=0.8, alpha=0.85,
                    label=f"{start} start" if i == 0 else None)
    if np.all(np.isfinite(band)):
        ax.axhspan(*band, color="#888888", alpha=0.25, label="stationary band (truth-start 2nd halves, central 95%)")
    ax.set_xscale("log")
    ax.set_xlabel("Gibbs iteration (1 NUTS transition + 20 topology moves)")
    ax.set_ylabel("RF distance to the true tree (0 = identical; max 416)")
    ax.legend(fontsize=8)
    ax.set_title("k = 30 topology toy: distance to the true tree, by start", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / f"fig_topo_rf{tag}.png", dpi=150)
    plt.close(fig)
    pairs = []
    ts = {s: [t for t, m, a in lst] for s, lst in by.items()}
    for s1, s2 in (("truth", "truth"), ("truth", "perturbed"), ("truth", "random")):
        a1 = ts.get(s1, [])
        a2 = ts.get(s2, [])
        if s1 == s2 and len(a1) >= 2:
            pairs.append((a1[0], a1[1]))
        elif s1 != s2 and a1 and a2:
            pairs.append((a1[0], a2[0]))
    if not pairs:
        return
    fig, axes = plt.subplots(1, len(pairs), figsize=(4.5 * len(pairs), 4.5))
    axes = np.atleast_1d(axes)
    for ax, (t1, t2) in zip(axes, pairs):
        keys = set(fr[t1]) | set(fr[t2])
        x = np.array([fr[t1].get(k, 0.0) for k in keys])
        y = np.array([fr[t2].get(k, 0.0) for k in keys])
        ax.scatter(x, y, s=6, color="#1f4e8c", alpha=0.6)
        ax.plot([0, 1], [0, 1], color="#888888", lw=1)
        ax.set_xlabel(f"clade frequency, task {t1} ({halves[t1][0]} start)", fontsize=8.5)
        ax.set_ylabel(f"clade frequency, task {t2} ({halves[t2][0]} start)", fontsize=8.5)
        ax.set_title(f"SD-of-frequency mean {asdsf([fr[t1], fr[t2]]):.3f}", fontsize=9)
    fig.suptitle("Clade frequencies, second halves: chains agree if points lie on the diagonal", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / f"fig_topo_clades{tag}.png", dpi=150)
    plt.close(fig)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--tc1", default="0-3")
    ap.add_argument("--td", default="4-9")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    rng_ = lambda x: range(int(x.split("-")[0]), int(x.split("-")[1]) + 1)
    T = load("topology", HERE / "34_topology.py")
    S = T.S
    X = load("exact_prior", HERE / "29_exact_prior.py")
    summary = dict(note="k = 30 topology toy (CLAUDE.md section 11). Partial while chains run.")
    summary["TC1"] = check_tc1(T, X, S, rng_(a.tc1))
    print("T-C1", json.dumps(summary["TC1"], default=float))
    dash, extra = dashboard(T, S, X, rng_(a.td))
    summary["TD"] = dash
    if dash:
        print("band (RF):", dash["band_rf"], " ASDSF truth+perturbed:", dash["asdsf_truth_perturbed"],
              " all:", dash["asdsf_all"])
        print("true clades with p > 0.5:", dash.get("true_clades_p_gt_half"), " false clades with p > 0.5:",
              dash.get("false_clades_p_gt_half"))
        for t, c in dash["chains"].items():
            print(t, c)
        figures(*extra, tag=a.tag)
    (RES / f"topo_toy_summary{a.tag}.json").write_text(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
