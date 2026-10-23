#!/usr/bin/env python3
r"""
31_toy_report.py -- the toy's checks (../CLAUDE.md section 10, approved 2026-10-22), computed from whatever draws exist.

Works on PARTIAL runs: each chain checkpoints every 100 draws; a configuration is summarised over its chains truncated to
the shortest chain's draws (reported as `draws/chain`). Final verdicts only when every chain is complete.

C1  likelihood off vs 29_exact_prior (20,000 exact draws): per quantity, z of the mean and of the second moment,
    z = (NUTS - exact) / sqrt(MCSE^2 + SE_exact^2); quantities: 209 node heights + 9 parameter coordinates.
    PASS worst |z| <= 3.5.  Tasks 48-51 (must PASS) and 52-55 (Jacobian dropped: must FAIL).
C2  dashboard per (clone, stage): divergences; min E-BFMI over chains (>= 0.3); % transitions at the depth limit (10)
    (< 1%); mean acceptance (~0.8); max split R-hat (<= 1.01) and min bulk / tail ESS (>= 400) over log pi, the 209
    node heights and every free parameter; D/2 check: log pi at the mode (chain 4) minus mean log pi of the draws,
    against D/2 +- sqrt(D/2).
C3  fraction of the 209 true node heights inside their equal-tailed 95% intervals; per scalar parameter in/out;
    coverage fractions of the per-tape absolute rates, cell effects and tape effects.
C4  shelf clone (Hbar 0): Hbar median and 95% upper bound; contraction = posterior SD / prior SD of log Gam_T
    (prior: log of an exponential, SD pi/sqrt(6) = 1.28).
Provoked: centred cell offsets (tasks 40-43) vs non-centred (stage D, Hbar 0.10); dense vs diagonal mass matrix at
stage B (tasks 44-47 vs the stage-B chains).
Writes results/toy_summary.json and prints the dashboard.
"""
from __future__ import annotations

import importlib.util
import json
import math
import pathlib
import sys

import numpy as np
import arviz_stats as az

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
TOY = RES / "toy"
MAXDEPTH = 10


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def read(task):
    j = TOY / f"task{task:02d}.json"
    z = TOY / f"task{task:02d}.npz"
    if not (j.exists() and z.exists()):
        return None
    meta = json.loads(j.read_text())
    if not meta.get("n_done"):
        return None
    with np.load(z) as f:
        arr = {k: f[k] for k in f.files}
    return meta, arr


def stack(runs, key):
    m = min(len(a["logdensity"]) for _, a in runs)
    return np.stack([a[key][:m] for _, a in runs])           # (chains, draws, ...)


def diag(x):
    """max R-hat, min bulk ESS, min tail ESS over the trailing dimensions of x (chains, draws, ...)."""
    x = x.reshape(x.shape[0], x.shape[1], -1)
    rh = np.atleast_1d(az.rhat(x))
    eb = np.atleast_1d(az.ess(x))
    et = np.atleast_1d(az.ess(x, method="tail", prob=(0.05, 0.95)))
    return float(np.nanmax(rh)), float(np.nanmin(eb)), float(np.nanmin(et))


def c1_quantities(a):
    q = {f"h{j}": a["der_h"][..., j] for j in range(a["der_h"].shape[-1])}
    q.update(log_Lam=a["pos_uL"], log_sigma_r=a["pos_usr"], log_r0=np.exp(a["pos_usr"]) * a["pos_eta"][..., 0],
             log_Gam=a["pos_uG"], mu=a["pos_mu"], log_sigma_a=a["pos_usa"],
             alpha0=np.exp(a["pos_usa"]) * a["pos_eta_a"][..., 0], log_sigma_b=a["pos_usb"],
             beta0=a["pos_mu"] + np.exp(a["pos_usb"]) * a["pos_zeta"][..., 0])
    return q


def check_c1(tasks, exact):
    runs = [r for r in (read(t) for t in tasks) if r]
    if not runs:
        return None
    m = min(len(a["logdensity"]) for _, a in runs)
    arr = {k: np.stack([a[k][:m] for _, a in runs]) for k in runs[0][1] if k.startswith(("der_h", "pos_"))}
    q = c1_quantities(arr)
    rows = []
    for name, x in q.items():
        e = exact[name]
        for mom, f in (("mean", lambda v: v), ("2nd moment", lambda v: v ** 2)):
            xs, es = f(x), f(e)
            z = (xs.mean() - es.mean()) / math.sqrt(float(az.mcse(xs)) ** 2 + es.var() / es.size)
            rows.append((name, mom, float(z)))
    worst = max(rows, key=lambda r: abs(r[2]))
    return dict(chains=len(runs), draws_per_chain=m, tests=len(rows), worst=worst,
                n_abs_z_gt_3p5=sum(abs(r[2]) > 3.5 for r in rows), PASS=abs(worst[2]) <= 3.5,
                divergent=int(sum(a["divergent"].sum() for _, a in runs)))


def dashboard(tasks, mode_task=None):
    runs = [r for r in (read(t) for t in tasks) if r]
    if not runs:
        return None
    meta0 = runs[0][0]
    m = min(len(a["logdensity"]) for _, a in runs)
    out = dict(chains=len(runs), draws_per_chain=m, complete=all(mt.get("complete") for mt, _ in runs), D=meta0["D"])
    div = sum(int(a["divergent"][:m].sum()) for _, a in runs)
    E = stack(runs, "energy")
    out.update(divergent=div, ebfmi_min=float(np.min(az.bfmi(E))),
               depth_sat_pct=100 * float(np.mean(stack(runs, "depth") >= MAXDEPTH)),
               accept=float(stack(runs, "acceptance").mean()), mean_steps=float(stack(runs, "n_steps").mean()),
               step_sizes=[mt["step_size"] for mt, _ in runs])
    keys = ["logdensity", "der_h"] + [k for k in runs[0][1] if k.startswith("der_") and k != "der_h"]
    worst = dict(rhat=(None, 0.0), bulk=(None, np.inf), tail=(None, np.inf))
    for k in keys:
        rh, eb, et = diag(stack(runs, k))
        if rh > worst["rhat"][1]:
            worst["rhat"] = (k, rh)
        if eb < worst["bulk"][1]:
            worst["bulk"] = (k, eb)
        if et < worst["tail"][1]:
            worst["tail"] = (k, et)
    out.update(max_rhat=worst["rhat"], min_bulk_ess=worst["bulk"], min_tail_ess=worst["tail"])
    if mode_task is not None:
        r = read(mode_task)
        if r and "logdensity_mode" in r[0]:
            lp = stack(runs, "logdensity")
            D = meta0["D"]
            out["D2_drop"] = dict(observed=r[0]["logdensity_mode"] - float(lp.mean()), expected=D / 2,
                                  sd=math.sqrt(D / 2))
    # C3: truth vs posterior
    truth = meta0["true"]
    cover = {}
    for k in [k for k in runs[0][1] if k.startswith("der_")]:
        name = k[4:]
        if name not in truth:
            continue
        x = stack(runs, k).reshape(-1, *runs[0][1][k].shape[1:])
        lo, hi = np.quantile(x, [0.025, 0.975], axis=0)
        tv = np.asarray(truth[name])
        inside = (tv >= lo) & (tv <= hi)
        cover[name] = dict(inside_fraction=float(np.mean(inside)), size=int(np.size(inside)),
                           median=float(np.median(x)) if np.ndim(tv) == 0 else None,
                           lo=float(lo) if np.ndim(tv) == 0 else None, hi=float(hi) if np.ndim(tv) == 0 else None,
                           truth=float(tv) if np.ndim(tv) == 0 else None)
    out["C3"] = cover
    return out


def c4(tasks):
    runs = [r for r in (read(t) for t in tasks) if r]
    if not runs or "pos_uG" not in runs[0][1]:
        return None
    m = min(len(a["logdensity"]) for _, a in runs)
    H = np.concatenate([a["der_Hbar"][:m] for _, a in runs])
    uG = np.concatenate([a["pos_uG"][:m] for _, a in runs])
    return dict(Hbar_median=float(np.median(H)), Hbar_q95=float(np.quantile(H, 0.95)),
                contraction_logGam=float(uG.std() / (math.pi / math.sqrt(6))), draws=int(H.size))


def main():
    T = load("toy", HERE / "30_toy.py")
    rows = T.task_table()
    X = load("exact_prior", HERE / "29_exact_prior.py")
    S = T.S
    summary = dict(note="Toy NUTS checks (CLAUDE.md section 10). Partial if draws_per_chain < 1000.")
    # exact prior draws for C1 (tree of the C1 tasks)
    B = S.p24.build(210, 5.5, 0.10, False)
    b, d, rho = S.tree_rc(210)
    rng = np.random.default_rng(31)
    H = X.draw_heights(B["parent"], 210, b, d, rho, 20000, rng)
    exact = {f"h{j}": H[:, j] for j in range(H.shape[1])}
    exact.update(X.draw_params(S.PRIOR, 210, S.K, 20000, rng))
    summary["C1"] = check_c1([i for i, r in enumerate(rows) if r["kind"] == "C1"], exact)
    summary["C1_nojac"] = check_c1([i for i, r in enumerate(rows) if r["kind"] == "C1_nojac"], exact)
    summary["dashboard"] = {}
    for hbar in (0.10, 0.0):
        for stage in "ABCD":
            ids = [i for i, r in enumerate(rows) if r["kind"] == "main" and r["hbar"] == hbar and r["stage"] == stage]
            mode = [i for i in ids if rows[i]["chain"] == 4][0]
            summary["dashboard"][f"Hbar{hbar:g}_{stage}"] = dashboard(ids, mode)
    for kind, stage in (("centred", "D"), ("dense", "B")):
        ids = [i for i, r in enumerate(rows) if r["kind"] == kind]
        summary["dashboard"][f"provoked_{kind}_{stage}"] = dashboard(ids)
    for stage in "CD":
        ids = [i for i, r in enumerate(rows) if r["kind"] == "main" and r["hbar"] == 0.0 and r["stage"] == stage]
        summary[f"C4_{stage}"] = c4(ids)
    (RES / "toy_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print("C1", summary["C1"])
    print("C1 no Jacobian", summary["C1_nojac"])
    hdr = f"{'config':22s} {'ch':>2} {'drw':>5} {'D':>4} {'div':>4} {'EBFMI':>6} {'sat%':>5} {'acc':>5} {'steps':>6} " \
          f"{'maxRhat':>8} {'bulk':>7} {'tail':>7} {'D/2 obs(exp±sd)':>20} {'h cover':>8}"
    print(hdr)
    for k, v in summary["dashboard"].items():
        if v is None:
            print(f"{k:22s} (no draws yet)")
            continue
        d2 = v.get("D2_drop")
        d2s = f"{d2['observed']:.0f} ({d2['expected']:.0f}±{d2['sd']:.0f})" if d2 else "-"
        print(f"{k:22s} {v['chains']:>2} {v['draws_per_chain']:>5} {v['D']:>4} {v['divergent']:>4} "
              f"{v['ebfmi_min']:>6.2f} {v['depth_sat_pct']:>5.1f} {v['accept']:>5.2f} {v['mean_steps']:>6.1f} "
              f"{v['max_rhat'][1]:>8.3f} {v['min_bulk_ess'][1]:>7.0f} {v['min_tail_ess'][1]:>7.0f} {d2s:>20} "
              f"{v['C3'].get('h', {}).get('inside_fraction', float('nan')):>8.2f}")
    for s in "CD":
        print(f"C4 stage {s}", summary[f"C4_{s}"])


if __name__ == "__main__":
    main()
