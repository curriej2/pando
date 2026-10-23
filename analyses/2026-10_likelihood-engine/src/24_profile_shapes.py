#!/usr/bin/env python3
r"""
24_profile_shapes.py -- the likelihood's shape, one parameter at a time: profile and slice curves.

Approved by Justin 2026-10-21 ("PROPOSAL (2026-10-21)", ../CLAUDE.md section 9; full version). Classifies each
parameter as pinned / shelf / exact symmetry / trade (notes/sciphy_notes.md G.4.44) before the toy's priors are
fixed. Runs in /data1/choij10/justin/envs/pando-hmc. Likelihood only: no tree prior, no Jacobian, no parameter prior.

DATA. One library tree (n = 210, rho = 0.1, theta = 0.3, tree 0), decorated with the validated generator exactly as
03_validate_engine.simulate does (Park-like panel phi .15, r_cl .6, s_r .3; mask pbar .3, s_beta 1, s_alpha .7;
constant rate shape), at one seed for all four datasets (common random numbers):
    Lam_T in {2.9, 5.5} edits/tape  x  Hbar in {0, 0.10} (constant silencing shape).

COORDINATES. psi = (x (n-1), u_L = log Lam_T, u_G = log Gam_T, v_r (k), v_a (n), beta (k)), with the constraints
mean log r = 0 and mean alpha = 0 imposed by construction (log r = v_r - mean v_r, alpha = v_a - mean v_a), so the two
exact symmetries Lam_T x r and alpha + c / beta - c are removed. These are equivalent re-parameterisations: the
truth maps to u_L = log Lam_T + mean log r, alpha - mean alpha, beta + mean alpha with the same likelihood.

PROFILES (phi in its sampled coordinate; 21 grid points):
  logLam            u_L                       grid log 4 +- 1.5 (0.9-18 edits/tape)
  logGam            u_G                       grid log .06 +- 3 (0.003-1.2); Hbar = 0: log 1e-5 .. log 1.2
  logr_fast/med/slow  centred log r_z, 3 tapes  truth +- 3
  alpha_miss/med    centred alpha_c, 2 cells  truth +- 3
  beta_hi/med       beta_z, 2 tapes           truth +- 3
  sym_ab            common shift c: alpha = centred + c, beta unconstrained        (predicted flat)
  sym_Lr            u_L with v_r NOT centred                                        (predicted flat)
  sym_W             log ratio of a 2-level rate shape (knots 0, .5, 1), heights free (predicted flat at Hbar = 0;
                    broken weakly at Hbar = 0.10 by the fixed silencing shape -- 0.30 nats in the 2026-10-21 probe)
Profile drop P(phi) = max_psi l - global max; slice drop S(phi) = l(phi, psi_true) - max over the grid of the slice.
Global max = max(full fit, every profile point). Two sweeps (left->right, right->left), each warm-started from the
full fit, plus (added 2026-10-21 after the smoke test, before any real run) start C: each grid point fitted afresh from
the full fit. Keep the largest of A, B, C per point. Reliability: best minus second-best of the three; flag > 0.1 nats. Truth check: the profile at phi_true, warm-started
from the sweep, must reach >= l(truth) - 1e-6.  Abandon rule (in 25): best exceeds second-best by > 0.5 nats at > 10% of
points (the maximum found by one start only), or a truth check fails. The original |A - B| rule is also reported.
Task logLam also writes slices of three node times (true-time quantiles 0.1 / 0.5 / 0.9) over (t_parent, min t_child).

usage: 24_profile_shapes.py TASK   (TASK 0..47 = dataset * 12 + profile)   [--smoke: n = 25, 5 grid points]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import pathlib
import sys
import time

import numpy as np
from scipy.optimize import minimize

os.environ.setdefault("JAX_PLATFORMS", "cpu")
HERE = pathlib.Path(__file__).resolve().parent
SIM = HERE.parents[1] / "2026-09_simulator" / "src"
OUT = HERE.parent / "results" / "profile_shapes"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ref = load("engine_ref", HERE / "01_engine_ref.py")
eng = load("engine", HERE / "02_engine.py")
dl = load("dropout", SIM / "17_dropout.py")
ed = dl.ed
sl = load("silencing", SIM / "22_silencing.py")
import jax                                      # noqa: E402
import jax.numpy as jnp                         # noqa: E402

K, N6 = 30, 6
SEED = 21102026
PANEL = dl.PanelParams(phi=0.15, r_cl=0.6, s_r=0.3, delta_beta=2.0)
MASK = dl.MaskParams(pbar=0.3, s_beta=1.0, s_alpha=0.7)
DATASETS = [(2.9, 0.0), (2.9, 0.10), (5.5, 0.0), (5.5, 0.10)]
PROFILES = ["logLam", "logGam", "logr_fast", "logr_med", "logr_slow", "alpha_miss", "alpha_med",
            "beta_hi", "beta_med", "sym_ab", "sym_Lr", "sym_W"]
UG_FLOOR = -25.0                                 # Gam_T = 1.4e-11: "no silencing" for every purpose here


def simulate(parent, branch, n, Lam_T, Hbar):
    rng = np.random.default_rng([SEED, n])
    pdraw = dl.panel_draws(K, rng)
    u, r = dl.panel_tapes(pdraw, PANEL)
    beta, _ = dl.panel_beta(pdraw, u, PANEL, MASK)
    rec = ed.Recorder(k=K, Lam_T=Lam_T, r=r, rate_knots=(0.0, 1.0), rate_levels=(1.0,), shares=((0.0,),))
    D, sym, out, _ = dl.decorate_tips(parent, branch, n, rec, rng)
    md = dl.mask_draws(n, K, rng)
    X, _ = dl.technical_mask(md, beta, MASK.s_alpha)
    sp = sl.SilencingParams(Hbar, (0, 1), (1,))
    so = sl.silence(parent, out["t"], sl.loss_draws(len(parent), K, rng), sp)
    Y = sl.observe(X, D, so["H"][:n])
    return dict(t=out["t"], D=D, sym=sym, Y=Y, alpha=MASK.s_alpha * md["a"], beta=beta, r=r, rec=rec, sp=sp)


def build(n, Lam_T, Hbar, smoke):
    parent, branch = ed.load_library_trees(n, 0.1, 0.3)[0]
    sim = simulate(parent, branch, n, Lam_T, Hbar)
    rec, sp = sim["rec"], sim["sp"]
    ck, xi = eng.comp_epochs_from_recorder(rec)
    data = eng.prepare(parent, n, sim["D"], sim["sym"], sim["Y"], N6)
    silk = tuple(sl.Shape(sp.knots, sp.levels).kappa)
    fixed = dict(logxi=jnp.asarray(eng.safe_logxi(xi)), sil_levels=jnp.asarray(sl.Shape(sp.knots, sp.levels).omega),
                 m=jnp.ones(len(parent)))
    ll_const = eng.make_loglik(N6, (0.0, 1.0), tuple(ck), silk)
    ll_two = eng.make_loglik(N6, (0.0, 0.5, 1.0), tuple(ck), silk)
    lr = np.log(sim["r"])
    truth = dict(x=ref.x_from_times(sim["t"], parent, n), uL=math.log(Lam_T) + lr.mean(),
                 uG=math.log(sp.Gam_T) if sp.Gam_T > 0 else UG_FLOOR,
                 lr=lr - lr.mean(), a=sim["alpha"] - sim["alpha"].mean(), b=sim["beta"] + sim["alpha"].mean())
    return dict(parent=parent, n=n, sim=sim, data=data, fixed=fixed, ll_const=ll_const, ll_two=ll_two,
                truth=truth, Gam_T=sp.Gam_T)


# ---------------------------------------------------------------------------------------------------------------
# the free vector and how the profiled quantity enters it
# ---------------------------------------------------------------------------------------------------------------

def layout(n):
    sizes = [("x", n - 1), ("uL", 1), ("uG", 1), ("vr", K), ("va", n), ("b", K), ("w", 1)]
    sl_, i = {}, 0
    for name, s in sizes:
        sl_[name] = slice(i, i + s)
        i += s
    return sl_, i


def make_problem(B, prof, which):
    """Returns (neg-loglik value_and_grad of (z, phi), z_true, phi_true, bounds, structural index)."""
    n, data = B["n"], B["data"]
    S, D = layout(n)
    fixed = B["fixed"]
    ll = B["ll_two"] if prof == "sym_W" else B["ll_const"]

    def centred(v, j, phi):
        """mean-zero vector with component j fixed at phi (j = None: plain centring)."""
        if j is None:
            return v - jnp.mean(v)
        m = v.shape[0]
        mask = jnp.arange(m) != j
        vo = jnp.where(mask, v, 0.0)
        vo = vo - jnp.sum(vo) / (m - 1)
        vo = jnp.where(mask, vo - phi / (m - 1), phi)
        return vo

    def unpack(z, phi):
        x = z[S["x"]]
        uL = phi if prof in ("logLam", "sym_Lr") else z[S["uL"]][0]
        uG = phi if prof == "logGam" else z[S["uG"]][0]
        if prof == "sym_Lr":
            lr = z[S["vr"]]
        elif prof.startswith("logr"):
            lr = centred(z[S["vr"]], which, phi)
        else:
            lr = centred(z[S["vr"]], None, 0.0)
        if prof.startswith("alpha"):
            a = centred(z[S["va"]], which, phi)
        elif prof == "sym_ab":
            a = centred(z[S["va"]], None, 0.0) + phi
        else:
            a = centred(z[S["va"]], None, 0.0)
        b = z[S["b"]]
        if prof.startswith("beta"):
            b = b.at[which].set(phi)
        levels = jnp.stack([1.0, jnp.exp(phi)]) if prof == "sym_W" else jnp.ones(1)
        prm = dict(fixed, Lam_T=jnp.exp(uL), r=jnp.exp(lr), rate_levels=levels, Gam_T=jnp.exp(uG),
                   alpha=a, beta=b)
        return eng.times_from_x(x, data), prm

    def negll(z, phi):
        t, prm = unpack(z, phi)
        return -jnp.sum(ll(t, prm, data))

    vg = jax.jit(jax.value_and_grad(negll))
    T = B["truth"]
    z = np.zeros(D)
    z[S["x"]] = T["x"]; z[S["uL"]] = T["uL"]; z[S["uG"]] = T["uG"]
    z[S["vr"]] = T["lr"]; z[S["va"]] = T["a"]; z[S["b"]] = T["b"]
    if prof == "sym_Lr":
        z[S["vr"]] = T["lr"]                       # centred truth is one point on the flat line
    phi_true = {"logLam": T["uL"], "sym_Lr": T["uL"], "logGam": T["uG"], "sym_ab": 0.0, "sym_W": 0.0}.get(prof)
    if prof.startswith("logr"):
        phi_true = T["lr"][which]
    elif prof.startswith("alpha"):
        phi_true = T["a"][which]
    elif prof.startswith("beta"):
        phi_true = T["b"][which]
    bounds = [(-30, 30)] * (n - 1) + [(-5, 5), (UG_FLOOR, 3)] + [(-10, 10)] * K + [(-20, 20)] * n \
        + [(-20, 20)] * K + [(None, None)]       # w: unused (zero gradient)
    return vg, z, phi_true, bounds


def fit(vg, z0, phi, bounds):
    last = {}

    def f(z):
        v, g = (np.asarray(a, float) for a in vg(jnp.asarray(z), phi))
        if not (np.isfinite(v) and np.all(np.isfinite(g))):
            # a trial step left the support (e.g. a zero-length branch that must carry an edit): report a huge
            # finite value so the line search backtracks instead of L-BFGS-B stopping at the start point
            return 1e15, last.get("g", np.zeros_like(z))
        last["g"] = g
        return v, g
    res = minimize(f, z0, jac=True, method="L-BFGS-B", bounds=bounds,
                   options=dict(maxiter=4000, maxfun=6000, ftol=1e-13, gtol=1e-7, maxcor=30))
    return -float(res.fun), res.x, int(res.nit), bool(res.success)


def grid_for(prof, phi_true, Hbar, npts):
    if prof in ("logLam", "sym_Lr"):
        return np.linspace(math.log(4) - 1.5, math.log(4) + 1.5, npts)
    if prof == "logGam":
        lo = math.log(1e-5) if Hbar == 0 else math.log(0.06) - 3
        return np.linspace(lo, math.log(0.06) + 3, npts)
    return np.linspace(phi_true - 3, phi_true + 3, npts)


def pick(B, prof):
    sim = B["sim"]
    if prof.startswith("logr"):
        o = np.argsort(sim["r"])
        return {"logr_fast": int(o[-1]), "logr_med": int(o[len(o) // 2]), "logr_slow": int(o[0])}[prof]
    if prof.startswith("alpha"):
        miss = (~sim["Y"]).sum(1)
        o = np.argsort(miss)
        return {"alpha_miss": int(o[-1]), "alpha_med": int(o[len(o) // 2])}[prof]
    if prof.startswith("beta"):
        o = np.argsort(sim["beta"])
        return {"beta_hi": int(o[-1]), "beta_med": int(o[len(o) // 2])}[prof]
    return None


def height_slices(B, npts):
    n, parent, data = B["n"], B["parent"], B["data"]
    t0 = np.asarray(B["sim"]["t"], float)
    T = B["truth"]
    prm = dict(B["fixed"], Lam_T=jnp.exp(T["uL"]), r=jnp.exp(jnp.asarray(T["lr"])), rate_levels=jnp.ones(1),
               Gam_T=jnp.exp(T["uG"]), alpha=jnp.asarray(T["a"]), beta=jnp.asarray(T["b"]))
    ll = jax.jit(lambda t: jnp.sum(B["ll_const"](t, prm, data)))
    internal = np.arange(n, len(parent))
    out = []
    for q in (0.1, 0.5, 0.9):
        v = int(internal[np.argmin(np.abs(t0[internal] - np.quantile(t0[internal], q)))])
        kids = np.where(parent == v)[0]
        lo = 0.0 if parent[v] < 0 else t0[parent[v]]
        hi = float(t0[kids].min())
        g = np.linspace(lo, hi, npts + 2)[1:-1]
        vals = [float(ll(jnp.asarray(t0).at[v].set(tv))) for tv in g]
        out.append(dict(node=v, quantile=q, t_true=float(t0[v]), t_lo=float(lo), t_hi=hi, grid=g.tolist(),
                        loglik=vals, loglik_true=float(ll(jnp.asarray(t0))),
                        n_desc_tips=int(np.sum(_desc_tips(parent, n, v)))))
    return out


def _desc_tips(parent, n, v):
    inside = np.zeros(len(parent), bool)
    inside[v] = True
    for u in range(len(parent) - 1, -1, -1):       # parents have larger ids
        if parent[u] >= 0 and inside[parent[u]]:
            inside[u] = True
    return inside[:n]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", type=int)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    ds, pi = divmod(a.task, len(PROFILES))
    Lam_T, Hbar = DATASETS[ds]
    prof = PROFILES[pi]
    n, npts = (25, 5) if a.smoke else (210, 21)
    t0 = time.time()
    B = build(n, Lam_T, Hbar, a.smoke)
    which = pick(B, prof)
    vg, ztrue, phi_true, bounds = make_problem(B, prof, which)
    l_truth = -float(vg(jnp.asarray(ztrue), phi_true)[0])
    # full fit: every psi free (prof 'full' leaves u_L, u_G free; constant rate shape)
    vg_full, zf0, _, bf = make_problem(B, "full", None)
    l_full, zfull, it_full, ok_full = fit(vg_full, zf0, 0.0, bf)
    grid = grid_for(prof, phi_true, Hbar, npts)
    # warm start for the profile problem from the full fit (same layout; profiled component overridden by phi)
    zstart = zfull.copy()
    if prof == "sym_Lr":
        S, _ = layout(n)
        zstart[S["uL"]] = zfull[S["uL"]]
    sweeps = {}
    for name, order in (("A", range(npts)), ("B", range(npts - 1, -1, -1))):
        z, vals, its = zstart.copy(), np.full(npts, np.nan), np.zeros(npts, int)
        for i in order:
            vals[i], z, its[i], _ = fit(vg, z, grid[i], bounds)
        sweeps[name] = (vals, its)
    # start C (added after the smoke test, before any real run): every grid point fitted afresh from the full fit,
    # because a sweep warm-started from an extreme point can carry dropout logits into the flat tail of the sigmoid
    vals, its = np.full(npts, np.nan), np.zeros(npts, int)
    for i in range(npts):
        vals[i], _, its[i], _ = fit(vg, zstart, grid[i], bounds)
    sweeps["C"] = (vals, its)
    allv = np.vstack([sweeps[s_][0] for s_ in "ABC"])
    prof_vals = allv.max(0)
    second = np.sort(allv, 0)[-2]
    # truth check: profile at phi_true, warm-started from the nearest sweep solution
    i0 = int(np.argmin(np.abs(grid - phi_true)))
    _, z_near, _, _ = fit(vg, zstart, grid[i0], bounds)
    l_at_true, _, _, _ = fit(vg, z_near, phi_true, bounds)
    slice_vals = np.array([-float(vg(jnp.asarray(ztrue), g)[0]) for g in grid])
    gmax = max(l_full, float(np.nanmax(prof_vals)), l_at_true)
    res = dict(task=a.task, smoke=a.smoke, n=n, k=K, Lam_T=Lam_T, Hbar=Hbar, Gam_T=B["Gam_T"], profile=prof,
               index=which, phi_true=float(phi_true), grid=grid.tolist(),
               loglik_truth=l_truth, loglik_full_fit=l_full, full_fit_iters=it_full, full_fit_ok=ok_full,
               global_max=gmax, profile_A=sweeps["A"][0].tolist(), profile_B=sweeps["B"][0].tolist(),
               iters_A=sweeps["A"][1].tolist(), iters_B=sweeps["B"][1].tolist(),
               profile_C=sweeps["C"][0].tolist(), iters_C=sweeps["C"][1].tolist(),
               best_minus_second=(prof_vals - second).tolist(),
               frac_points_best_alone_gt_0p5=float(np.mean(prof_vals - second > 0.5)),
               P=(prof_vals - gmax).tolist(), S=(slice_vals - slice_vals.max()).tolist(),
               profile_at_truth=l_at_true, truth_check_pass=bool(l_at_true >= l_truth - 1e-6),
               max_sweep_disagreement=float(np.max(np.abs(sweeps["A"][0] - sweeps["B"][0]))),
               frac_points_disagree_gt_0p5=float(np.mean(np.abs(sweeps["A"][0] - sweeps["B"][0]) > 0.5)),
               n_missing_entries=int((~B["sim"]["Y"]).sum()), entries=int(B["sim"]["Y"].size))
    if prof == "logLam":
        res["height_slices"] = height_slices(B, 41 if not a.smoke else 7)
    res["seconds"] = round(time.time() - t0, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "smoke_" if a.smoke else ""
    (OUT / f"{tag}task{a.task:02d}.json").write_text(json.dumps(res, indent=1))
    print(f"task {a.task} {prof} Lam_T={Lam_T} Hbar={Hbar}: {res['seconds']} s, truth check "
          f"{res['truth_check_pass']}, max sweep gap {res['max_sweep_disagreement']:.3g} nats")


if __name__ == "__main__":
    main()
