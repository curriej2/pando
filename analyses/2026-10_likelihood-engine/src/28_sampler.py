#!/usr/bin/env python3
r"""
28_sampler.py -- fixed-topology NUTS on one simulated clone: the target, its priors, start points, and the BlackJAX run.

Approved by Justin 2026-10-22 ("PROPOSAL (2026-10-22) — the toy", ../CLAUDE.md section 10). Library imported by
30_toy.py and 31_toy_report.py. Env /data1/choij10/justin/envs/pando-hmc. Priors: notes/sciphy_notes.md G.4.41-G.4.52.

POSITION (a dict pytree; which keys exist depends on the stage)
  x      (n-1,)  ratio coordinates of the internal node heights                         stage A+
  uL            log Lam_T, Lam_T = the MEDIAN tape's expected edits over the experiment    B+
  eta    (k,)   tape-speed deviations, log r_z = sigma_r eta_z  (non-centred)             B+
  usr           log sigma_r                                                                B+
  uG            log Gam_T (silencing exposure; Hbar = 1 - exp(-Gam_T))                     C+
  mu            dropout level (logit)                                                      D
  eta_a  (n,)   cell deviations, alpha_c = sigma_a eta_a  [centred variant: key 'a' = alpha_c directly]
  usa           log sigma_alpha                                                            D
  zeta   (k,)   tape deviations, beta_z = mu + sigma_b zeta_z                              D
  usb           log sigma_beta                                                             D
Blocks not free are held at the simulator's truth (Lam_T r_z, alpha_c, beta_z, Gam_T as simulated).

LOG DENSITY = sum_z l_z [if likelihood] + log tree prior (b, delta, rho at truth: r = 7.65, c = 0.143)
             + log|dh/dx| [if x_jac] + parameter log priors, each stated on the sampled coordinate:
  uL ~ N(log 4, 0.5);  eta ~ N(0,1);  usr ~ N(log 0.35, 0.5)
  Gam_T ~ Exponential(mean 0.1)  =>  -e^uG/0.1 + uG   (the +uG is the Jacobian)  [= Beta(1,10) on Hbar]
  mu ~ N(0, 1.5);  eta_a ~ N(0,1);  sigma_a ~ Exponential(mean 0.5) => -e^usa/0.5 + usa;  zeta ~ N(0,1);  usb ~ N(0, 0.5)
  centred variant: a_c ~ N(0, sigma_a^2)  =>  -sum a^2/(2 sigma_a^2) - n log sigma_a
Constants that do not depend on the position are dropped.
"""
from __future__ import annotations

import importlib.util
import math
import os
import pathlib
import sys

import numpy as np
from scipy.optimize import minimize

os.environ.setdefault("JAX_PLATFORMS", "cpu")
HERE = pathlib.Path(__file__).resolve().parent
SIM = HERE.parents[1] / "2026-09_simulator" / "src"


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


p24 = load("profile_shapes", HERE / "24_profile_shapes.py")     # build(): the profile run's simulated clone
eng, ref = p24.eng, p24.ref
bd = load("bdtree", SIM / "01_bdtree.py")
import jax                                      # noqa: E402
import jax.numpy as jnp                         # noqa: E402
from jax.flatten_util import ravel_pytree       # noqa: E402
import blackjax                                 # noqa: E402

K = p24.K
STAGES = {"A": ("x",), "B": ("x", "rate"), "C": ("x", "rate", "sil"), "D": ("x", "rate", "sil", "drop")}
RHO, THETA = 0.1, 0.3                           # the library cell of the toy's tree
PRIOR = dict(uL=(math.log(4.0), 0.5), usr=(math.log(0.35), 0.5), m_gam=0.1, mu=(0.0, 1.5), m_sa=0.5, usb=(0.0, 0.5))


def tree_rc(n):
    b, d, _ = bd.rate_params(n, RHO, THETA)
    return b, d, RHO


class Toy:
    """One clone, one stage. likelihood=False gives the prior (check C1); x_jac=False drops the node Jacobian
    (provoked failure); centred=True samples alpha_c directly (provoked failure)."""

    def __init__(self, B, stage, likelihood=True, x_jac=True, centred=False):
        self.B, self.stage, self.likelihood, self.x_jac, self.centred = B, stage, likelihood, x_jac, centred
        self.n = B["n"]
        self.free = STAGES[stage]
        sim = B["sim"]
        self.tree = tree_rc(self.n)
        self.true = dict(Lam=float(sim["rec"].Lam_T), r=np.asarray(sim["r"], float),
                         alpha=np.asarray(sim["alpha"], float), beta=np.asarray(sim["beta"], float),
                         Gam=float(B["Gam_T"]), t=np.asarray(sim["t"], float))
        self.ll = B["ll_const"]
        self.data = B["data"]
        self.fixed = B["fixed"]

    # ---------------------------------------------------------------------------------------------------------
    def params(self, pos):
        """Model parameters (engine prm) from a position; blocks not free are at truth."""
        T = self.true
        if "rate" in self.free:
            Lam = jnp.exp(pos["uL"])
            r = jnp.exp(jnp.exp(pos["usr"]) * pos["eta"])
        else:
            Lam, r = jnp.asarray(T["Lam"]), jnp.asarray(T["r"])
        Gam = jnp.exp(pos["uG"]) if "sil" in self.free else jnp.asarray(T["Gam"])
        if "drop" in self.free:
            alpha = pos["a"] if self.centred else jnp.exp(pos["usa"]) * pos["eta_a"]
            beta = pos["mu"] + jnp.exp(pos["usb"]) * pos["zeta"]
        else:
            alpha, beta = jnp.asarray(T["alpha"]), jnp.asarray(T["beta"])
        return dict(self.fixed, Lam_T=Lam, r=r, rate_levels=jnp.ones(1), Gam_T=Gam, alpha=alpha, beta=beta)

    def log_prior_params(self, pos):
        lp = 0.0
        if "rate" in self.free:
            m, s = PRIOR["uL"]
            lp += -0.5 * ((pos["uL"] - m) / s) ** 2
            lp += -0.5 * jnp.sum(pos["eta"] ** 2)
            m, s = PRIOR["usr"]
            lp += -0.5 * ((pos["usr"] - m) / s) ** 2
        if "sil" in self.free:
            lp += -jnp.exp(pos["uG"]) / PRIOR["m_gam"] + pos["uG"]
        if "drop" in self.free:
            m, s = PRIOR["mu"]
            lp += -0.5 * ((pos["mu"] - m) / s) ** 2
            if self.centred:
                lp += -0.5 * jnp.sum(pos["a"] ** 2) * jnp.exp(-2 * pos["usa"]) - self.n * pos["usa"]
            else:
                lp += -0.5 * jnp.sum(pos["eta_a"] ** 2)
            lp += -jnp.exp(pos["usa"]) / PRIOR["m_sa"] + pos["usa"]
            lp += -0.5 * jnp.sum(pos["zeta"] ** 2)
            m, s = PRIOR["usb"]
            lp += -0.5 * ((pos["usb"] - m) / s) ** 2
        return lp

    def logdensity(self, pos):
        t = eng.times_from_x(pos["x"], self.data)
        lp = eng.log_tree_prior(t, *self.tree, self.data) + self.log_prior_params(pos)
        if self.x_jac:
            lp += eng.log_jacobian(pos["x"], self.data)
        if self.likelihood:
            lp += jnp.sum(self.ll(t, self.params(pos), self.data))
        return lp

    # ---------------------------------------------------------------------------------------------------------
    def derived(self, pos):
        """Per-draw quantities reported and compared with the truth (all invariant to the parameterisation)."""
        t = eng.times_from_x(pos["x"], self.data)
        out = dict(h=1.0 - t[self.n:])
        prm = self.params(pos)
        if "rate" in self.free:
            out.update(Lam=prm["Lam_T"], sigma_r=jnp.exp(pos["usr"]), absrate=prm["Lam_T"] * prm["r"],
                       gm_absrate=prm["Lam_T"] * jnp.exp(jnp.mean(jnp.log(prm["r"]))))
        if "sil" in self.free:
            out.update(Gam=prm["Gam_T"], Hbar=1.0 - jnp.exp(-prm["Gam_T"]))
        if "drop" in self.free:
            a, b = prm["alpha"], prm["beta"]
            out.update(mu=pos["mu"], sigma_a=jnp.exp(pos["usa"]), sigma_b=jnp.exp(pos["usb"]),
                       cell_eff=a - jnp.mean(a), tape_eff=b + jnp.mean(a), mean_logit=jnp.mean(a) + jnp.mean(b))
        return out

    def true_derived(self):
        T = self.true
        out = dict(h=1.0 - T["t"][self.n:])
        lr = np.log(T["r"])
        out.update(gm_absrate=T["Lam"] * np.exp(lr.mean()), absrate=T["Lam"] * T["r"], sigma_r=lr.std(),
                   Gam=T["Gam"], Hbar=1.0 - math.exp(-T["Gam"]),
                   cell_eff=T["alpha"] - T["alpha"].mean(), tape_eff=T["beta"] + T["alpha"].mean(),
                   mean_logit=T["alpha"].mean() + T["beta"].mean(),
                   sigma_a=T["alpha"].std(), sigma_b=T["beta"].std())
        return out

    # ---------------------------------------------------------------------------------------------------------
    def truth_position(self):
        """The simulator's truth written in this model's coordinates (used to start the mode search)."""
        T = self.true
        pos = dict(x=jnp.asarray(ref.x_from_times(T["t"], self.B["parent"], self.n)))
        if "rate" in self.free:
            lr = np.log(T["r"])
            s = lr.std()
            pos.update(uL=jnp.asarray(math.log(T["Lam"]) + lr.mean()), usr=jnp.asarray(math.log(s)),
                       eta=jnp.asarray((lr - lr.mean()) / s))
        if "sil" in self.free:
            pos["uG"] = jnp.asarray(math.log(T["Gam"]) if T["Gam"] > 0 else math.log(1e-3))
        if "drop" in self.free:
            a, b = T["alpha"], T["beta"]
            pos.update(mu=jnp.asarray(a.mean() + b.mean()), usa=jnp.asarray(math.log(a.std())),
                       zeta=jnp.asarray((b - b.mean()) / b.std()), usb=jnp.asarray(math.log(b.std())))
            if self.centred:
                pos["a"] = jnp.asarray(a - a.mean())
            else:
                pos["eta_a"] = jnp.asarray((a - a.mean()) / a.std())
        return pos

    def prior_position(self, rng, exact_heights):
        """A dispersed start: node heights from one exact tree-prior draw, parameters from their priors."""
        n = self.n
        t = np.ones(len(self.B["parent"]))
        t[n:] = 1.0 - exact_heights
        pos = dict(x=jnp.asarray(ref.x_from_times(t, self.B["parent"], n)))
        if "rate" in self.free:
            pos.update(uL=jnp.asarray(rng.normal(*PRIOR["uL"])), usr=jnp.asarray(rng.normal(*PRIOR["usr"])),
                       eta=jnp.asarray(rng.normal(size=K)))
        if "sil" in self.free:
            pos["uG"] = jnp.asarray(math.log(rng.exponential(PRIOR["m_gam"])))
        if "drop" in self.free:
            sa = rng.exponential(PRIOR["m_sa"])
            pos.update(mu=jnp.asarray(rng.normal(*PRIOR["mu"])), usa=jnp.asarray(math.log(sa)),
                       zeta=jnp.asarray(rng.normal(size=K)), usb=jnp.asarray(rng.normal(*PRIOR["usb"])))
            if self.centred:
                pos["a"] = jnp.asarray(sa * rng.normal(size=n))
            else:
                pos["eta_a"] = jnp.asarray(rng.normal(size=n))
        return pos

    def find_mode(self, start):
        """Mode of the sampled density (in q coordinates, Jacobians included) by L-BFGS."""
        flat0, unravel = ravel_pytree(start)
        vg = jax.jit(jax.value_and_grad(lambda f: -self.logdensity(unravel(f))))

        def f(z):
            v, g = vg(jnp.asarray(z))
            v, g = float(v), np.asarray(g, float)
            if not (np.isfinite(v) and np.all(np.isfinite(g))):
                return 1e15, np.zeros_like(z)
            return v, g
        res = minimize(f, np.asarray(flat0, float), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=20000, maxfun=40000, ftol=1e-14, gtol=1e-8, maxcor=30))
        return unravel(jnp.asarray(res.x)), -float(res.fun), int(res.nit), bool(res.success)


# -------------------------------------------------------------------------------------------------------------
# the run: window adaptation (step size + mass matrix, then frozen), then NUTS
# -------------------------------------------------------------------------------------------------------------

def run_chain(model, start, key, n_warm=1000, n_draw=1000, dense=False, target=0.8, chunk=100, on_chunk=None):
    """Warm-up, then NUTS in chunks of `chunk` draws; `on_chunk(result_so_far)` is called after the warm-up and after
    every chunk, so partial results can be read while the chain is still running."""
    logdensity = jax.jit(model.logdensity)
    warm = blackjax.window_adaptation(blackjax.nuts, logdensity, is_mass_matrix_diagonal=not dense,
                                      target_acceptance_rate=target)
    k_warm, k_draw = jax.random.split(key)
    (state, params), winfo = warm.run(k_warm, start, num_steps=n_warm)
    nuts = blackjax.nuts(logdensity, **params)
    warm_lp = getattr(getattr(winfo, "state", None), "logdensity", None)
    derive = jax.jit(jax.vmap(model.derived))

    @jax.jit
    def sample(state, keys):
        def one(st, k):
            st, info = nuts.step(k, st)
            return st, (st.position, st.logdensity, info.is_divergent, info.num_trajectory_expansions,
                        info.num_integration_steps, info.acceptance_rate, info.energy)
        return jax.lax.scan(one, state, keys)

    parts = []
    keys = jax.random.split(k_draw, n_draw)

    def assemble():
        res = dict(step_size=float(params["step_size"]), inv_mass=np.asarray(params["inverse_mass_matrix"]),
                   warm_logdensity=None if warm_lp is None else np.asarray(warm_lp), n_done=sum(len(p[1]) for p in parts))
        if not parts:
            return res
        cat = lambda i: np.concatenate([np.asarray(p[i]) for p in parts])
        pos = {k: np.concatenate([np.asarray(p[0][k]) for p in parts]) for k in parts[0][0]}
        der = {k: np.concatenate([np.asarray(p[7][k]) for p in parts]) for k in parts[0][7]}
        res.update(position=pos, derived=der, logdensity=cat(1), divergent=cat(2), depth=cat(3), n_steps=cat(4),
                   acceptance=cat(5), energy=cat(6))
        return res

    if on_chunk is not None:
        on_chunk(assemble())
    for i0 in range(0, n_draw, chunk):
        state, (pos, lp, div, depth, nsteps, acc, energy) = sample(state, keys[i0:i0 + chunk])
        parts.append((pos, lp, div, depth, nsteps, acc, energy, derive(pos)))
        if on_chunk is not None:
            on_chunk(assemble())
    return assemble()
