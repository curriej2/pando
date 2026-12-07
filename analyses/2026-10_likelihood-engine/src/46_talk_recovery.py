#!/usr/bin/env python3
r"""
46_talk_recovery.py -- lab-meeting figure: how well does each sampler recover the true distribution, at the same compute, as
the number of unknowns grows (approved by Justin 2026-10-25; NUTS as in the real runs). Run under envs/pando-hmc.

TARGET   standard Gaussian in D = 2, 10, 100, 500 unknowns (truth: every unknown has mean 0, SD 1).
BUDGET   10,000 likelihood evaluations per run; a gradient counts as 2.4 (the engine's measured ratio, 0.094 s vs 0.039 s).
SAMPLERS random walk, step 2.38/sqrt(D) (the textbook optimum); NUTS (BlackJAX), step size and diagonal mass matrix from one
         window-adaptation warm-up per D, then frozen. Tuning is charged to neither. NUTS gradients = num_integration_steps.
         Every run starts from an exact draw (no burn-in), so differences are purely mixing.
REPEATS  100 runs per sampler per D; reference = 100 sets of 100 truly independent draws.
SCORE    from each run, the mean and the SD of unknown 1. "Worth ~K independent draws" = how many independent draws would scatter
         as much:  K_mean = 1 / Var(estimated means)  (sigma = 1);  K_sd = 1 / (2 Var(estimated SDs))  (normal theory).
         This is ESS measured from replicates -- no autocorrelation estimator. With 100 repeats, K is uncertain by ~+-14%.
Figure: figures/talk/hmc_3_recovery.png.  Numbers: results/talk_recovery.json.
"""
from __future__ import annotations

import json
import os
import pathlib

os.environ.setdefault("JAX_PLATFORMS", "cpu")
import jax
import jax.numpy as jnp
import numpy as np
import blackjax
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

jax.config.update("jax_enable_x64", True)
ENG = pathlib.Path(__file__).resolve().parent.parent
OUT = ENG / "figures" / "talk"
DS = [2, 10, 100, 500]
BUDGET, GRAD_COST, REPS, N_REF = 10_000, 2.4, 100, 100
RW_C, NUTS_C, REF_C, INK, INK2 = "#b45309", "#1d4ed8", "#6b7280", "#111827", "#6b7280"
plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})


def logdensity(q):
    return -0.5 * jnp.sum(q ** 2)


def run_nuts(D, key):
    k_start, k_warm, k_pilot, k_runs = jax.random.split(key, 4)
    start = jax.random.normal(k_start, (D,))
    warm = blackjax.window_adaptation(blackjax.nuts, logdensity, is_mass_matrix_diagonal=True)
    (_, params), _ = warm.run(k_warm, start, num_steps=1000)
    nuts = blackjax.nuts(logdensity, **params)

    def chain(k, n):
        k0, k1 = jax.random.split(k)
        st = nuts.init(jax.random.normal(k0, (D,)))                    # exact draw from the target

        def one(s, kk):
            s, info = nuts.step(kk, s)
            return s, (s.position[0], info.num_integration_steps, info.acceptance_rate, info.is_divergent)
        _, out = jax.lax.scan(one, st, jax.random.split(k1, n))
        return out

    pilot = jax.jit(lambda k: chain(k, 300))(k_pilot)
    steps_per = float(np.mean(np.asarray(pilot[1])))
    grads = BUDGET / GRAD_COST
    n_max = int(1.6 * grads / steps_per) + 50
    x0, steps, acc, div = jax.jit(jax.vmap(lambda k: chain(k, n_max)))(jax.random.split(k_runs, REPS))
    x0, steps = np.asarray(x0), np.asarray(steps)
    means, sds, ndraws = [], [], []
    for r in range(REPS):
        keep = np.cumsum(steps[r]) <= grads
        assert not keep.all(), "n_max too small: budget not exhausted"
        xs = x0[r][keep]
        means.append(xs.mean())
        sds.append(xs.std(ddof=1))
        ndraws.append(int(keep.sum()))
    return dict(means=means, sds=sds, draws_per_run=float(np.mean(ndraws)), steps_per_draw=steps_per,
                step_size=float(params["step_size"]), accept_stat=float(np.mean(np.asarray(acc))),
                divergences=int(np.asarray(div).sum()))


def run_rw(D, rng):
    s = 2.38 / np.sqrt(D)
    x = rng.standard_normal((REPS, D))
    lp = -0.5 * (x ** 2).sum(1)
    tot, tot2, acc = np.zeros(REPS), np.zeros(REPS), 0
    for _ in range(BUDGET):
        y = x + s * rng.standard_normal((REPS, D))
        ly = -0.5 * (y ** 2).sum(1)
        ok = np.log(rng.random(REPS)) < ly - lp
        x[ok], lp[ok] = y[ok], ly[ok]
        acc += ok.sum()
        tot += x[:, 0]
        tot2 += x[:, 0] ** 2
    m = tot / BUDGET
    sd = np.sqrt((tot2 / BUDGET - m ** 2) * BUDGET / (BUDGET - 1))
    return dict(means=m.tolist(), sds=sd.tolist(), draws_per_run=BUDGET, step=s, accept=acc / (REPS * BUDGET))


def run_ref(rng):
    x = rng.standard_normal((REPS, N_REF))
    return dict(means=x.mean(1).tolist(), sds=x.std(1, ddof=1).tolist(), draws_per_run=N_REF)


def worth(res):
    vm, vs = np.var(res["means"], ddof=1), np.var(res["sds"], ddof=1)
    return 1.0 / vm, 1.0 / (2 * vs)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(25102027)
    res = {}
    for i, D in enumerate(DS):
        res[D] = dict(rw=run_rw(D, rng), nuts=run_nuts(D, jax.random.PRNGKey(100 + i)), ref=run_ref(rng))
        for k_ in ("rw", "nuts", "ref"):
            km, ks = worth(res[D][k_])
            res[D][k_]["worth_mean"], res[D][k_]["worth_sd"] = km, ks
        print(D, {k_: (round(res[D][k_]["worth_mean"], 1), round(res[D][k_]["worth_sd"], 1)) for k_ in ("rw", "nuts", "ref")},
              "nuts draws/run", round(res[D]["nuts"]["draws_per_run"], 1), "steps/draw", round(res[D]["nuts"]["steps_per_draw"], 1),
              "div", res[D]["nuts"]["divergences"], flush=True)

    fig, axes = plt.subplots(2, len(DS), figsize=(20, 10.5), sharey="row")
    lab = {"rw": "random\nwalk", "nuts": "NUTS"}
    col = {"rw": RW_C, "nuts": NUTS_C, "ref": REF_C}
    jit = np.random.default_rng(0)
    for j, D in enumerate(DS):
        for row, (key, truth, wkey) in enumerate([("means", 0.0, "worth_mean"), ("sds", 1.0, "worth_sd")]):
            ax = axes[row, j]
            for xi, k_ in enumerate(("rw", "nuts")):                  # the reference strip and ≈K labels were dropped
                v = np.asarray(res[D][k_][key])                         # (Justin, 2026-10-25); both stay in the JSON
                ax.scatter(xi + jit.uniform(-0.2, 0.2, v.size), v, s=16, color=col[k_], alpha=0.6, lw=0)
            ax.axhline(truth, color=INK, lw=1.4, ls="--", zorder=0)
            ax.set_xticks([0, 1], [lab[k_] for k_ in ("rw", "nuts")] if row == 1 else ["", ""])
            ax.set_xlim(-0.6, 1.6)
            if row == 0:
                ax.set_title(f"{D} unknowns", loc="center", fontsize=17)
    axes[0, 0].set_ylabel("estimated centre of unknown 1\n(truth = 0)")
    axes[1, 0].set_ylabel("estimated spread (SD) of unknown 1\n(truth = 1)")
    fig.suptitle(f"Same compute ({BUDGET:,} likelihood evaluations per run): how close does each sampler get to the truth?\n"
                 f"Each dot = the estimate from one of {REPS} runs; dashed line = the true value.", x=0.01, ha="left", fontsize=17)
    fig.text(0.01, 0.01, f"Ideal bell-shaped target (standard Gaussian), not our posterior.  NUTS = BlackJAX, step size and mass "
             f"matrix tuned once per panel; a gradient counted as {GRAD_COST} likelihood evaluations.\n"
             "Random walk step 2.38/√D (the textbook optimum).  Every run starts from an exact draw, so this compares mixing, "
             "not burn-in.", fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0.05, 1, 0.93))
    fig.savefig(OUT / "hmc_3_recovery.png", dpi=200)
    plt.close(fig)
    (ENG / "results" / "talk_recovery.json").write_text(json.dumps(
        {str(D): {k_: {kk: vv for kk, vv in v.items() if kk not in ("means", "sds")} for k_, v in r.items()}
         for D, r in res.items()}, indent=1))


if __name__ == "__main__":
    main()
