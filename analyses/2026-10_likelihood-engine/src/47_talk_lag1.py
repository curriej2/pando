#!/usr/bin/env python3
r"""
47_talk_lag1.py -- lab-meeting figure: how alike are consecutive draws? (approved by Justin 2026-10-25). Run under envs/pando-hmc.

Same target and samplers as 46: standard Gaussian in D = 10, 100, 500 unknowns; random walk with step 2.38/sqrt(D) (every step
kept, so a rejected proposal repeats the previous point); NUTS (BlackJAX) with step size and diagonal mass matrix from one
window-adaptation warm-up per D. Each chain starts from an exact draw; 2,000 consecutive draws per sampler per D.
Panel: unknown 1 at draw i (x) against draw i+1 (y). Lag-1 correlation r = corr(x_i, x_{i+1}); 1 = the next draw repeats this one,
0 = unrelated, < 0 = it tends to land on the other side. Per DRAW, not per unit of compute (NUTS draws cost more; see 46).
Figure: figures/talk/hmc_4_lag1.png.  Numbers: results/talk_lag1.json.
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
DS, NDRAW = [10, 100, 500], 2000
RW_C, NUTS_C, INK, INK2 = "#b45309", "#1d4ed8", "#111827", "#6b7280"
plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})


def logdensity(q):
    return -0.5 * jnp.sum(q ** 2)


def nuts_chain(D, key):
    k0, k1, k2 = jax.random.split(key, 3)
    warm = blackjax.window_adaptation(blackjax.nuts, logdensity, is_mass_matrix_diagonal=True)
    (_, params), _ = warm.run(k0, jax.random.normal(k1, (D,)), num_steps=1000)
    nuts = blackjax.nuts(logdensity, **params)
    st = nuts.init(jax.random.normal(jax.random.fold_in(k1, 1), (D,)))

    def one(s, kk):
        s, info = nuts.step(kk, s)
        return s, (s.position[0], info.num_integration_steps)
    _, (x, steps) = jax.lax.scan(one, st, jax.random.split(k2, NDRAW))
    return np.asarray(x), float(np.mean(np.asarray(steps)))


def rw_chain(D, rng):
    s = 2.38 / np.sqrt(D)
    x = rng.standard_normal(D)
    lp = -0.5 * x @ x
    out, acc = [], 0
    for _ in range(NDRAW):
        y = x + s * rng.standard_normal(D)
        ly = -0.5 * y @ y
        if np.log(rng.random()) < ly - lp:
            x, lp = y, ly
            acc += 1
        out.append(x[0])
    return np.array(out), acc / NDRAW


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(25102028)
    fig, axes = plt.subplots(2, len(DS), figsize=(18, 11.5), sharex=True, sharey=True)
    res = {}
    for j, D in enumerate(DS):
        xr, acc = rw_chain(D, rng)
        xn, steps = nuts_chain(D, jax.random.PRNGKey(200 + j))
        res[D] = {}
        for row, (name, x, col) in enumerate([("random walk", xr, RW_C), ("NUTS", xn, NUTS_C)]):
            ax = axes[row, j]
            r = float(np.corrcoef(x[:-1], x[1:])[0, 1])
            ax.scatter(x[:-1], x[1:], s=6, color=col, alpha=0.35, lw=0)
            ax.plot([-4, 4], [-4, 4], color=INK2, lw=1, ls=":", zorder=0)
            ax.set_xlim(-4, 4)
            ax.set_ylim(-4, 4)
            ax.set_aspect("equal")
            ax.text(0.04, 0.96, f"r = {r:.2f}", transform=ax.transAxes, va="top", fontsize=17, fontweight="bold", color=col)
            if row == 0:
                ax.set_title(f"{D} unknowns", fontsize=17)
                ax.text(0.96, 0.04, f"{100 * (1 - acc):.0f}% of steps rejected\n(a repeat: lands on the diagonal)",
                        transform=ax.transAxes, va="bottom", ha="right", fontsize=12, color=INK2)
                lo, hi = np.percentile(x, [1, 99])
                if hi - lo < 3:
                    ax.text(0.04, 0.84, f"{NDRAW:,} steps cover only\n{lo:.1f} to {hi:.1f} (of about ±3)",
                            transform=ax.transAxes, va="top", fontsize=12, color=col)
            else:
                ax.set_xlabel("unknown 1, this draw")
            if j == 0:
                ax.set_ylabel(f"{name}\nunknown 1, next draw")
            res[D]["rw" if row == 0 else "nuts"] = dict(lag1=r, **({"accept": acc} if row == 0 else {"steps_per_draw": steps}))
    fig.suptitle(f"How alike are consecutive draws?  Each dot = one draw against the next ({NDRAW:,} consecutive draws).\n"
                 "r = 1: the next draw repeats this one;  r = 0: unrelated;  r < 0: it tends to land on the other side of "
                 "the centre.  Dotted line = no movement.",
                 x=0.01, ha="left", fontsize=17)
    fig.text(0.01, 0.01, "Ideal bell-shaped target (standard Gaussian), not our posterior.  Per draw, not per unit of compute: a "
             "NUTS draw costs several gradients (≈" + ", ".join(f"{res[D]['nuts']['steps_per_draw']:.0f}" for D in DS)
             + " here), a random-walk step one likelihood.", fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.92))
    fig.savefig(OUT / "hmc_4_lag1.png", dpi=200)
    plt.close(fig)
    (ENG / "results" / "talk_lag1.json").write_text(json.dumps({str(k): v for k, v in res.items()}, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
