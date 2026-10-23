#!/usr/bin/env python3
r"""
30_toy.py -- one task of the toy (../CLAUDE.md section 10, approved 2026-10-22): one chain of one configuration.

TASKS (56)
   0-39  main: clone (Hbar 0.10, Hbar 0) x stage (A, B, C, D) x chain 0-4; chains 0-3 start from a prior draw
         (heights from an exact tree-prior draw, parameters from their priors), chain 4 starts at the mode of the
         sampled density (found by L-BFGS from the truth) and records the log density there (the D/2 check)
  40-43  provoked: centred cell offsets, stage D, Hbar 0.10 (divergences expected)
  44-47  provoked: dense mass matrix, stage B, Hbar 0.10 (compare with the diagonal chains of tasks 4-8)
  48-51  C1: likelihood OFF, stage D, Hbar 0.10, 4,000 draws (compared with 29_exact_prior in 31)
  52-55  C1 provoked: likelihood off AND the node Jacobian dropped (C1 must fail)
Clone: the profile run's library tree (n 210, rho 0.1, theta 0.3, k 30), Lam_T 5.5 edits/tape (simulator's mean tape).
Writes results/toy/task{NN}.npz (+ .json metadata). Warm-up 1,000, draws 1,000 (C1: 4,000).
usage: 30_toy.py TASK [--smoke]   (smoke: n = 25 tree, 100 warm-up, 100 draws)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "results" / "toy"
SEED = 22102026


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


S = load("sampler", HERE / "28_sampler.py")
X = load("exact_prior", HERE / "29_exact_prior.py")
jax, jnp = S.jax, S.jnp


def task_table():
    rows = []
    for hbar in (0.10, 0.0):
        for stage in "ABCD":
            for chain in range(5):
                rows.append(dict(kind="main", hbar=hbar, stage=stage, chain=chain))
    rows += [dict(kind="centred", hbar=0.10, stage="D", chain=c) for c in range(4)]
    rows += [dict(kind="dense", hbar=0.10, stage="B", chain=c) for c in range(4)]
    rows += [dict(kind="C1", hbar=0.10, stage="D", chain=c) for c in range(4)]
    rows += [dict(kind="C1_nojac", hbar=0.10, stage="D", chain=c) for c in range(4)]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", type=int)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    row = task_table()[a.task]
    n = 25 if a.smoke else 210
    n_warm, n_draw = (100, 100) if a.smoke else (1000, 1000)
    if row["kind"].startswith("C1"):
        n_draw = 400 if a.smoke else 4000
    t0 = time.time()
    B = S.p24.build(n, 5.5, row["hbar"], False)
    model = S.Toy(B, row["stage"], likelihood=not row["kind"].startswith("C1"),
                  x_jac=row["kind"] != "C1_nojac", centred=row["kind"] == "centred")
    rng = np.random.default_rng([SEED, a.task])
    meta = dict(task=a.task, smoke=a.smoke, n=n, k=S.K, **row, n_warm=n_warm, n_draw=n_draw)
    logdensity = jax.jit(model.logdensity)
    if row["kind"] == "main" and row["chain"] == 4:
        start, lp_mode, nit, ok = model.find_mode(model.truth_position())
        meta.update(start="mode", logdensity_mode=lp_mode, mode_iters=nit, mode_ok=ok,
                    logdensity_truth=float(logdensity(model.truth_position())))
    else:
        b, d, rho = model.tree
        for attempt in range(20):
            h = X.draw_heights(B["parent"], n, b, d, rho, 1, rng)[0]
            start = model.prior_position(rng, h)
            if np.isfinite(float(logdensity(start))):
                break
        meta.update(start="prior draw", start_attempts=attempt + 1)
    meta["logdensity_start"] = float(logdensity(start))
    flat, _ = S.ravel_pytree(start)
    meta["D"] = int(flat.size)
    meta["true"] = {k: np.asarray(v).tolist() for k, v in model.true_derived().items()}
    OUT.mkdir(parents=True, exist_ok=True)
    tag = ("smoke_" if a.smoke else "") + f"task{a.task:02d}"

    def save(res):
        """Called after the warm-up and after every 100 draws: partial results are readable mid-run."""
        meta.update(seconds=round(time.time() - t0, 1), step_size=res["step_size"], n_done=res["n_done"],
                    complete=res["n_done"] == n_draw)
        arrays = dict(inv_mass=res["inv_mass"])
        if res["warm_logdensity"] is not None:
            arrays["warm_logdensity"] = res["warm_logdensity"]
        if res["n_done"]:
            arrays.update({f"der_{k}": v for k, v in res["derived"].items()})
            arrays.update({f"pos_{k}": v for k, v in res["position"].items()})
            arrays.update({k: res[k] for k in ("logdensity", "divergent", "depth", "n_steps", "acceptance", "energy")})
        np.savez_compressed(OUT / f"{tag}.tmp.npz", **arrays)
        (OUT / f"{tag}.tmp.npz").replace(OUT / f"{tag}.npz")
        (OUT / f"{tag}.json").write_text(json.dumps(meta, indent=1))

    res = S.run_chain(model, start, jax.random.PRNGKey(SEED + a.task), n_warm=n_warm, n_draw=n_draw,
                      dense=row["kind"] == "dense", on_chunk=save)
    print(f"task {a.task} {row}: D={meta['D']} {meta['seconds']} s, step {res['step_size']:.3g}, "
          f"divergent {int(res['divergent'].sum())}, mean steps {res['n_steps'].mean():.1f}, "
          f"accept {res['acceptance'].mean():.3f}")


if __name__ == "__main__":
    main()
