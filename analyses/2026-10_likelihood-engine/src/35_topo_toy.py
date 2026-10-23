#!/usr/bin/env python3
r"""
35_topo_toy.py -- one chain of the k = 30 topology toy (../CLAUDE.md section 11, revised plan; approved 2026-10-23 for the
k = 30 runs only -- the k = 166 run is on hold).

TASKS
  0-3   T-C1: likelihood OFF, stage D + topology, start = a prior draw (random topology, iid heights, prior parameters),
        1,000 warm-up + 4,000 iterations. Compared in 36 with closed forms / exact draws.
  4-9   T-D:  the toy clone (n 210, k 30, Lam_T 5.5, Hbar 0.10), stage D + topology. Starts (parameters always a prior
        draw): 4-5 the true tree with true heights; 6-7 perturbed = true tree + 20 random valid wide exchanges, true
        heights; 8-9 random = a prior draw of topology and heights. 1,000 warm-up, then iterations until --hours of
        wall-clock (default 11; job limit 12 h). Pre-registered read at ~4 h of sampling.
One iteration = 1 NUTS transition + K = 20 topology moves (10 narrow, 10 wide). Checkpoint every 100 iterations to
results/topo_toy/taskNN.npz (+ .json).
  10-13 T-C1 for v2b; 14-19 T-D v2a (subtree slide replaces wide exchange); 20-25 T-D v2b (v2a + one re-tuning of step
        size and mass matrix at iteration 1,000, topology moves paused during it). Approved 2026-10-23; same seeds as 0-9.
  --check   relabelling invariance (log pi unchanged when internal node ids are permuted; <= 1e-8 nats), move validity on
            2,000 proposals, and the cost of one iteration. Prints and exits.
  --smoke   n = 25 tree, 50 warm-up, 60 iterations.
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
OUT = HERE.parent / "results" / "topo_toy"
SEED = 23102026
K_MOVES = 20
SLIDE = 0.05                                   # subtree-slide proposal SD (fraction of the experiment)


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


T = load("topology", HERE / "34_topology.py")
S, eng, ref, jax, jnp = T.S, T.eng, T.ref, T.jax, T.jnp


V1 = dict(schedule=("narrow", "wide"), retune_at=0)
V2A = dict(schedule=("narrow", "slide"), retune_at=0)
V2B = dict(schedule=("narrow", "slide"), retune_at=1000)


def task_table():
    """0-9 the original sampler (v1). 10-25 the two approved changes (2026-10-23): subtree slide replaces wide exchange (v2a),
    plus one re-tuning of step size and mass matrix at iteration 1,000 (v2b). Each v2 task reuses its v1 twin's seeds
    (`start_task`), so it starts from the same tree, parameters and warm-up."""
    rows = [dict(kind="TC1", start="random", chain=c, start_task=c, **V1) for c in range(4)]
    for j, start in enumerate(("truth", "perturbed", "random")):
        rows += [dict(kind="TD", start=start, chain=c, start_task=4 + 2 * j + c, **V1) for c in range(2)]
    rows += [dict(kind="TC1", start="random", chain=c, start_task=c, version="v2b", **V2B) for c in range(4)]
    for version, cfg in (("v2a", V2A), ("v2b", V2B)):
        for j, start in enumerate(("truth", "perturbed", "random")):
            rows += [dict(kind="TD", start=start, chain=c, start_task=4 + 2 * j + c, version=version, **cfg)
                     for c in range(2)]
    for r in rows:
        r.setdefault("version", "v1")
    return rows


def prior_heights(model, n, rng):
    """n-1 iid branching heights from the tree prior, increasing (inverse of G, notes G.4.39)."""
    b, d, rho = model.tree
    r = b - d
    c = rho * b / r
    m1 = 1.0 + c * math.expm1(r)
    u = rng.random(n - 1)
    m = 1.0 / (1.0 - u * (1.0 - 1.0 / m1))
    return np.sort(np.log1p((m - 1.0) / c) / r)


def setup(n, kind):
    B = S.p24.build(n, 5.5, 0.10, False)
    model = S.Toy(B, "D", likelihood=kind != "TC1")
    G = T.Gibbs(model)
    t_true = np.asarray(model.true["t"])
    return B, model, G, np.asarray(B["parent"], np.int64), 1.0 - t_true


def start_state(row, model, G, parent_true, h_true, n, rng):
    if row["start"] == "random":
        parent, h = T.random_ranked_tree(n, rng, prior_heights(model, n, rng))
    else:
        parent, h = parent_true.copy(), h_true.copy()
        if row["start"] == "perturbed":
            parent = T.perturb(parent, h, n, rng, 20)
    T.check_tree(parent, h, n)
    ld = jax.jit(G.logdensity)
    for attempt in range(20):
        pos = model.prior_position(rng, h_true[n:])          # parameters from their priors (x replaced below)
        pos["x"] = jnp.asarray(ref.x_from_times(1.0 - h, parent, n))
        data = G.data(parent, h)
        if np.isfinite(float(ld(pos, data))):
            break
    return parent, h, pos, attempt + 1


def run_check(n):
    B, model, G, parent, h = setup(n, "TD")
    ld = jax.jit(G.logdensity)
    truth = model.truth_position()
    ld_std = float(jax.jit(model.logdensity)(truth))
    ld_ord = float(ld(truth, G.data(parent, h)))
    rng = np.random.default_rng(1)
    nn = len(parent)
    worst = abs(ld_ord - ld_std)
    for rep in range(5):
        perm = np.arange(nn)
        perm[n:nn - 1] = n + rng.permutation(nn - 1 - n)        # internal ids shuffled, root kept
        p2 = -np.ones(nn, np.int64)
        h2 = np.zeros(nn)
        for v in range(nn):
            p2[perm[v]] = perm[parent[v]] if parent[v] >= 0 else -1
            h2[perm[v]] = h[v]
        pos2 = dict(truth, x=jnp.asarray(ref.x_from_times(1.0 - h2, p2, n)))
        worst = max(worst, abs(float(ld(pos2, G.data(p2, h2))) - ld_std))
    print(f"relabelling: log pi (standard prepare) {ld_std:.6f}; worst |difference| over ordered + 5 permutations "
          f"{worst:.2e} nats -> {'PASS' if worst <= 1e-8 else 'FAIL'}")
    nv = {"narrow": 0, "wide": 0}
    for i in range(2000):
        kind = "narrow" if i % 2 == 0 else "wide"
        prop = (T.narrow if kind == "narrow" else T.wide)(parent, h, n, rng)
        if prop is not None:
            T.check_tree(prop[0], h, n)
            nv[kind] += 1
    print(f"moves: 2,000 proposals on the true tree, all valid trees; valid proposals narrow {nv['narrow']}/1000, "
          f"wide {nv['wide']}/1000")
    ns = 0
    for i in range(2000):
        prop = T.subtree_slide(parent, h, n, rng, SLIDE, model.tree)
        if prop is not None:
            T.check_tree(prop[0], prop[1], n)
            ns += 1
    print(f"subtree slide: 2,000 proposals on the true tree, all valid trees; {ns}/2000 inside the height bounds")
    st, ss, im, data, _ = G.warmup(jax.random.PRNGKey(0), truth, parent, h, 20)
    t0 = time.time()
    p = parent
    for i in range(5):
        st, p, data, _, rec = G.iterate(jax.random.PRNGKey(i), st, p, data, ss, im, rng, K_MOVES)
    print(f"cost: {(time.time() - t0) / 5:.2f} s per iteration (after a 20-step warm-up; NUTS cost depends on the step size)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", type=int, nargs="?")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--hours", type=float, default=11.0)
    a = ap.parse_args()
    n = 25 if a.smoke else 210
    if a.check:
        run_check(n)
        return
    row = task_table()[a.task]
    n_warm = 50 if a.smoke else 1000
    max_iter = 60 if a.smoke else (4000 if row["kind"] == "TC1" else 10 ** 6)
    t0 = time.time()
    B, model, G, parent_true, h_true = setup(n, row["kind"])
    rng = np.random.default_rng([SEED, row["start_task"]])
    parent, h, pos, attempts = start_state(row, model, G, parent_true, h_true, n, rng)
    true_cl = T.clades(parent_true, h_true, n)
    meta = dict(task=a.task, smoke=a.smoke, n=n, k=S.K, **row, n_warm=n_warm, K_moves=K_MOVES, slide_size=SLIDE,
                start_attempts=attempts,
                rf_start=len(T.clades(parent, h, n) ^ true_cl), rf_max=2 * (n - 2),
                root_min_true=T.root_split_min(parent_true, h_true, n))
    key = jax.random.PRNGKey(SEED + row["start_task"])
    k_warm, key = jax.random.split(key)
    state, ss, im, data, warm_lp = G.warmup(k_warm, pos, parent, h, n_warm)
    meta.update(step_size=ss, warm_seconds=round(time.time() - t0, 1))
    OUT.mkdir(parents=True, exist_ok=True)
    tag = ("smoke_" if a.smoke else "") + f"task{a.task:02d}"
    cols, parents, heights, scal = {}, [], [], {}
    pos_keys = ["uL", "usr", "uG", "mu", "usa", "usb"]

    def save():
        arrays = {k: np.asarray(v) for k, v in cols.items()}
        arrays.update({f"s_{k}": np.asarray(v) for k, v in scal.items()})
        arrays.update(parent=np.asarray(parents, np.int16), h=np.asarray(heights, np.float32),
                      warm_logdensity=warm_lp, inv_mass_x=np.asarray(im["x"]) if isinstance(im, dict) else np.asarray(im))
        np.savez_compressed(OUT / f"{tag}.tmp.npz", **arrays)
        (OUT / f"{tag}.tmp.npz").replace(OUT / f"{tag}.npz")
        meta.update(n_iter=len(parents), seconds=round(time.time() - t0, 1))
        (OUT / f"{tag}.json").write_text(json.dumps(meta, indent=1))

    save()
    it = 0
    while it < max_iter and (time.time() - t0) < a.hours * 3600:
        key, k = jax.random.split(key)
        if row["retune_at"] and it == (row["retune_at"] if not a.smoke else 30):
            t_r = time.time()
            k_r, key = jax.random.split(key)
            state, ss, im, data, _ = G.warmup(k_r, state.position, parent, h, n_warm)
            meta.update(retune_iteration=it, retune_seconds=round(time.time() - t_r, 1), step_size_retuned=ss)
        state, parent, data, h, rec = G.iterate(k, state, parent, data, ss, im, rng, K_MOVES, schedule=row["schedule"],
                                                slide_size=SLIDE)
        rec["rf"] = len(T.clades(parent, h, n) ^ true_cl)
        rec["root_min"] = T.root_split_min(parent, h, n)
        p = state.position
        rec.update({f"p_{q}": float(p[q]) for q in pos_keys})
        rec.update(p_eta0=float(p["eta"][0]), p_eta_a0=float(p["eta_a"][0]), p_zeta0=float(p["zeta"][0]))
        for kk, v in rec.items():
            cols.setdefault(kk, []).append(v)
        for kk, v in G.scalars(p).items():
            scal.setdefault(kk, []).append(v)
        parents.append(parent.copy())
        heights.append(h[n:].astype(np.float32))
        it += 1
        if it % 100 == 0 or it == max_iter:
            save()
    save()
    print(f"task {a.task} {row['kind']} {row['version']} {row['start']}: {it} iterations, {meta['seconds']} s, RF {meta['rf_start']} -> {cols['rf'][-1]}, "
          f"accept narrow {sum(cols['acc_n'])}/{sum(cols['tried_n'])}, wide {sum(cols['acc_w'])}/{sum(cols['tried_w'])}, "
          f"slide {sum(cols['acc_s'])}/{sum(cols['tried_s'])}, "
          f"divergent {sum(cols['divergent'])}")


if __name__ == "__main__":
    main()
