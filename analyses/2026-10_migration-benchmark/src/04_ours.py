#!/usr/bin/env python3
r"""
04_ours.py TASK --version {v1,v2a,v2b} -- our HMC-within-Gibbs sampler (likelihood engine src/28, /34) on one simulated benchmark
clone, one chain. Step 4 of the benchmark (engine CLAUDE.md section 12); launch delegated to Claude under Justin's rule of
2026-10-23 (T-C1 of the chosen version passes; parsimony trees exist; version = most ESS(RF) per hour at the k = 30 4 h read).

TASKS  24 clones (results/sims/ours_clones.txt) x 4 chains: chains 0-1 start from the two most dissimilar trees in Park's
       near-optimal set for that clone (03_near_optimal.py + the grid run: distinct 7d trees within 1% of the best score; one
       tree used twice if only one is distinct), heights drawn from the tree prior on that topology; chains 2-3 start from the
       true tree and true heights (the convergence reference). Parameters always start from prior draws.
MODEL  stage D (all continuous blocks free) + topology. Fixed at truth: the clock-(ii) rate shape (relative 1 / 0.45 / 0.12 at
       knots day 10, 24), composition xi, silencing shape. Tree prior: the lung library's (b, delta) for its n and rho at theta 0.5,
       re-tuned to the 42/45 duration of the clone (founder day 3), with the engine's founder at day 0 -- so the prior allows
       splits in days 0-3, which the simulation cannot make (disclosed misspecification). Priors as the toy (28 PRIOR).
RECORD per iteration: as 35_topo_toy (moves, NUTS, scalars, parent, heights) plus k = Fitch count of the organ labels on the
       current tree (lung root) and RF to the true tree. Warm-up 1,000; run until --hours. Checkpoint every 50 iterations.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import pathlib
import re
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
ENG = ROOT.parents[0] / "2026-10_likelihood-engine" / "src"
SIMS = ROOT / "results" / "sims"
TREES = ROOT / "park_out" / "work" / "trees"
OUT = ROOT / "results" / "ours"
SEED = 25102026
K_MOVES = 20
SCHED = {"v1": (("narrow", "wide"), 0), "v2a": (("narrow", "slide"), 0), "v2b": (("narrow", "slide"), 1000)}


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


T = load("topology", ENG / "34_topology.py")
S, eng, ref, jax, jnp = T.S, T.eng, T.ref, T.jax, T.jnp
X = load("exact_prior", ENG / "29_exact_prior.py")
SIMMOD = load("bench_sim", HERE / "01_simulate.py")
ed, sl, bd = SIMMOD.ed, SIMMOD.sl, S.bd


# ---------------------------------------------------------------------------------------------------------------
# trees from Park's newick output
# ---------------------------------------------------------------------------------------------------------------

def parse_newick(text, n, rng):
    """Rooted newick with tips '{clone}_c{i:04d}' -> parent array in library convention (children before parents, root
    last). Branch lengths ignored; polytomies resolved by random joining."""
    text = re.sub(r":[0-9eE.+\-]+", "", text.strip().rstrip(";"))
    pos = 0

    def node():
        nonlocal pos
        if text[pos] == "(":
            pos += 1
            kids = [node()]
            while text[pos] == ",":
                pos += 1
                kids.append(node())
            assert text[pos] == ")"
            pos += 1
            while pos < len(text) and text[pos] not in ",)":        # internal label, ignored
                pos += 1
            return kids
        m = re.match(r"[^,()]+", text[pos:])
        pos += len(m.group(0))
        return int(m.group(0).rsplit("_c", 1)[1])

    tree = node()
    parent = -np.ones(2 * n - 1, np.int64)
    nxt = [n]

    def build(t):
        if isinstance(t, int):
            return t
        ids = [build(c) for c in t]
        while len(ids) > 2:                                          # resolve a polytomy
            a, b = sorted(rng.choice(len(ids), 2, replace=False), reverse=True)
            v = nxt[0]
            nxt[0] += 1
            parent[ids[a]] = parent[ids[b]] = v
            ids = [x for k, x in enumerate(ids) if k not in (a, b)] + [v]
        if len(ids) == 1:
            return ids[0]
        v = nxt[0]
        nxt[0] += 1
        parent[ids[0]] = parent[ids[1]] = v
        return v

    root = build(tree)
    assert root == 2 * n - 2 and np.sum(parent < 0) == 1
    return parent


def near_optimal_pair(clone, n, rng):
    trees = []
    for d in sorted(TREES.glob(f"{clone}_*")):
        f, m = d / "mp_tree.nwk", d / "meta.json"
        if f.exists() and m.exists():
            meta = json.loads(m.read_text())
            if meta.get("mp_score_final") is not None:
                trees.append((meta["mp_score_final"], parse_newick(f.read_text(), n, rng), d.name))
    assert trees, f"{clone}: no parsimony trees"
    best = min(s for s, _, _ in trees)
    keep, seen = [], set()
    for s, p, name in trees:
        if s <= 1.01 * best:
            h = np.zeros(len(p))
            h[n:] = np.arange(1, n)                                  # postorder ids: a valid height order
            cl = T.clades(p, h, n)
            if cl not in seen:
                seen.add(cl)
                keep.append((s, p, name, cl))
    if len(keep) == 1:
        return keep[0], keep[0], len(trees), 1
    pairs = [(len(a[3] ^ b[3]), i, j) for i, a in enumerate(keep) for j, b in enumerate(keep) if i < j]
    _, i, j = max(pairs)
    return keep[i], keep[j], len(trees), len(keep)


# ---------------------------------------------------------------------------------------------------------------
# the model
# ---------------------------------------------------------------------------------------------------------------

class _Rec:
    def __init__(self, lam):
        self.Lam_T = lam


class Clone(S.Toy):
    def __init__(self, B, rate_levels, tree):
        super().__init__(B, "D")
        self.tree = tree
        self.rate_levels = jnp.asarray(rate_levels, float)

    def params(self, pos):
        prm = super().params(pos)
        prm["rate_levels"] = self.rate_levels
        return prm


def build(clone):
    arr = dict(np.load(SIMS / f"{clone}.npz"))
    meta = json.loads((SIMS / f"{clone}.json").read_text())
    n = meta["n"]
    knots, levels = tuple(meta["rate_knots"]), tuple(meta["rate_levels"])
    rec = ed.Recorder(k=meta["k"], Lam_T=meta["Lam_T"], r=np.asarray(meta["tape_r"]), rate_knots=knots, rate_levels=levels,
                      shares=((0.0,),))
    ck, xi = eng.comp_epochs_from_recorder(rec)
    sp = sl.SilencingParams(meta["Hbar"], (0.0, 1.0), (1.0,))
    shape = sl.Shape(sp.knots, sp.levels)
    D, sym, Y = arr["D"].astype(int), arr["sym"].astype(int), arr["Y"].astype(bool)
    k = D.shape[1]
    S.K = k                                                          # 28's module-level tape count (prior draws) -- 30 there
    sim = dict(rec=_Rec(meta["Lam_T"]), r=np.asarray(meta["tape_r"]), alpha=np.zeros(n), beta=np.zeros(k), t=arr["t"],
               D=D, sym=sym, Y=Y)
    B = dict(parent=arr["parent"], n=n, sim=sim, data=eng.prepare(arr["parent"], n, D, sym, Y, 6),
             fixed=dict(logxi=jnp.asarray(eng.safe_logxi(xi)), sil_levels=jnp.asarray(shape.omega), m=jnp.ones(2 * n - 1)),
             ll_const=eng.make_loglik(6, knots, tuple(ck), tuple(shape.kappa)), Gam_T=-math.log(1 - meta["Hbar"]))
    rho = meta["rho"]
    b, d, _ = bd.rate_params(n, rho, 0.5, T=42.0 / 45.0)
    return Clone(B, levels, (b, d, rho)), arr, meta


def fitch(parent, h, organ, n):
    ch = T.children_of(parent)
    INF = 10 ** 9
    cost = np.zeros((len(parent), 2), np.int64)
    for v in np.argsort(h, kind="stable"):
        if v < n:
            cost[v] = (0, INF) if organ[v] == 0 else (INF, 0)
        else:
            for s in (0, 1):
                cost[v, s] = sum(min(cost[c, s], cost[c, 1 - s] + 1) for c in ch[v])
    return int(cost[len(parent) - 1, 0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", type=int, nargs="?")
    ap.add_argument("--clone", default=None, help="run this clone directly (dating arm) instead of a counting task")
    ap.add_argument("--chain", type=int, default=0, help="with --clone: 0-1 parsimony start, 2-3 truth start")
    ap.add_argument("--rho-mult", type=float, default=1.0,
                    help="multiply the tree prior's rho, i.e. c = rho b / r, by this (misspecified-prior arm; r unchanged)")
    ap.add_argument("--version", required=True, choices=list(SCHED))
    ap.add_argument("--hours", type=float, default=46.0)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    if a.clone:
        clone, chain = a.clone, a.chain
        seed_id = 10 ** 6 + int(clone[1:]) * 100 + chain + (0 if a.rho_mult == 1.0 else 10 if a.rho_mult > 1 else 20)   # distinct per (clone, chain, arm); clear of counting tasks 0-95
    else:
        clones = (SIMS / "ours_clones.txt").read_text().split()
        clone, chain = clones[a.task // 4], a.task % 4
        seed_id = a.task
    schedule, retune_at = SCHED[a.version]
    n_warm = 30 if a.smoke else 1000
    t0 = time.time()
    model, arr, meta = build(clone)
    if a.rho_mult != 1.0:
        b_, d_, rho_ = model.tree
        model.tree = (b_, d_, rho_ * a.rho_mult)
    n = meta["n"]
    G = T.Gibbs(model)
    rng = np.random.default_rng([SEED, seed_id])
    parent_true = np.asarray(arr["parent"], np.int64)
    h_true = 1.0 - np.asarray(arr["t"])
    true_cl = T.clades(parent_true, h_true, n)
    if chain < 2:
        A, Bt, n_runs, n_distinct = near_optimal_pair(clone, n, rng)
        pick = (A, Bt)[chain]
        parent = pick[1]
        b, d, rho = model.tree
        h = np.zeros(2 * n - 1)
        h[n:] = X.draw_heights(parent, n, b, d, rho, 1, rng)[0]
        start = dict(kind="parsimony", source=pick[2], score=pick[0], n_runs=n_runs, n_near_optimal_distinct=n_distinct)
    else:
        parent, h = parent_true.copy(), h_true.copy()
        start = dict(kind="truth")
    T.check_tree(parent, h, n)
    ld = jax.jit(G.logdensity)
    for attempt in range(20):
        pos = model.prior_position(rng, h_true[n:])
        pos["x"] = jnp.asarray(ref.x_from_times(1.0 - h, parent, n))
        if np.isfinite(float(ld(pos, G.data(parent, h)))):
            break
    organ = arr["organ"]
    key = jax.random.PRNGKey(SEED + seed_id)
    k_warm, key = jax.random.split(key)
    state, ss, im, data, warm_lp = G.warmup(k_warm, pos, parent, h, n_warm)
    info = dict(task=a.task, rho_mult=a.rho_mult, clone=clone, chain=chain, version=a.version, schedule=list(schedule), retune_at=retune_at,
                start=start, n=n, k=int(arr["D"].shape[1]), m=meta["m"], mF=meta["mF"], gen=meta["gen"],
                pattern=meta["pattern"], rf_start=len(T.clades(parent, h, n) ^ true_cl), k_start=fitch(parent, h, organ, n),
                tree_prior=list(model.tree), step_size=ss, warm_seconds=round(time.time() - t0, 1), smoke=a.smoke)
    OUT.mkdir(parents=True, exist_ok=True)
    tag = ("smoke_" if a.smoke else "") + f"{clone}_ch{chain}" + ("" if a.rho_mult == 1.0 else f"_rho{a.rho_mult:g}x")
    cols, parents, heights = {}, [], []

    def save():
        arrays = {kk: np.asarray(v) for kk, v in cols.items()}
        arrays.update(parent=np.asarray(parents, np.int16), h=np.asarray(heights, np.float32), warm_logdensity=warm_lp)
        np.savez_compressed(OUT / f"{tag}.tmp.npz", **arrays)
        (OUT / f"{tag}.tmp.npz").replace(OUT / f"{tag}.npz")
        info.update(n_iter=len(parents), seconds=round(time.time() - t0, 1))
        (OUT / f"{tag}.json").write_text(json.dumps(info, indent=1, default=float))

    save()
    it = 0
    max_iter = 10 if a.smoke else 10 ** 7
    while it < max_iter and time.time() - t0 < a.hours * 3600:
        key, kk = jax.random.split(key)
        if retune_at and it == retune_at:
            t_r = time.time()
            k_r, key = jax.random.split(key)
            state, ss, im, data, _ = G.warmup(k_r, state.position, parent, h, n_warm)
            info.update(retune_iteration=it, retune_seconds=round(time.time() - t_r, 1), step_size_retuned=ss)
        state, parent, data, h, rec = G.iterate(kk, state, parent, data, ss, im, rng, K_MOVES, schedule=schedule)
        rec["rf"] = len(T.clades(parent, h, n) ^ true_cl)
        rec["k"] = fitch(parent, h, organ, n)
        rec.update(G.scalars(state.position))
        for c, v in rec.items():
            cols.setdefault(c, []).append(v)
        parents.append(parent.copy())
        heights.append(h[n:].astype(np.float32))
        it += 1
        if it % 50 == 0:
            save()
    save()
    print(f"{tag}: {it} iterations in {info['seconds']} s; start {start['kind']} RF {info['rf_start']} k {info['k_start']}; "
          f"mF {meta['mF']}; final k {cols['k'][-1] if cols else None}")


if __name__ == "__main__":
    main()
