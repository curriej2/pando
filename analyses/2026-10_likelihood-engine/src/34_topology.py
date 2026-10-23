#!/usr/bin/env python3
r"""
34_topology.py -- HMC-within-Gibbs: topology moves on top of 28_sampler's fixed-topology target.
Approved by Justin 2026-10-23 for the k = 30 runs (../CLAUDE.md section 11, revised plan). Library imported by
35_topo_toy.py and 36_topo_report.py.

ONE ITERATION  one NUTS transition of the position (x, theta) given the topology T (step size and diagonal inverse mass
matrix frozen after a window-adapted warm-up at the start tree), then K MH moves on T with heights h and theta held fixed:
  narrow exchange (BEAST 2 `Exchange`, isNarrow=true): grandparent g uniform among internal nodes that are not the parent
      of two tips; p = its higher child, u = the other; swap a random child of p with u.
      log Hastings = log(#valid g before / #valid g after).
  wide exchange (BEAST 2 `Exchange`, isNarrow=false): two distinct non-root nodes i, j uniformly; swap them if the result
      is a valid timed tree (different parents, neither is the other's parent, h_j < h(pa i), h_i < h(pa j)); symmetric.
  At fixed h the tree prior (iid branching heights) and the parameter priors do not change, so
      log a = l(T') - l(T) + log Hastings,
  l = summed per-tape log-likelihood (0 with the likelihood off). Stated in h, so the x-Jacobian does not enter.
After an accepted move x is recomputed from h under the new tree and the NUTS state is re-initialised (its cached log
density and gradient belong to the old tree).
NODE ORDER  The engine's pruning scans data.internal in the order given and times_from_x scans it reversed, and the root is
node nn-1. prepare_ordered() builds Data with `internal` in children-before-parents order (internal nodes sorted by height)
and computes the lcp arrays in that order, so node ids need not satisfy "children have smaller ids". Ids persist across
moves (the x coordinate and its mass-matrix entry follow the node). Exchange moves never move the root.
"""
from __future__ import annotations

import importlib.util
import math
import pathlib
import sys
from functools import partial

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


S = load("sampler", HERE / "28_sampler.py")
eng, ref = S.eng, S.ref
jax, jnp, blackjax = S.jax, S.jnp, S.blackjax


# ---------------------------------------------------------------------------------------------------------------
# trees as parent arrays (tips 0..n-1, internal n..nn-1, root nn-1, parent[root] = -1)
# ---------------------------------------------------------------------------------------------------------------

def children_of(parent):
    nn = len(parent)
    ch = -np.ones((nn, 2), np.int64)
    cnt = np.zeros(nn, np.int64)
    for v in range(nn):
        p = parent[v]
        if p >= 0:
            ch[p, cnt[p]] = v
            cnt[p] += 1
    return ch


def prepare_ordered(parent, n, D, sym, Y, N, h):
    """eng.prepare with an explicit children-before-parents order (all nodes sorted by height h, tips h = 0)."""
    parent = np.asarray(parent, np.int64)
    nn = parent.size
    k = Y.shape[1]
    order = np.argsort(h, kind="stable")
    order = order[order != nn - 1]
    seq = -np.ones((nn, k, N), np.int64)
    ln = -np.ones((nn, k), np.int64)
    slot = np.arange(N)[None, :]
    seq[:n] = np.where(Y[..., None] & (slot[None] < D[..., None]), sym, -1)
    ln[:n] = np.where(Y, D, -1)
    for v in order:                                              # children before parents
        pv = parent[v]
        has = ln[v] >= 0
        if not has.any():
            continue
        fresh = has & (ln[pv] < 0)
        seq[pv, fresh], ln[pv, fresh] = seq[v, fresh], ln[v, fresh]
        both = has & ~fresh
        if both.any():
            m = np.minimum(ln[pv, both], ln[v, both])
            eq = (seq[pv, both] == seq[v, both]) & (slot < m[:, None])
            newlen = np.cumprod(eq, axis=1).sum(axis=1)
            ln[pv, both] = newlen
            s = seq[pv, both]
            s[slot >= newlen[:, None]] = -1
            seq[pv, both] = s
    children = children_of(parent)
    assert np.all(children[n:, 1] >= 0), "every internal node must have exactly two children"
    internal = np.array([v for v in np.argsort(h, kind="stable") if v >= n], np.int64)
    assert internal[-1] == nn - 1
    return eng.Data(parent=jnp.asarray(parent), children=jnp.asarray(children), internal=jnp.asarray(internal),
                    lcp_sym=jnp.asarray(seq), lcp_len=jnp.asarray(ln), tip_obs=jnp.asarray(Y),
                    tip_len=jnp.asarray(np.where(Y, D, 0)))


def check_tree(parent, h, n):
    nn = len(parent)
    assert parent[nn - 1] == -1 and np.sum(parent < 0) == 1
    ch = children_of(parent)
    assert np.all(ch[n:] >= 0) and np.all(ch[:n] < 0)
    v = np.arange(nn - 1)
    assert np.all(h[v] < h[parent[v]]), "a child is not below its parent"


def _isg(v, ch, n):
    """1 if v is internal and not the parent of two tips (an eligible narrow-exchange grandparent)."""
    return int(v >= n and not (ch[v, 0] < n and ch[v, 1] < n))


def narrow(parent, h, n, rng):
    ch = children_of(parent)
    nn = len(parent)
    valid = [g for g in range(n, nn) if _isg(g, ch, n)]
    if not valid:
        return None
    g = valid[rng.integers(len(valid))]
    p, u = ch[g]
    if h[p] < h[u]:
        p, u = u, p
    c2 = _isg(p, ch, n) + _isg(u, ch, n)
    i = ch[p, rng.integers(2)]
    new = parent.copy()
    new[i], new[u] = g, p
    ch2 = children_of(new)
    after = len(valid) - c2 + _isg(p, ch2, n) + _isg(u, ch2, n)
    return new, math.log(len(valid) / after)


def wide(parent, h, n, rng):
    nn = len(parent)
    i = rng.integers(nn - 1)
    j = rng.integers(nn - 2)
    j = j + (j >= i)
    pi, pj = parent[i], parent[j]
    if pi != pj and i != pj and j != pi and h[j] < h[pi] and h[i] < h[pj]:
        new = parent.copy()
        new[i], new[j] = pj, pi
        return new, 0.0
    return None


def clades(parent, h, n):
    """Set of clades (tip bitmasks as Python ints) of every internal node except the root."""
    nn = len(parent)
    mask = [0] * nn
    for v in range(n):
        mask[v] = 1 << v
    for v in np.argsort(h, kind="stable"):
        if parent[v] >= 0:
            mask[parent[v]] |= mask[v]
    return frozenset(mask[v] for v in range(n, nn - 1))


def root_split_min(parent, h, n):
    nn = len(parent)
    size = np.zeros(nn, np.int64)
    size[:n] = 1
    for v in np.argsort(h, kind="stable"):
        if parent[v] >= 0:
            size[parent[v]] += size[v]
    a, b = children_of(parent)[nn - 1]
    return int(min(size[a], size[b]))


def random_ranked_tree(n, rng, heights_asc):
    """Random joining of lineages at the given increasing heights (a uniform labelled history); ids n.. in height order."""
    nn = 2 * n - 1
    parent = -np.ones(nn, np.int64)
    h = np.zeros(nn)
    lin = list(range(n))
    for j, hh in enumerate(heights_asc):
        v = n + j
        a, b = rng.choice(len(lin), 2, replace=False)
        for idx in sorted((a, b), reverse=True):
            parent[lin.pop(idx)] = v
        lin.append(v)
        h[v] = hh
    return parent, h


def perturb(parent, h, n, rng, m):
    """m accepted (valid) wide exchanges away from the given tree."""
    done = 0
    while done < m:
        prop = wide(parent, h, n, rng)
        if prop is not None:
            parent = prop[0]
            done += 1
    return parent


def log_p1(h, tree):
    """Log branching-height density of the tree prior (engine log_tree_prior, one node; normaliser cancels in ratios)."""
    b, d, rho = tree
    r = b - d
    K = b * (1.0 - rho) - d
    return math.log(rho) + 2.0 * math.log(r) - r * h - 2.0 * math.log(b * rho + K * math.exp(-r * h))


def _subtree(c, ch):
    out, stack = [], [c]
    while stack:
        v = stack.pop()
        out.append(v)
        stack.extend(int(u) for u in ch[v] if u >= 0)
    return out


def subtree_slide(parent, h, n, rng, size, tree):
    """BEAST 2 SubtreeSlide with the root held fixed. i uniform over nodes whose parent p is not the root (always nn-3 of
    them); p's height moves by N(0, size^2), kept inside (h_i, h_root). Prune p (sibling s attaches to grandparent g). Up:
    re-attach on the unique ancestral lineage of s at the new height. Down: on a lineage drawn uniformly from those in s's
    subtree alive at the new height. log Hastings = +log(#down destinations) for a down move, -log(#down destinations of the
    reverse move) for an up move. Returns (parent', h', log Hastings + log tree-prior ratio) or None (out of bounds)."""
    nn = len(parent)
    root = nn - 1
    elig = np.nonzero((np.arange(nn) != root) & (parent != root))[0]
    i = int(elig[rng.integers(elig.size)])
    p = int(parent[i])
    g = int(parent[p])
    ch = children_of(parent)
    s = int(ch[p, 0] if ch[p, 1] == i else ch[p, 1])
    hn = h[p] + rng.normal(0.0, size)
    if not (h[i] < hn < h[root]):
        return None
    par = parent.copy()
    par[s] = g
    par[p] = -9                                                    # p detached while choosing the destination
    chp = -np.ones((nn, 2), np.int64)
    cnt = np.zeros(nn, np.int64)
    for v in range(nn):
        q = par[v]
        if q >= 0 and v != i:
            chp[q, cnt[q]] = v
            cnt[q] += 1

    def alive(c0, height):
        return [c for c in _subtree(c0, chp) if h[c] < height < h[par[c]]]

    if hn > h[p]:
        c = s
        while h[par[c]] <= hn:
            c = int(par[c])
        dest = c
        logH = -math.log(len(alive(dest, h[p])))
    else:
        cands = alive(s, hn)
        dest = int(cands[rng.integers(len(cands))])
        logH = math.log(len(cands))
    new = par.copy()
    new[p] = par[dest]
    new[dest] = p
    new[i] = p
    h2 = h.copy()
    h2[p] = hn
    return new, h2, logH + log_p1(hn, tree) - log_p1(h[p], tree)


# ---------------------------------------------------------------------------------------------------------------
# the Gibbs sampler
# ---------------------------------------------------------------------------------------------------------------

class Gibbs:
    def __init__(self, model):
        self.m = model
        sim = model.B["sim"]
        self.D, self.sym, self.Y = sim["D"], sim["sym"], sim["Y"]
        self.n = model.n
        m = model

        def logdensity(pos, data):
            t = eng.times_from_x(pos["x"], data)
            lp = eng.log_tree_prior(t, *m.tree, data) + m.log_prior_params(pos)
            if m.x_jac:
                lp += eng.log_jacobian(pos["x"], data)
            if m.likelihood:
                lp += jnp.sum(m.ll(t, m.params(pos), data))
            return lp

        def loglik(pos, data):
            if not m.likelihood:
                return jnp.zeros(())
            t = eng.times_from_x(pos["x"], data)
            return jnp.sum(m.ll(t, m.params(pos), data))

        kernel = blackjax.nuts.build_kernel()
        self.logdensity = logdensity
        self.loglik = jax.jit(loglik)
        self.times = jax.jit(eng.times_from_x)
        self.step = jax.jit(lambda key, st, data, ss, im: kernel(key, st, partial(logdensity, data=data), ss, im))
        self.init = jax.jit(lambda pos, data: blackjax.nuts.init(pos, partial(logdensity, data=data)))

    def data(self, parent, h):
        return prepare_ordered(parent, self.n, self.D, self.sym, self.Y, S.p24.N6, h)

    def scalars(self, pos):
        m, prm = self.m, self.m.params(pos)
        out = {}
        if "rate" in m.free:
            out.update(Lam=prm["Lam_T"], sigma_r=jnp.exp(pos["usr"]),
                       gm_absrate=prm["Lam_T"] * jnp.exp(jnp.mean(jnp.log(prm["r"]))))
        if "sil" in m.free:
            out["Hbar"] = 1.0 - jnp.exp(-prm["Gam_T"])
        if "drop" in m.free:
            a, b = prm["alpha"], prm["beta"]
            out.update(mu=pos["mu"], sigma_a=jnp.exp(pos["usa"]), sigma_b=jnp.exp(pos["usb"]),
                       mean_logit=jnp.mean(a) + jnp.mean(b))
        return {k: float(v) for k, v in out.items()}

    def warmup(self, key, start, parent, h, n_warm, target=0.8):
        """Window adaptation at a fixed tree. Compiled with the tree's Data as a traced ARGUMENT: closing over it made XLA
        constant-fold the (nn, k, N) arrays, which at k = 166 stalled compilation (found 2026-10-23)."""
        data = self.data(parent, h)

        def run(key, start, data):
            warm = blackjax.window_adaptation(blackjax.nuts, partial(self.logdensity, data=data),
                                              is_mass_matrix_diagonal=True, target_acceptance_rate=target)
            (state, params), winfo = warm.run(key, start, num_steps=n_warm)
            return state, params["step_size"], params["inverse_mass_matrix"], winfo.state.logdensity

        state, ss, im, wlp = jax.jit(run)(key, start, data)
        return state, float(ss), im, data, np.asarray(wlp)

    def iterate(self, key, state, parent, data, ss, im, rng, K, schedule=("narrow", "wide"), slide_size=0.05):
        """One NUTS transition, then K topology moves cycling through `schedule` (narrow / wide / slide)."""
        n = self.n
        state, info = self.step(key, state, data, ss, im)
        pos = state.position
        h = 1.0 - np.asarray(self.times(pos["x"], data))
        ll = float(self.loglik(pos, data))
        kinds = ("narrow", "wide", "slide")
        tried, valid, acc = ({k: 0 for k in kinds} for _ in range(3))
        changed = False
        for j in range(K):
            kind = schedule[j % len(schedule)]
            tried[kind] += 1
            if kind == "slide":
                prop = subtree_slide(parent, h, n, rng, slide_size, self.m.tree)
            else:
                prop = (narrow if kind == "narrow" else wide)(parent, h, n, rng)
                if prop is not None:
                    prop = (prop[0], h, prop[1])
            if prop is None:
                continue
            valid[kind] += 1
            new, h2, logr = prop
            data2 = self.data(new, h2)
            pos2 = dict(pos, x=jnp.asarray(ref.x_from_times(1.0 - h2, new, n)))
            ll2 = float(self.loglik(pos2, data2))
            if math.log(rng.random()) < ll2 - ll + logr:
                parent, h, data, ll, pos = new, h2, data2, ll2, pos2
                acc[kind] += 1
                changed = True
        if changed:
            state = self.init(pos, data)
        rec = dict(logdensity=float(state.logdensity), loglik=ll, divergent=bool(info.is_divergent),
                   n_steps=int(info.num_integration_steps), accept_nuts=float(info.acceptance_rate),
                   tried_n=tried["narrow"], tried_w=tried["wide"], tried_s=tried["slide"],
                   valid_n=valid["narrow"], valid_w=valid["wide"], valid_s=valid["slide"],
                   acc_n=acc["narrow"], acc_w=acc["wide"], acc_s=acc["slide"])
        return state, parent, data, h, rec
