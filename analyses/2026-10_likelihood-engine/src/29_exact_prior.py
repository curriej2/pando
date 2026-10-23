#!/usr/bin/env python3
r"""
29_exact_prior.py -- exact (non-MCMC) draws from the toy's prior, for check C1 (../CLAUDE.md section 10).

Node heights. Given n, the founder at height 1 and the topology tau, the n-1 internal heights are iid draws from the
branching-time density, placed on the nodes by a uniformly random ordering consistent with tau (notes G.4.39-40).
  * iid draws by inverting G(h) = [1 - 1/m(h)] / [1 - 1/m(1)],  m(h) = 1 + c (e^{r h} - 1),  r = b - delta, c = rho b / r:
        m = 1 / (1 - u (1 - 1/m(1))),   h = log(1 + (m - 1)/c) / r.
  * a uniform ordering consistent with the tree (a uniform linear extension): repeatedly take the next node from the
    nodes whose parent is already placed, with probability proportional to the number of internal nodes in its
    subtree (for a forest the count of extensions is N!/prod(subtree sizes), so this is exactly uniform).
  * the largest height goes to the first node in the ordering, and so on down.
Parameters: closed-form draws from the priors of 28_sampler.py (PRIOR there).
"""
from __future__ import annotations

import math

import numpy as np


def internal_children(parent, n):
    nn = len(parent)
    kids = {v: [] for v in range(n, nn)}
    for u in range(n, nn - 1):
        kids[parent[u]].append(u)
    size = {}
    for v in range(n, nn):                      # children have smaller ids than parents
        size[v] = 1 + sum(size[u] for u in kids[v])
    return kids, size


def draw_heights(parent, n, b, delta, rho, size, rng):
    """(size, n-1) array: heights of internal nodes n..nn-1 (column j = node n+j)."""
    r = b - delta
    c = rho * b / r
    m1 = 1.0 + c * math.expm1(r)
    kids, sub = internal_children(parent, n)
    root = len(parent) - 1
    out = np.empty((size, n - 1))
    for s in range(size):
        u = rng.random(n - 1)
        m = 1.0 / (1.0 - u * (1.0 - 1.0 / m1))
        h = np.sort(np.log1p((m - 1.0) / c) / r)[::-1]
        avail, order = [root], []
        while avail:
            w = np.array([sub[v] for v in avail], float)
            i = rng.choice(len(avail), p=w / w.sum())
            v = avail.pop(i)
            order.append(v)
            avail.extend(kids[v])
        out[s, np.array(order) - n] = h
    return out


def draw_params(prior, n, k, size, rng):
    uL = rng.normal(*prior["uL"], size)
    sr = np.exp(rng.normal(*prior["usr"], size))
    eta = rng.normal(size=(size, k))
    gam = rng.exponential(prior["m_gam"], size)
    mu = rng.normal(*prior["mu"], size)
    sa = rng.exponential(prior["m_sa"], size)
    sb = np.exp(rng.normal(*prior["usb"], size))
    eta_a = rng.normal(size=(size, n))
    zeta = rng.normal(size=(size, k))
    return dict(log_Lam=uL, log_sigma_r=np.log(sr), log_r0=sr * eta[:, 0], log_Gam=np.log(gam), mu=mu,
                log_sigma_a=np.log(sa), alpha0=sa * eta_a[:, 0], log_sigma_b=np.log(sb), beta0=mu + sb * zeta[:, 0])
