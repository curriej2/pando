#!/usr/bin/env python3
r"""
Q0 Step D1 PART B (approved by Justin 2026-12-06; notes/q0_draft.md "PROPOSAL (2026-12-06): Step D1 Part B").

QUESTION  With NO deceleration anywhere, how much apparent slowdown does pooling cells of different
          speed MANUFACTURE?  Deterministic quadrature -- no generator, no random draws, no seed.

COUNTERFACTUAL  mu_cz(t) = r_c * lam_z * t   (constant rate in time), r_c the cell's speed multiplier
          with E[r] = 1 and spread CV_a within arm a.  Capacity m ~ g_a(m) (MEASURED, depth-independent
          by Step 1B' Gate A).  X ~ Poisson(mu).  Observation, exactly `63.categories`'s F1 rule:
              X = 0            -> entry invisible (zero truncation)
              1 <= X < m       -> OPEN at depth X        -> bucket X-1          (exact)
              X >= m, m = 6    -> FULL                   -> bucket 5            (P(X >= 6))
              X >= m, m < 6    -> CLOSED-SHORT at m      -> bucket 5+m          (P(X >= m))
          The X>=1 event is INSIDE the quadrature, so slow cells are down-weighted by their own chance
          of being dropped (that is the second bias channel; gated by G3a).

ESTIMATOR Pooled bucket probabilities fed to `37.fit` UNMODIFIED, then S exactly as `63` forms it:
              S = median_z [ (mu_hat_z(t) - mu_hat_z(10)) / (t-10) ] / [ mu_hat_z(10) / 10 ],  null 1.
          lam_z is CALIBRATED per tape so the day-10 forward output equals the REAL mu_hat_z(Initial),
          i.e. "given day 10 looks like what we see, what would day 45 look like with no deceleration".
          Phi = (1 - S_het) / (1 - S_obs) = share of the observed slowdown that mixing can manufacture.

RESTRICTION (disclosed, gated by G4)  Only states O/P/C/F are modelled; J (junk), R (read-through) and
          X (out-of-alphabet) entries are dropped from BOTH the real counts and the forward model, so
          real and counterfactual are treated identically.  For a fixed capacity m the remaining
          buckets partition {X >= 1}, so this is conditioning on a (assumed) mu-independent event.
          G4 measures what the restriction does to the observed S2/S3.

GATES / ABANDON (pre-set)
  G0   CV = 0 in both arms -> S_het = 1.000 +/- 0.002 (the log-grid resolution).  Else STOP.
  G1   calibration round-trip reproduces the real mu_hat_z(Initial) to <= 1e-6 relative, all 166 tapes.
  G2   CV = 0 and g degenerate at m = 6 -> our forward bucket probabilities equal `37.logprob_table`'s
       implied probabilities to <= 1e-12.  (Capacity machinery reduces exactly to the known case.)
  G2b  our fit_tab() reproduces T.fit() bit-for-bit on the real restricted counts.
  G3   no capacity wall AND no truncation -> S_het = 1.000 +/- 0.002 at EVERY CV (Poisson MLE = sample
       mean; mixing cannot move a mean).  This proves the harness does not invent the effect.
  G3a  no capacity wall, truncation ON -> S_het != 1 (confirms the truncation channel is wired in).
  G4   restricting to O/P/C/F moves the observed S2/S3 by <= 0.02 absolute -> restriction immaterial.
       Larger: recorded and disclosed, comparisons made against the RESTRICTED observed value.
  A1   lognormal vs gamma at matched CV give CV* differing by > 30% relative -> a single CV is not a
       sufficient summary -> ABANDON the threshold framing, report curves only.
  A2   S_het non-monotone in CV over [0, 1] -> "threshold" ill-defined, no CV*.

Writes results/mixture_bias.json (aggregates only, committable).  Nothing per-cell, nothing gitignored.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 16G \
      --time 02:00:00 analyses/2026-11_q0-rate/src/75_mixture_bias.py
"""
import importlib.util
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
ENG = os.path.join(HERE, "..", "..", "2026-10_likelihood-engine")
_spec = importlib.util.spec_from_file_location("t37", os.path.join(ENG, "src", "37_tape_clock.py"))
T = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(T)

ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
MICE = ["Mouse1", "Mouse2", "Mouse3"]
DAYS = {"Initial": 10, "Subclone": 24, "Mice": 45}
USE = ["TargetBC", "CellID", "clone", "dbl", "p_state", "r_src", "r_state", "r_d", "r_m"]
KEEP = ["O", "P", "C", "F"]                                  # the restriction (G4)
NQ = 4001                                                    # quadrature nodes in log r
CVG = np.round(np.concatenate([[0.0, 0.129, 0.198], np.arange(0.05, 1.0001, 0.05)]), 4)
CVG = np.unique(CVG)
CV10 = [0.0, 0.129, 0.198, 0.500]                            # 0 = the true null (G0); then measured core / all-cells / stress
FAM = ["lognormal", "gamma"]
NQ_NW = 801                                                  # quadrature nodes for the no-wall diagnostics
KX_CAP = 160                                                 # ceiling on extended exact buckets
GRIDX = np.exp(np.arange(np.log(0.02), np.log(80.0) + 1e-9, 0.002))


# ---------------------------------------------------------------------------------- generic fitter
def fit_tab(counts, L, grid, step=0.002):
    """`37.fit` with an arbitrary (table, grid).  Gated against T.fit itself (G2b)."""
    ll = counts @ L.T
    assert np.isfinite(ll).all(), "non-finite log-likelihood -- check the table floor"
    g = np.argmax(ll, axis=-1)
    gi = np.clip(g, 1, grid.size - 2)
    a, b, c = (np.take_along_axis(ll, (gi + o)[..., None], -1)[..., 0] for o in (-1, 0, 1))
    den = a - 2 * b + c
    off = np.where(den < 0, 0.5 * (a - c) / np.where(den < 0, den, -1.0), 0.0)
    return np.exp(np.log(grid[gi]) + np.clip(off, -1, 1) * step), g >= grid.size - 1


def tab_wall_notrunc(grid):
    """12 buckets: `37`'s 11, plus bucket 11 = {X = 0}.  NOT zero-truncated."""
    mu = grid[:, None]
    L = np.empty((grid.size, 12))
    L[:, :5] = stats.poisson.logpmf(np.arange(1, 6)[None, :], mu)
    L[:, 5] = stats.poisson.logsf(5, grid)
    L[:, 6:11] = stats.poisson.logsf(np.arange(0, 5)[None, :], mu)
    L[:, 11] = -grid
    return np.maximum(L, -1e8)


def tab_nowall(grid, trunc, kx):
    """Exact depths 1..kx, lump >= kx+1, plus bucket kx+1 = {X = 0} when trunc is False."""
    mu = grid[:, None]
    n = kx + 1 + (0 if trunc else 1)
    L = np.empty((grid.size, n))
    L[:, :kx] = stats.poisson.logpmf(np.arange(1, kx + 1)[None, :], mu)
    L[:, kx] = stats.poisson.logsf(kx, grid)
    if trunc:
        L -= np.log(-np.expm1(-grid))[:, None]
    else:
        L[:, kx + 1] = -grid
    return np.maximum(L, -1e8)                               # kill -inf: 0 * -inf would be nan


# ---------------------------------------------------------------------------------- forward model
def rate_nodes(cv, family, n=None):
    """Nodes/weights for r with E[r] = 1 exactly.  Uniform in log r so the tails integrate properly."""
    n = NQ if n is None else n
    if cv <= 0:
        return np.array([1.0]), np.array([1.0])
    if family == "lognormal":
        V = np.log1p(cv ** 2)
        s = np.sqrt(V)
        y = np.linspace(-8 * s - V / 2, 8 * s - V / 2, n)
        w = stats.norm.pdf(y, loc=-V / 2, scale=s)
    else:
        k = 1.0 / cv ** 2
        lo, hi = stats.gamma.ppf([1e-12, 1 - 1e-12], k, scale=1.0 / k)
        y = np.linspace(np.log(max(lo, 1e-12)), np.log(hi), n)
        w = stats.gamma.pdf(np.exp(y), k, scale=1.0 / k) * np.exp(y)       # dr = r dy
    w = w / w.sum()
    r = np.exp(y)
    r = r / (r * w).sum()                                                   # E[r] = 1 exactly
    return r, w


def probs_wall(mu, g):
    """mu (..., nR) -> (..., nR, 12).  g[m] = P(capacity = m), m = 1..6.  Bucket 11 = {X = 0}."""
    pm = stats.poisson.pmf(np.arange(0, 7), mu[..., None])
    cum = np.cumsum(pm, axis=-1)
    out = np.zeros(mu.shape + (12,))
    for m in range(1, 7):
        if g[m] <= 0:
            continue
        for k in range(1, m):
            out[..., k - 1] += g[m] * pm[..., k]
        out[..., 5 if m == 6 else 5 + m] += g[m] * (1.0 - cum[..., m - 1])
        out[..., 11] += g[m] * pm[..., 0]
    return out


def probs_nowall(mu, kx):
    """mu (..., nR) -> (..., nR, kx+2): exact 1..kx, lump, then {X = 0}."""
    pm = stats.poisson.pmf(np.arange(0, kx + 1), mu[..., None])
    out = np.empty(mu.shape + (kx + 2,))
    out[..., :kx] = pm[..., 1:]
    out[..., kx] = np.maximum(1.0 - pm.sum(-1), 0.0)
    out[..., kx + 1] = pm[..., 0]
    return out


def kx_for(lam, t, r, w):
    """Smallest extended-bucket ceiling that keeps the lump negligible over the weighted nodes."""
    rmax = float(r[w > 1e-11].max()) if np.any(w > 1e-11) else float(r.max())
    mx = float(lam.max()) * t * rmax
    return int(min(KX_CAP, max(12, np.ceil(mx + 10.0 * np.sqrt(mx) + 20))))


def forward(lam, t, r, w, g, wall=True, trunc=True, kx=None):
    """Pooled bucket probabilities per tape, marginalised over r.  lam (ntape,)."""
    mu = lam[:, None] * t * r[None, :]
    P = probs_wall(mu, g) if wall else probs_nowall(mu, kx)
    P = np.einsum("zrj,r->zj", P, w)
    if trunc:
        P = P[:, :-1]                                        # drop {X = 0}: the entry is invisible
    return P


def fitfwd(lam, t, r, w, g, wall=True, trunc=True, kx=None, lump=None):
    P = forward(lam, t, r, w, g, wall, trunc, kx)
    if wall and trunc:
        return T.fit(P)                                      # `37.fit`, verbatim -- the headline path
    if wall:
        return fit_tab(P, TAB["wall_notrunc"], GRIDX)
    if lump is not None:                                     # share of mass in the ">= kx+1" lump
        lump.append(float((P[:, kx] / P.sum(1)).max()))
    return fit_tab(P, tab_nowall(GRIDX, trunc, kx), GRIDX)


def calibrate(mu_target, t, r, w, g, wall=True, trunc=True, nit=50, kx=None):
    """Per tape, solve forward-day-10-output == the real mu_hat_z(Initial).  Monotone -> bisection."""
    lo = mu_target / t * 0.05
    hi = mu_target / t * 20.0
    for _ in range(nit):
        mid = 0.5 * (lo + hi)
        big = fitfwd(mid, t, r, w, g, wall, trunc, kx)[0] > mu_target
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------------- data
def restricted(t, tapes):
    """counts[166,11] over O/P/C/F by `63`'s F1 rule, capacity histogram g[0..6], consistency check."""
    st = t["r_state"].to_numpy(dtype=object)
    d = t["r_d"].to_numpy().astype(int)
    m = np.clip(t["r_m"].to_numpy().astype(int), 0, 6)
    zi = pd.Index(tapes).get_indexer(t["TargetBC"].to_numpy(dtype=object))
    assert (zi >= 0).all()
    idx = np.full(len(t), -1)
    o = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 5)
    idx[o] = d[o] - 1
    idx[st == "F"] = 5
    c = (st == "C") & (d >= 1) & (d <= 5)
    idx[c] = 5 + d[c]
    keep = idx >= 0
    C = np.zeros((len(tapes), 11))
    np.add.at(C, (zi[keep], idx[keep]), 1.0)
    cap = np.where(st == "F", 6, m)                          # O/P: array length; C: = d; F: 6
    g = np.bincount(np.clip(cap[keep], 0, 6), minlength=7).astype(float)
    ok = {"C_m_eq_d": float((m[c] == d[c]).mean()) if c.sum() else None,
          "F_m_ge_6": float((t["r_m"].to_numpy().astype(int)[st == "F"] >= 6).mean()) if (st == "F").sum() else None,
          "kept_frac": float(keep.mean())}
    return C, g, int(keep.sum()), ok


def full_counts(t, tapes):
    """`63.categories`'s F1 rule including J/R/X -- for the G4 comparison only."""
    st = t["r_state"].to_numpy(dtype=object)
    d = t["r_d"].to_numpy().astype(int)
    idx = np.full(len(t), -1)
    o = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 5)
    idx[o] = d[o] - 1
    idx[st == "F"] = 5
    c = (st == "C") & (d >= 1) & (d <= 5)
    idx[c] = 5 + d[c]
    x = (st == "X") & (d >= 1)
    idx[x] = np.where(d[x] >= 6, 5, d[x] - 1)
    k = np.full(len(t), -1)
    j = st == "J"
    k[j] = d[j] + 1
    rr = st == "R"
    k[rr] = d[rr]
    ce = k >= 2
    idx[ce] = np.where(k[ce] >= 6, 5, 5 + k[ce])
    keep = idx >= 0
    zi = pd.Index(tapes).get_indexer(t["TargetBC"].to_numpy(dtype=object))
    C = np.zeros((len(tapes), 11))
    np.add.at(C, (zi[keep], idx[keep]), 1.0)
    return C


def S_of(mu10, mu_late, day):
    return float(np.median((mu_late / mu10 - 1.0) * 10.0 / (day - 10.0)))


TAB = {}


def main():
    TAB["wall_notrunc"] = tab_wall_notrunc(GRIDX)
    out = {"note": "S_het = the S that `63`'s estimator returns on data with NO deceleration and a rate "
                   "spread CV. Null 1.000 = mixing manufactures nothing. Phi = (1-S_het)/(1-S_obs) = share "
                   "of the observed slowdown mixing can manufacture (0 none, 1 all). Deterministic quadrature.",
           "gates": {}}

    # ---- data
    D = {}
    for a in ARMS:
        t = pd.read_csv(os.path.join(RES, f"refined_{a}.tsv.gz"), sep="\t", usecols=USE, keep_default_na=False)
        D[a] = t[(~t["dbl"]) & t["r_src"].isin(["k6", "nounit", "junk"])].reset_index(drop=True)
    tapes = sorted(set().union(*[set(pd.read_csv(os.path.join(RES, f"refined_{a}.tsv.gz"), sep="\t",
                                                 usecols=["TargetBC"])["TargetBC"]) for a in ARMS]))
    assert len(tapes) == 166, len(tapes)

    Cres, G, Cful, nent, CAPOK = {}, {}, {}, {}, {}
    for a in ARMS:
        Cres[a], G[a], nent[a], CAPOK[a] = restricted(D[a], tapes)
        Cful[a] = full_counts(D[a], tapes)
    for k, src in (("Cres", Cres), ("Cful", Cful)):
        src["Mice"] = sum(src[mm] for mm in MICE)
    G["Mice"] = sum(G[mm] for mm in MICE)
    nent["Mice"] = sum(nent[mm] for mm in MICE)
    gn = {a: (G[a][1:] / G[a][1:].sum()) for a in ("Initial", "Subclone", "Mice")}     # m = 1..6
    gv = {a: np.concatenate([[0.0], gn[a]]) for a in gn}                               # index by m
    out["capacity_dist_m1to6"] = {a: [round(float(x), 5) for x in gn[a]] for a in gn}
    out["mean_capacity_sites"] = {a: float((np.arange(1, 7) * gn[a]).sum()) for a in gn}
    out["entries_used"] = {a: int(nent[a]) for a in ("Initial", "Subclone", "Mice")}
    out["capacity_m0_dropped_frac"] = {a: float(G[a][0] / G[a].sum()) for a in gn}
    out["gates"]["G5_capacity_consistency"] = CAPOK
    out["restriction_kept_frac"] = {a: CAPOK[a]["kept_frac"] for a in ARMS}

    # ---- G2b: our fitter == T.fit on the real restricted counts
    mu_r = {a: T.fit(Cres[a])[0] for a in ("Initial", "Subclone", "Mice")}
    mu_f = {a: T.fit(Cful[a])[0] for a in ("Initial", "Subclone", "Mice")}
    chk = fit_tab(Cres["Initial"], T.L, T.GRID)[0]
    out["gates"]["G2b_fit_tab_vs_Tfit_max_abs"] = float(np.max(np.abs(chk - mu_r["Initial"])))

    # ---- G4: what the O/P/C/F restriction does to the observed S
    Sobs = {"S2_restricted": S_of(mu_r["Initial"], mu_r["Subclone"], 24),
            "S3_restricted": S_of(mu_r["Initial"], mu_r["Mice"], 45),
            "S2_full": S_of(mu_f["Initial"], mu_f["Subclone"], 24),
            "S3_full": S_of(mu_f["Initial"], mu_f["Mice"], 45)}
    Sobs["S2_shift"] = Sobs["S2_restricted"] - Sobs["S2_full"]
    Sobs["S3_shift"] = Sobs["S3_restricted"] - Sobs["S3_full"]
    out["observed"] = Sobs
    out["gates"]["G4_restriction_shift_le_0.02"] = bool(max(abs(Sobs["S2_shift"]), abs(Sobs["S3_shift"])) <= 0.02)
    out["median_mu_restricted"] = {a: float(np.median(mu_r[a])) for a in mu_r}
    print(f"[G2b] fit_tab vs T.fit max |dev| = {out['gates']['G2b_fit_tab_vs_Tfit_max_abs']:.2e}", flush=True)
    print(f"[G4 ] observed restricted S2 {Sobs['S2_restricted']:.3f} (full {Sobs['S2_full']:.3f}, shift "
          f"{Sobs['S2_shift']:+.3f}) | S3 {Sobs['S3_restricted']:.3f} (full {Sobs['S3_full']:.3f}, shift "
          f"{Sobs['S3_shift']:+.3f}) -> {'PASS' if out['gates']['G4_restriction_shift_le_0.02'] else 'DISCLOSE'}",
          flush=True)

    # ---- G2: CV = 0, capacity degenerate at each m -> `37`'s own probabilities, bucket by bucket.
    # `37`'s 11 columns are alternative DESCRIPTIONS, not a partition: for capacity m only the exact
    # buckets 1..m-1 and the single censored bucket for m can be populated, and those must match.
    r0, w0 = rate_nodes(0.0, "lognormal")
    pidx = np.array([500, 1500, 2500, 3400])
    lam_probe = T.GRID[pidx] / 10.0
    Pref = np.exp(T.L[pidx])
    g2dev, g2zero = 0.0, 0.0
    for m in range(1, 7):
        gm = np.zeros(7); gm[m] = 1.0
        Pp = forward(lam_probe, 10.0, r0, w0, gm, wall=True, trunc=True)
        Pp = Pp / Pp.sum(1, keepdims=True)                   # condition on X >= 1
        live = list(range(0, m - 1)) + [5 if m == 6 else 5 + m]
        dead = [j for j in range(11) if j not in live]
        g2dev = max(g2dev, float(np.max(np.abs(Pp[:, live] - Pref[:, live]))))
        g2zero = max(g2zero, float(np.max(np.abs(Pp[:, dead]))))
    out["gates"]["G2_capacity_reduces_to_37_max_abs"] = g2dev
    out["gates"]["G2_unreachable_buckets_max"] = g2zero
    out["gates"]["G2_pass"] = bool(g2dev <= 1e-12 and g2zero <= 1e-12)
    print(f"[G2 ] forward vs 37.logprob_table, all 6 capacities: live max |dev| = {g2dev:.2e}, "
          f"unreachable max = {g2zero:.2e} -> {'PASS' if out['gates']['G2_pass'] else 'FAIL'}", flush=True)

    # ---- the sweep
    mu10 = mu_r["Initial"]
    res = {}
    for fam in FAM:
        for cv10 in CV10:
            r10, w10 = rate_nodes(cv10, fam)
            lam = calibrate(mu10, 10.0, r10, w10, gv["Initial"])
            back = fitfwd(lam, 10.0, r10, w10, gv["Initial"])[0]
            g1 = float(np.max(np.abs(back / mu10 - 1.0)))
            key = f"{fam}|cv10={cv10}"
            res[key] = {"G1_calib_max_rel": g1, "lam_median_per_day": float(np.median(lam)),
                        "true_mu45_median": float(np.median(lam * 45)), "curve": []}
            print(f"[cal] {key:28s} G1 {g1:.2e}  lam med {np.median(lam):.4f}/day  true mu(45) med "
                  f"{np.median(lam * 45):.2f}", flush=True)
            for cv in CVG:
                rl, wl = rate_nodes(cv, fam)
                m45, c45 = fitfwd(lam, 45.0, rl, wl, gv["Mice"])
                m24, c24 = fitfwd(lam, 24.0, rl, wl, gv["Subclone"])
                res[key]["curve"].append({
                    "cv": float(cv),
                    "cv_realised": float(np.sqrt(max((rl ** 2 * wl).sum() - 1.0, 0.0))),
                    "S3_het": S_of(mu10, m45, 45), "S2_het": S_of(mu10, m24, 24),
                    "mu45_fit_median": float(np.median(m45)), "grid_top45": int(c45.sum()),
                    "mu24_fit_median": float(np.median(m24)), "grid_top24": int(c24.sum())})
            c = res[key]["curve"]
            print(f"      S3_het: " + "  ".join(f"{d['cv']:.2f}->{d['S3_het']:.3f}" for d in c
                                                if d["cv"] in (0.0, 0.129, 0.3, 0.5, 0.7, 1.0)), flush=True)
    out["sweep"] = res

    # ---- G0 / A2 / threshold CV*
    s0 = [res[k]["curve"][0] for k in res if k.endswith("cv10=0.0")]      # BOTH CVs zero = the null
    assert s0 and all(d["cv"] == 0.0 for d in s0)
    out["gates"]["G0_S_at_cv0_both"] = {"S3": [round(d["S3_het"], 6) for d in s0],
                                        "S2": [round(d["S2_het"], 6) for d in s0]}
    out["gates"]["G0_pass"] = bool(max(abs(d["S3_het"] - 1.0) for d in s0) <= 0.002 and
                                   max(abs(d["S2_het"] - 1.0) for d in s0) <= 0.002)
    # day-10 spread acting ALONE (cv_late = 0): the pre-registered expectation is that it barely moves S3
    out["gates"]["day10_spread_alone_S3"] = {k: round(res[k]["curve"][0]["S3_het"], 6)
                                             for k in res if k.startswith("lognormal")}
    thr = {}
    for key, v in res.items():
        cv = np.array([d["cv"] for d in v["curve"]])
        s3 = np.array([d["S3_het"] for d in v["curve"]])
        o = np.argsort(cv); cv, s3 = cv[o], s3[o]
        mono = bool(np.all(np.diff(s3) <= 1e-9))
        tgt = Sobs["S3_restricted"]
        star = float(np.interp(-tgt, -s3, cv)) if (s3.min() <= tgt <= s3.max()) else None
        phi = {}
        for c in (0.129, 0.198, 0.500):
            sh = float(np.interp(c, cv, s3))
            phi[str(c)] = {"S3_het": sh, "Phi": (1.0 - sh) / (1.0 - tgt)}
        thr[key] = {"monotone": mono, "CV_star": star, "at_measured": phi}
    out["threshold"] = thr
    out["gates"]["A2_monotone_all"] = bool(all(v["monotone"] for v in thr.values()))
    ln, gm = thr["lognormal|cv10=0.129"]["CV_star"], thr["gamma|cv10=0.129"]["CV_star"]
    out["gates"]["A1_family_rel_diff"] = (abs(ln - gm) / ln) if (ln and gm) else None

    # ---- B-3 channel decomposition.  Uses only the capacity-wall tables, so it is exact at every CV:
    #   full          = both channels          -> 1 - S_full
    #   wall, untrunc = censoring channel only -> 1 - S_wall
    #   truncation channel                     = (1 - S_full) - (1 - S_wall)
    dec = {}
    r10, w10 = rate_nodes(0.129, "lognormal")
    lam_t = calibrate(mu10, 10.0, r10, w10, gv["Initial"], True, True)
    lam_u = calibrate(mu10, 10.0, r10, w10, gv["Initial"], True, False)
    for cv in [0.129, 0.198] + ([round(ln, 3)] if ln else []):
        rl, wl = rate_nodes(cv, "lognormal")
        sf = S_of(mu10, fitfwd(lam_t, 45.0, rl, wl, gv["Mice"], True, True)[0], 45)
        sw = S_of(mu10, fitfwd(lam_u, 45.0, rl, wl, gv["Mice"], True, False)[0], 45)
        dec[str(cv)] = {"S3_both_channels": sf, "S3_censoring_only": sw,
                        "slowdown_total": 1 - sf, "slowdown_censoring": 1 - sw,
                        "slowdown_truncation": (1 - sf) - (1 - sw),
                        "censoring_share": (1 - sw) / (1 - sf) if abs(1 - sf) > 1e-9 else None}
        print(f"[B-3] cv {cv}: S3 both {sf:.4f} | censoring-only {sw:.4f} | censoring share of the "
              f"manufactured slowdown {dec[str(cv)]['censoring_share']}", flush=True)
    out["decomposition"] = dec

    # ---- G3 / G3a: the harness proof.  No capacity wall + no truncation => Poisson MLE is the sample
    # mean, and mixing cannot move a mean, so S3 must be 1 at EVERY CV.  Run where the extended bucket
    # ceiling keeps the lump negligible; the lump mass is reported so an unreliable row is never quoted.
    g3, g3a = {}, {}
    for cv in (0.0, 0.129, 0.2, 0.3):
        rl, wl = rate_nodes(cv, "lognormal", NQ_NW)
        rr, ww = rate_nodes(0.129, "lognormal", NQ_NW)
        for trunc, store in ((False, g3), (True, g3a)):
            kx = kx_for(mu10 / 10.0 * 1.6, 45.0, rl, wl)
            lamv = calibrate(mu10, 10.0, rr, ww, gv["Initial"], False, trunc, kx=kx_for(mu10 / 10.0 * 1.6, 10.0, rr, ww))
            lump = []
            m45 = fitfwd(lamv, 45.0, rl, wl, gv["Mice"], False, trunc, kx=kx, lump=lump)[0]
            store[str(cv)] = {"S3": S_of(mu10, m45, 45), "kx": kx, "lump_mass_max": lump[0] if lump else None}
    out["gates"]["G3_nowall_notrunc"] = g3
    out["gates"]["G3a_nowall_trunc"] = g3a
    ok3 = [v for v in g3.values() if (v["lump_mass_max"] or 0) <= 1e-6]
    out["gates"]["G3_pass"] = bool(ok3 and max(abs(v["S3"] - 1.0) for v in ok3) <= 0.002)
    out["gates"]["G3a_truncation_channel_wired"] = bool(
        max(abs(g3a[k]["S3"] - 1.0) for k in g3a if float(k) > 0) > 0.002)
    for cv in g3:
        print(f"[G3 ] cv {cv}: no-wall/no-trunc S3 = {g3[cv]['S3']:.6f} (kx {g3[cv]['kx']}, lump "
              f"{g3[cv]['lump_mass_max']:.1e}) | no-wall/trunc S3 = {g3a[cv]['S3']:.6f}", flush=True)

    json.dump(out, open(os.path.join(RES, "mixture_bias.json"), "w"), indent=1)
    print("\n=== SUMMARY ===")
    print(f" observed (restricted)  S2 {Sobs['S2_restricted']:.3f}   S3 {Sobs['S3_restricted']:.3f}")
    for k in ("G0_pass", "G2_pass", "G3_pass", "G3a_truncation_channel_wired", "A2_monotone_all",
              "G4_restriction_shift_le_0.02"):
        print(f" {k:34s} {out['gates'][k]}")
    print(f" A1 family rel diff in CV*          {out['gates']['A1_family_rel_diff']}")
    for key in [k for k in thr if k.endswith(("cv10=0.129", "cv10=0.5"))]:
        v = thr[key]
        print(f" {key:24s} CV* {v['CV_star']}  | at CV=0.129  S3_het "
              f"{v['at_measured']['0.129']['S3_het']:.4f}  Phi {v['at_measured']['0.129']['Phi']:.4f}")
    print(" wrote results/mixture_bias.json")


if __name__ == "__main__":
    main()
