#!/usr/bin/env python3
r"""
Q0 Step D1 PART A (approved by Justin 2026-12-05; notes/q0_draft.md "PROPOSAL (2026-12-05): Step D1 Part A").

QUESTION  Within each arm, how much do individual cells differ in editing speed?  One number per arm,
          CV(r_c), null 0.  No tree, no relatedness, no generator, no time axis.

MODEL     mu_cz = r_c * muhat_z(a).   muhat_z(a) = tape z's expected WRITE ATTEMPTS in arm a, read from
          `63`'s rung R4 (refined table + own capacity F1) -- NOT refitted here.   r_c = one multiplier per
          cell.  varrho_c = log r_c.  Entry scoring is `63.categories`'s bucket rule, copied verbatim into
          `buckets()` and gated against it (G0b).

ESTIMATOR Split each cell's captured tapes at random into halves A and B (no shared molecules).  Fit
          varrho_c on each half by ML.  Then
                V_log = Cov_c(varrho^A, varrho^B)  =  Var(varrho)          [null 0]
          because the two halves' errors are independent BY CONSTRUCTION -- no noise model is used (which
          matters: `37` measured the depth distribution to be UNDER-dispersed vs Poisson).
          CV = sqrt(exp(V_log) - 1).   Equivalently Var((A+B)/2) - Var((A-B)/2) = V_log (the figure).
          PRIMARY = within-clone (clone = ClonalBC, independent of edit data), which removes the shared
          founder prefix Lambda_pre; centring within clone is unbiased here (the halves' clone means are
          independent) but shrinks by (1 - 1/n_C), corrected exactly per clone.
          CIs: clone-level cluster bootstrap, equal-clone resampling.

GATES / ABANDON (pre-set)
  G0   our extended log grid reproduces `63`'s published per-tape muhat_z exactly (rel <= 1e-9).
  G0b  our per-entry bucket rule reproduces `63.categories`'s per-tape bucket totals exactly.
  G1   cell-label permutation WITHIN TAPE, WITHIN ARM (preserves every cell's tape set and every tape's
       bucket distribution, destroys only cell-level coupling) must return V_log = 0 within its CI.
       Otherwise STOP.
  A1   V_log < 0 beyond its CI in any arm  -> STOP (do not clip at zero).
  A2   > 10% of half-fits at the varrho-grid boundary -> report with and without; differ > 30% -> STOP.
  A3   fast-vs-slow split differs from random by > 30% relative -> multiplicative form wrong -> STOP.
  A4   CV across coverage deciles spreads > 30% relative -> CV is an UPPER BOUND; Part B not proposed on it.

Writes results/percell_spread.json (aggregates, committable) and results/percell_rhat.tsv.gz (GITIGNORED:
per-cell, carries clone barcodes).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G \
      analyses/2026-11_q0-rate/src/73_percell_rate.py --arms Mouse3
"""
import argparse
import importlib.util
import json
import os

import numpy as np
import pandas as pd
from scipy import sparse, stats

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("t63", os.path.join(HERE, "63_capacity_refit.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
T = S.T                                                     # `37_tape_clock.py`

ALL_ARMS = ["Mouse3", "Mouse1", "Mouse2", "Subclone", "Initial"]
WHO, MODEL, RUNG = "r", "F1", "R4"                          # refined columns, own capacity, `63`'s headline rung
GSTEP = 0.002                                               # `37`'s log-grid step
STRIDE = 4                                                  # varrho grid step = 0.008 (0.8% in r)
RHO_MAX = 4.0                                               # r in [e^-4, e^4] = [0.018, 54.6]
NSPLIT, NBOOT, SEED = 50, 500, 5122073
NDEC = 10

# ------------------------------------------------------------------ extended log grid (contains `37`'s exactly)
LO, HI = -2200, 6000                                        # 0.02*e^-4.4 = 2.4e-4 ..  0.02*e^12 = 3255
GRID2 = np.exp(np.log(0.02) + GSTEP * np.arange(LO, HI))
OFF37 = -LO                                                 # GRID2[OFF37 + i] == T.GRID[i]


def logprob_table(grid):
    """L[g, 11]: log-prob of each of `37`'s 11 buckets at mu = grid[g], zero-truncated.  Formulas verbatim
    from 37.logprob_table; only the grid range is wider (per-cell fits need mu far outside [0.02, 20])."""
    mu = grid[:, None]
    lt = np.log(-np.expm1(-grid))
    L = np.empty((grid.size, 11))
    L[:, :5] = stats.poisson.logpmf(np.arange(1, 6)[None, :], mu)
    L[:, 5] = stats.poisson.logsf(5, grid)
    L[:, 6:] = stats.poisson.logsf(np.arange(0, 5)[None, :], mu)
    return L - lt[:, None]


L2 = logprob_table(GRID2)


def refine(ll, step):
    """argmax with `37`'s parabolic refinement, on an arbitrary uniform log step.  Returns (xhat, at_edge)."""
    g = np.argmax(ll, axis=-1)
    gi = np.clip(g, 1, ll.shape[-1] - 2)
    a, b, c = (np.take_along_axis(ll, (gi + o)[..., None], -1)[..., 0] for o in (-1, 0, 1))
    den = a - 2 * b + c
    off = np.where(den < 0, 0.5 * (a - c) / np.where(den < 0, den, -1.0), 0.0)
    return gi + np.clip(off, -1, 1), (g == 0) | (g == ll.shape[-1] - 1)


def buckets(t, who, model):
    """Per-entry bucket index 0..10, or -1 to drop.  COPIED VERBATIM from 63.categories (gated: G0b)."""
    st = t[f"{who}_state"].to_numpy(dtype=object)
    d = t[f"{who}_d"].to_numpy().astype(int)
    idx = np.full(len(t), -1)
    o = np.isin(st, ["O", "P"]) & (d >= 1) & (d <= 5)
    idx[o] = d[o] - 1
    idx[st == "F"] = 5
    c = (st == "C") & (d >= 1) & (d <= 5)
    idx[c] = (d[c] - 1) if model == "F0" else (5 + d[c])
    x = (st == "X") & (d >= 1)
    idx[x] = np.where(d[x] >= 6, 5, d[x] - 1)
    k = np.full(len(t), -1)
    j = st == "J"
    k[j] = d[j] + 1
    r = st == "R"
    k[r] = d[r]
    ce = (k >= 2)
    idx[ce] = np.where(k[ce] >= 6, 5, 5 + k[ce])
    return idx


# ------------------------------------------------------------------ per-cell fitting
def cell_loglik(cell, tz, bk, ncell, Mflat, noff, chunk=4000):
    """ll[cell, h] = sum over that cell's entries of L2[g_z + offs[h], bucket].  Sparse counts x dense table."""
    out = np.empty((ncell, noff))
    col = tz * 11 + bk
    N = sparse.csr_matrix((np.ones(len(cell)), (cell, col)), shape=(ncell, Mflat.shape[0]))
    for s in range(0, ncell, chunk):
        out[s:s + chunk] = N[s:s + chunk] @ Mflat
    return out, np.asarray(N.sum(1)).ravel()


def fit_half(cell, tz, bk, ncell, Mflat, offs):
    ll, n = cell_loglik(cell, tz, bk, ncell, Mflat, offs.size)
    pos, edge = refine(ll, STRIDE * GSTEP)
    rho = (pos - (offs.size - 1) / 2.0) * STRIDE * GSTEP
    # observed information for varrho from the curvature at the peak (used only for the Fisher cross-check)
    gi = np.clip(np.argmax(ll, -1), 1, offs.size - 2)
    a, b, c = (np.take_along_axis(ll, (gi + o)[:, None], -1)[:, 0] for o in (-1, 0, 1))
    info = -(a - 2 * b + c) / (STRIDE * GSTEP) ** 2
    return rho, edge, n, info


def clone_sums(rA, rB, clone_idx, nclone, ok):
    """Per-clone sums for BOTH estimators, so the clone bootstrap is exact and cheap."""
    w = ok.astype(float)
    cnt = np.bincount(clone_idx, weights=w, minlength=nclone)
    sA = np.bincount(clone_idx, weights=rA * w, minlength=nclone)
    sB = np.bincount(clone_idx, weights=rB * w, minlength=nclone)
    sAB = np.bincount(clone_idx, weights=rA * rB * w, minlength=nclone)
    with np.errstate(invalid="ignore", divide="ignore"):
        mA, mB = np.nan_to_num(sA / cnt), np.nan_to_num(sB / cnt)
    # within-clone: sum_c (rA - mA_C)(rB - mB_C);  denominator sum_c (1 - 1/n_C) = cnt - 1
    return dict(cnt=cnt, sA=sA, sB=sB, sAB=sAB,
                num_w=sAB - cnt * mA * mB, den_w=np.where(cnt >= 2, cnt - 1.0, 0.0))


def V_from(sums, keys=None):
    """(V_within, V_all) from per-clone sums; keys = clone indices (with repeats) for a bootstrap draw."""
    sl = (lambda a: a[keys]) if keys is not None else (lambda a: a)
    cnt, sA, sB, sAB = sl(sums["cnt"]), sl(sums["sA"]), sl(sums["sB"]), sl(sums["sAB"])
    nw, dw = sl(sums["num_w"]), sl(sums["den_w"])
    n = cnt.sum()
    V_all = (sAB.sum() - sA.sum() * sB.sum() / n) / n if n > 0 else np.nan
    V_w = nw.sum() / dw.sum() if dw.sum() > 0 else np.nan
    return V_w, V_all


def cv_of(v):
    return float(np.sqrt(np.expm1(v))) if v is not None and np.isfinite(v) and v > 0 else float("nan")


def split_half(ci, ncell, rng):
    """Balanced random split of each cell's entries: floor(n/2) to A, the rest to B."""
    n = len(ci)
    u = rng.random(n)
    order = np.lexsort((u, ci))
    counts = np.bincount(ci, minlength=ncell)
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    pos = np.arange(n) - np.repeat(starts, counts)
    half = np.zeros(n, bool)
    half[order] = pos < np.repeat(counts // 2, counts)
    return half


# ------------------------------------------------------------------ one arm
def run_arm(arm, mu_z, tapes, rng, permute=False):
    t = pd.read_csv(os.path.join(RES, f"refined_{arm}.tsv.gz"), sep="\t",
                    usecols=["CellID", "TargetBC", "clone", "dbl", f"{WHO}_state", f"{WHO}_d", f"{WHO}_m"])
    d = t["dbl"].to_numpy()
    dbl = (d == True) | (d == "True") | (d == 1)                       # noqa: E712 -- dtype varies by arm
    bk = buckets(t, WHO, MODEL)
    keep = (bk >= 0) & (~dbl)
    t, bk = t[keep].reset_index(drop=True), bk[keep]
    zi = pd.Index(tapes).get_indexer(t["TargetBC"].to_numpy(dtype=object))
    assert (zi >= 0).all()
    cells, ci = np.unique(t["CellID"].to_numpy(dtype=object), return_inverse=True)
    ncell = len(cells)
    lab = t["clone"].to_numpy(dtype=object)
    lab = np.where(lab == "__none__", "cell:" + t["CellID"].to_numpy(dtype=object), lab)
    cl_of_cell = pd.Series(lab).groupby(ci).first().to_numpy()
    clones, cl_idx = np.unique(cl_of_cell, return_inverse=True)
    nclone = len(clones)
    isopen = np.isin(t[f"{WHO}_state"].to_numpy(dtype=object), ["O", "P"])

    if permute:                                                        # G1: shuffle cell labels within tape
        ci = ci.copy()
        order = np.argsort(zi, kind="stable")
        bnd = np.searchsorted(zi[order], np.arange(len(tapes) + 1))
        for z in range(len(tapes)):
            blk = order[bnd[z]:bnd[z + 1]]
            if blk.size > 1:
                ci[blk] = ci[blk][rng.permutation(blk.size)]

    gz = np.rint((np.log(mu_z) - np.log(0.02)) / GSTEP).astype(int) + OFF37
    nh = int(RHO_MAX / (STRIDE * GSTEP))
    offs = STRIDE * np.arange(-nh, nh + 1)
    Mflat = L2[gz[:, None, None] + offs[None, None, :],
               np.arange(11)[None, :, None]].reshape(len(tapes) * 11, offs.size)

    rho_full, edge_full, n_full, info_full = fit_half(ci, zi, bk, ncell, Mflat, offs)

    ent = np.bincount(ci, minlength=ncell).astype(float)
    dec = np.clip(np.searchsorted(np.quantile(ent, np.linspace(0, 1, NDEC + 1)[1:-1]), ent), 0, NDEC - 1)
    KEYS = ("cnt", "sA", "sB", "sAB", "num_w", "den_w")
    acc = {k: np.zeros(nclone) for k in KEYS}
    accNE = {k: np.zeros(nclone) for k in KEYS}
    accD = [{k: np.zeros(nclone) for k in KEYS} for _ in range(NDEC)]
    nedge = nboth = 0
    for _ in range(NSPLIT):
        half = split_half(ci, ncell, rng)
        rA, eA, nA, _ = fit_half(ci[half], zi[half], bk[half], ncell, Mflat, offs)
        rB, eB, nB, _ = fit_half(ci[~half], zi[~half], bk[~half], ncell, Mflat, offs)
        ok = (nA >= 1) & (nB >= 1)
        nedge += int(((eA | eB) & ok).sum()); nboth += int(ok.sum())
        cs = clone_sums(rA, rB, cl_idx, nclone, ok)
        csNE = clone_sums(rA, rB, cl_idx, nclone, ok & ~(eA | eB))
        for k in KEYS:
            acc[k] += cs[k] / NSPLIT
            accNE[k] += csNE[k] / NSPLIT
        for dd in range(NDEC):
            cd = clone_sums(rA, rB, cl_idx, nclone, ok & (dec == dd))
            for k in KEYS:
                accD[dd][k] += cd[k] / NSPLIT
        lastA, lastB, lastok = rA, rB, ok

    V_w, V_all = V_from(acc)
    bi = rng.integers(0, nclone, size=(NBOOT, nclone))
    bs = np.array([V_from(acc, keys=bi[b]) for b in range(NBOOT)])

    # fast-vs-slow split (deterministic; tests the multiplicative form)
    fast = mu_z[zi] >= np.median(mu_z)
    rF, _, nF, _ = fit_half(ci[fast], zi[fast], bk[fast], ncell, Mflat, offs)
    rS, _, nS, _ = fit_half(ci[~fast], zi[~fast], bk[~fast], ncell, Mflat, offs)
    V_fs = V_from(clone_sums(rF, rS, cl_idx, nclone, (nF >= 1) & (nS >= 1)))

    # Fisher cross-check, all-cells scale.  DOES assume the model's Poisson noise; restricted to cells whose
    # full-data fit is interior and genuinely curved (a flat/edge likelihood gives 1/I -> inf and is useless).
    okf = (n_full >= 2) & (~edge_full) & (info_full > 1.0)
    V_fisher = (float(np.var(rho_full[okf]) - np.mean(1.0 / info_full[okf])) if okf.sum() >= 50 else float("nan"))

    # coverage diagnostic: WITHIN-CLONE covariance inside entry-count deciles (A4)
    cv_dec = [cv_of(V_from(accD[dd])[0]) if accD[dd]["den_w"].sum() >= 20 else float("nan") for dd in range(NDEC)]
    nopen = np.bincount(ci, weights=isopen.astype(float), minlength=ncell)
    V_ne = V_from(accNE)[0]

    return dict(
        arm=arm, cells=int(ncell), clones=int(nclone), entries=int(len(ci)),
        entries_per_cell_median=float(np.median(ent)), open_per_cell_median=float(np.median(nopen)),
        both_halves_frac=float(nboth / max(ncell * NSPLIT, 1)), edge_frac=float(nedge / max(nboth, 1)),
        V_within=float(V_w), V_all=float(V_all), CV_within=cv_of(V_w), CV_all=cv_of(V_all),
        CV_within_lo=cv_of(float(np.percentile(bs[:, 0], 2.5))),
        CV_within_hi=cv_of(float(np.percentile(bs[:, 0], 97.5))),
        V_within_lo=float(np.percentile(bs[:, 0], 2.5)), V_within_hi=float(np.percentile(bs[:, 0], 97.5)),
        V_all_lo=float(np.percentile(bs[:, 1], 2.5)), V_all_hi=float(np.percentile(bs[:, 1], 97.5)),
        V_fastslow_within=float(V_fs[0]), CV_fastslow_within=cv_of(V_fs[0]),
        V_within_noedge=float(V_ne), CV_within_noedge=cv_of(V_ne),
        edge_frac_full=float(edge_full.mean()), fisher_cells=int(okf.sum()),
        V_fisher_all=V_fisher, CV_fisher_all=cv_of(V_fisher),
        CV_by_decile=[float(x) for x in cv_dec], rho_full_median=float(np.median(rho_full[okf])),
    ), dict(cells=cells, clone=cl_of_cell, rho=rho_full, n=n_full, dec=dec, nopen=nopen, rA=lastA, rB=lastB, ok=lastok)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arms", nargs="*", default=ALL_ARMS)
    ap.add_argument("--no-perm", action="store_true")
    a = ap.parse_args()

    # ---- G0: our extended grid reproduces `63`'s published per-tape muhat exactly
    pt = pd.read_csv(os.path.join(RES, "capacity_refit_pertape.tsv.gz"), sep="\t")
    tapes = pt["TargetBC"].to_numpy(dtype=object)
    D = {WHO: {}}
    for arm in ALL_ARMS:
        D[WHO][arm] = pd.read_csv(os.path.join(RES, f"refined_{arm}.tsv.gz"), sep="\t",
                                  usecols=["CellID", "TargetBC", "clone", f"{WHO}_state", f"{WHO}_d", f"{WHO}_m"])
    g0 = {}
    for arm in ["Initial", "Subclone"]:
        C, _ = S.categories(D[WHO][arm], WHO, MODEL, tapes)
        tot = C.sum(0)
        ll = tot @ L2.T
        pos, _ = refine(ll, GSTEP)
        mu_ours = np.exp(np.log(0.02) + GSTEP * (pos - OFF37))
        mu_63 = pt[f"{RUNG}_mu_{arm}"].to_numpy()
        g0[arm] = float(np.max(np.abs(mu_ours / mu_63 - 1)))
    C, _ = S.categories(pd.concat([D[WHO][m] for m in ["Mouse1", "Mouse2", "Mouse3"]]), WHO, MODEL, tapes)
    ll = C.sum(0) @ L2.T
    pos, _ = refine(ll, GSTEP)
    g0["Mice"] = float(np.max(np.abs(np.exp(np.log(0.02) + GSTEP * (pos - OFF37)) /
                                     pt[f"{RUNG}_mu_Mice"].to_numpy() - 1)))
    print("G0 (grid reproduces 63's per-tape mu), max rel err:", g0, flush=True)

    # ---- G0b: our per-entry bucket rule reproduces 63.categories' per-tape totals exactly
    g0b = {}
    for arm in a.arms:
        C, _ = S.categories(D[WHO][arm], WHO, MODEL, tapes)
        bk = buckets(D[WHO][arm], WHO, MODEL)
        zi = pd.Index(tapes).get_indexer(D[WHO][arm]["TargetBC"].to_numpy(dtype=object))
        mine = np.zeros((len(tapes), 11), np.int64)
        k = bk >= 0
        np.add.at(mine, (zi[k], bk[k]), 1)
        g0b[arm] = int(np.abs(mine - C.sum(0)).max())
    print("G0b (bucket rule vs 63.categories), max |diff|:", g0b, flush=True)

    # ---- per-arm per-mouse tape baselines (one call to 63/37's own fit; no new model)
    mus = {}
    for arm in a.arms:
        C, _ = S.categories(D[WHO][arm], WHO, MODEL, tapes)
        mus[arm] = T.fit(C.sum(0))[0]

    out = {"gates": {"G0_max_rel": g0, "G0b_max_abs": g0b}, "arms": {}, "G1_perm": {},
           "config": dict(who=WHO, model=MODEL, rung=RUNG, nsplit=NSPLIT, nboot=NBOOT, seed=SEED,
                          stride=STRIDE, rho_max=RHO_MAX)}
    rows = []
    for arm in a.arms:
        rng = np.random.default_rng(SEED + abs(hash(arm)) % 10000)
        r, per = run_arm(arm, mus[arm], tapes, rng)
        out["arms"][arm] = r
        print(arm, json.dumps({k: v for k, v in r.items() if k != "arm"}, default=float), flush=True)
        rows.append(pd.DataFrame(dict(arm=arm, CellID=per["cells"], clone=per["clone"],
                                      rho=per["rho"], n=per["n"], nopen=per["nopen"], dec=per["dec"],
                                      rA=per["rA"], rB=per["rB"], ok=per["ok"])))
        if not a.no_perm:
            rngp = np.random.default_rng(SEED + 1 + abs(hash(arm)) % 10000)
            rp, _ = run_arm(arm, mus[arm], tapes, rngp, permute=True)
            out["G1_perm"][arm] = {k: rp[k] for k in ("V_within", "V_within_lo", "V_within_hi", "V_all")}
            print("  G1 perm:", json.dumps(out["G1_perm"][arm], default=float), flush=True)

    os.makedirs(RES, exist_ok=True)
    tag = "_".join(a.arms) if len(a.arms) < len(ALL_ARMS) else "all"
    with open(os.path.join(RES, f"percell_spread_{tag}.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)
    pd.concat(rows).to_csv(os.path.join(RES, f"percell_rhat_{tag}.tsv.gz"), sep="\t", index=False)
    print(f"wrote percell_spread_{tag}.json")


if __name__ == "__main__":
    main()
