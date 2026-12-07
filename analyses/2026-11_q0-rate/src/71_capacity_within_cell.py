#!/usr/bin/env python
"""
Q0 Step 1B": is the within-tape array-length variation GENOMIC or a per-read artefact?

The within-cell test.  In single-cell cDNA a cell x tape unit holds many transcripts from ONE
genomic locus, so genomic length is constant within the unit and any length disagreement among a
cell's own molecules is technical by construction.

  m        = min(monomer_num, 6), sites physically present on one molecule        [sites]
  U_iz     = owned UMIs in unit (cell i, tape z)                                  [molecules]
  A_k      = P(a random k-subset of a unit's molecules all report the same m), unit-weighted
  A_k^tech = sum_m g(m)^k   (molecules are independent draws; NO free parameters)
  A_k^gen  = 1              (one locus, one length)
  Theta_k  = (A_k^obs - A_k^tech) / (1 - A_k^tech)      0 = technical, 1 = genomic

Theta is an UPPER bound on the genomic share: any cell-level truncation factor raises agreement
without being genomic.  P2 (Psi_cell) is the guard on exactly that.

JUSTIN'S AMENDMENT (2026-12-04), implemented as prefix coherence -- see notes:
requiring literally one structure per unit would force A_k = 1 and destroy the statistic.  What it
means operationally is that a unit must carry one ARRAY.  A truncated read of an array is a PREFIX
of it (same inserts at every shared site); a second copy has its own history and conflicts at a
shared site.  So a unit is kept iff, at every site position, all molecules that have a value there
agree on it.  Ladder L0 (all) -> L1 (minus doublets + K6-flagged) -> L2 (minus incoherent) = headline.

Writes results/capacity_within.json.  Reads only committed/derived tables already on disk.
"""
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
NSITE = 6
KS = [2, 3, 4, 6]
NBOOT = 500
SEED = 4122071
MIN_UNITS_K4 = 1000          # abandon criterion: fewer than this at U>=4 in the mice -> k=2,3 only
GATE_MAX_MISMATCH = 0.01     # abandon criterion: >1% winner mismatch vs Park's p_m in an arm

CAPS = {"Initial": ["Initial_1", "Initial_2"],
        "Subclone": ["Subclone_1", "Subclone_2"],
        "Mouse1": ["M1_IP", "M1_LLL", "M1_LL", "M1_LN", "M1_R", "M1_TH"],
        "Mouse2": ["M2_LL1", "M2_LL2", "M2_LV"],
        "Mouse3": ["M3_LL1", "M3_LL2", "M3_LV"]}
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]


# ------------------------------------------------------------------ per-capture pass
def unit_table(capture):
    """One row per cell x tape unit: molecule counts by m, coherence, testability, winner m."""
    f = os.path.join(RES, "k2_struct_%s.tsv.gz" % capture)
    df = pd.read_csv(f, sep="\t", usecols=["CellID", "TargetBC", "key", "n_UMI", "n_reads", "owned"],
                     dtype={"CellID": str, "TargetBC": str, "key": str})
    parts = df["key"].str.split("|", expand=True)
    if parts.shape[1] < NSITE + 1:
        raise RuntimeError("unexpected key arity %d in %s" % (parts.shape[1], capture))
    mono = pd.to_numeric(parts[NSITE], errors="coerce")
    n_over6 = int((mono > NSITE).sum())
    m = mono.clip(upper=NSITE).fillna(0).astype(np.int8)
    # only molecules that actually own a UMI: a structure with owned = 0 is not a molecule (K2 showed
    # 94-97% of such minors are 1-nt sequencing variants) and must not be able to break coherence.
    keep = (m >= 1) & (df["owned"].to_numpy() >= 1)
    df, parts, m = df[keep], parts[keep], m[keep]

    uid, _ = pd.factorize(df["CellID"].astype(str) + "\t" + df["TargetBC"].astype(str))
    nU = uid.max() + 1
    owned = df["owned"].to_numpy(dtype=np.int64)
    numi = df["n_UMI"].to_numpy(dtype=np.int64)

    # molecule counts by m, per unit  (owned UMIs = cleanly assigned molecules)
    cnt = np.zeros((nU, NSITE + 1), dtype=np.int64)
    np.add.at(cnt, (uid, m.to_numpy()), owned)
    cnt = cnt[:, 1:]                                             # m = 1..6

    # ---- prefix coherence, position by position (NOT pairwise): a unit is incoherent iff some
    # site position carries two different non-empty inserts.
    bad = np.zeros(nU, dtype=bool)
    testable = np.zeros(nU, dtype=bool)
    for p in range(NSITE):
        v = parts[p].fillna("")
        filled = (v != "").to_numpy()
        if not filled.any():
            continue
        code = pd.factorize(v[filled])[0].astype(np.int64)
        u_f = uid[filled]
        lo = np.full(nU, np.iinfo(np.int64).max, dtype=np.int64)
        hi = np.full(nU, -1, dtype=np.int64)
        np.minimum.at(lo, u_f, code)
        np.maximum.at(hi, u_f, code)
        seen = hi >= 0
        bad |= seen & (lo != hi)
        nfill = np.bincount(u_f, minlength=nU)
        testable |= nfill >= 2                                   # >=2 structures assert this site

    # ---- winner-take-all structure (Park's rule: most UMIs; tie -> most reads) for the gate
    order = np.lexsort((df["n_reads"].to_numpy(), numi))
    win_m = np.zeros(nU, dtype=np.int8)
    win_m[uid[order]] = m.to_numpy()[order]                      # last write = largest key

    cells = df["CellID"].to_numpy()
    tapes = df["TargetBC"].to_numpy()
    first = np.zeros(nU, dtype=np.int64)
    first[uid[::-1]] = np.arange(len(uid))[::-1]

    T = pd.DataFrame({"CellID": cells[first], "TargetBC": tapes[first],
                      "coherent": ~bad, "testable": testable, "win_m": win_m})
    for j in range(NSITE):
        T["n%d" % (j + 1)] = cnt[:, j]
    T["capture"] = capture
    return T, n_over6


# ------------------------------------------------------------------ statistics
def comb_k(n, k):
    """C(n, k) elementwise, float, 0 where n < k."""
    n = n.astype(np.float64)
    out = np.ones_like(n)
    for j in range(k):
        out *= (n - j)
    out /= float(math.factorial(k))
    return np.where(n >= k, out, 0.0)


def agreement(cnt, k):
    """Per unit: P(random k-subset all same m) = sum_j C(n_j,k)/C(U,k).  Returns (vals, mask)."""
    U = cnt.sum(axis=1)
    ok = U >= k
    num = np.zeros(len(U), dtype=np.float64)
    for j in range(cnt.shape[1]):
        num += comb_k(cnt[:, j], k)
    den = comb_k(U, k)
    vals = np.zeros(len(U), dtype=np.float64)
    vals[ok] = num[ok] / den[ok]
    return vals, ok


def tech_null(cnt, k):
    """A_k^tech = sum_m g(m)^k, g = marginal over the SAME molecules."""
    tot = cnt.sum(axis=0).astype(np.float64)
    g = tot / tot.sum()
    return float((g ** k).sum())


def theta_block(cnt, rng):
    """A_k, A_k^tech, Theta_k with a unit bootstrap, for each k."""
    out = {}
    for k in KS:
        vals, ok = agreement(cnt, k)
        n = int(ok.sum())
        if n == 0:
            out["k%d" % k] = {"n_units": 0}
            continue
        at = tech_null(cnt[ok], k)
        ao = float(vals[ok].mean())
        th = (ao - at) / (1.0 - at) if at < 1.0 else float("nan")
        v = vals[ok]
        idx = rng.integers(0, n, size=(NBOOT, n))
        bo = v[idx].mean(axis=1)
        bt = (bo - at) / (1.0 - at) if at < 1.0 else np.full(NBOOT, np.nan)
        out["k%d" % k] = {"n_units": n, "A_obs": ao, "A_tech": at, "Theta": float(th),
                          "Theta_ci": [float(np.percentile(bt, 2.5)), float(np.percentile(bt, 97.5))]}
    return out


def psi_cell(T, rng):
    """Share of (tape-centred) unit-mean length variation sitting at the CELL level, vs a shuffle."""
    cnt = T[["n%d" % j for j in range(1, NSITE + 1)]].to_numpy()
    U = cnt.sum(axis=1)
    ok = U >= 2
    if ok.sum() < 100:
        return {"n_units": int(ok.sum())}
    mbar = (cnt[ok] * np.arange(1, NSITE + 1)).sum(axis=1) / U[ok]
    zc = pd.factorize(T["TargetBC"].to_numpy()[ok])[0]
    ic = pd.factorize(T["CellID"].to_numpy()[ok])[0]
    tz = np.bincount(zc, weights=mbar) / np.bincount(zc)
    e = mbar - tz[zc]
    tot = float(((e - e.mean()) ** 2).sum())
    if tot <= 0:
        return {"n_units": int(ok.sum())}

    def share(code):
        n = np.bincount(code); s = np.bincount(code, weights=e)
        mu = np.divide(s, n, out=np.zeros_like(s), where=n > 0)
        return float((n * (mu - e.mean()) ** 2)[n > 0].sum() / tot)

    obs = share(ic)
    nul = [share(rng.permutation(ic)) for _ in range(20)]
    return {"n_units": int(ok.sum()), "psi_cell": obs,
            "psi_null_ci": [float(np.percentile(nul, 2.5)), float(np.percentile(nul, 97.5))],
            "var_e": tot / ok.sum()}


# ------------------------------------------------------------------ main
def main():
    rng = np.random.default_rng(SEED)
    only = sys.argv[1] if len(sys.argv) > 1 else None
    arms = [only] if only else ARMS
    out = {"meta": {"ks": KS, "nboot": NBOOT, "seed": SEED, "min_units_k4": MIN_UNITS_K4,
                    "gate_max_mismatch": GATE_MAX_MISMATCH,
                    "ladder": "L0 all units | L1 minus doublets + K6-flagged | L2 minus prefix-incoherent (HEADLINE)"}}

    for arm in arms:
        parts, over6 = [], 0
        for cap in CAPS[arm]:
            T, n6 = unit_table(cap)
            parts.append(T); over6 += n6
        T = pd.concat(parts, ignore_index=True)

        # ---- gate + exclusions from the refined table
        R = pd.read_csv(os.path.join(RES, "refined_%s.tsv.gz" % arm), sep="\t",
                        usecols=["CellID", "TargetBC", "dbl", "r_src", "p_m"],
                        dtype={"CellID": str, "TargetBC": str})
        R["p_m6"] = pd.to_numeric(R["p_m"], errors="coerce").clip(upper=NSITE)
        T = T.merge(R, on=["CellID", "TargetBC"], how="left")
        g = T["p_m6"].notna() & (T["win_m"] > 0)
        mism = float((T.loc[g, "win_m"] != T.loc[g, "p_m6"]).mean()) if g.any() else float("nan")

        cols = ["n%d" % j for j in range(1, NSITE + 1)]
        L0 = T
        L1 = T[(T["dbl"] != True) & (T["r_src"] != "k6_missing") & (T["r_src"] != "doublet")]
        L2 = L1[L1["coherent"]]

        res = {"n_molecule_rows_over6": over6,
               "gate_winner_vs_park_pm": {"n_checked": int(g.sum()), "mismatch_rate": mism,
                                          "PASS": bool(np.isfinite(mism) and mism <= GATE_MAX_MISMATCH)},
               "units_total": int(len(L0)), "units_L1": int(len(L1)), "units_L2": int(len(L2))}
        u2 = L1[["n%d" % j for j in range(1, NSITE + 1)]].to_numpy().sum(axis=1) >= 2
        res["share_incoherent_of_L1_U2"] = float((~L1["coherent"].to_numpy()[u2]).mean()) if u2.any() else float("nan")
        res["share_untestable_of_L2_U2"] = float(
            (~L2["testable"].to_numpy()[L2[cols].to_numpy().sum(axis=1) >= 2]).mean())
        for nm, D in [("L1", L1), ("L2", L2)]:
            C = D[cols].to_numpy()
            sel = C.sum(axis=1) >= 2
            ndist = (C[sel] > 0).sum(axis=1)
            res["raw_one_length_share_%s" % nm] = float((ndist == 1).mean())
            res["raw_n_units_U2_%s" % nm] = int(sel.sum())

        for name, D in [("L0_all", L0), ("L1_minus_doublet_k6", L1), ("L2_prefix_coherent", L2)]:
            res[name] = theta_block(D[cols].to_numpy(), rng)
        res["P2_cell_factor_L2"] = psi_cell(L2, rng)

        n4 = res["L2_prefix_coherent"].get("k4", {}).get("n_units", 0)
        res["k4_underpowered"] = bool(n4 < MIN_UNITS_K4)
        out[arm] = res

        h = res["L2_prefix_coherent"]
        print("\n=== %s   units %d -> L1 %d -> L2 %d   | gate mismatch %.4f  PASS=%s"
              % (arm, len(L0), len(L1), len(L2), mism, res["gate_winner_vs_park_pm"]["PASS"]))
        print("    incoherent (copy-like) %.2f%% of L1 units with U>=2 ; untestable %.2f%% of L2"
              % (100 * res["share_incoherent_of_L1_U2"], 100 * res["share_untestable_of_L2_U2"]))
        print("    RAW: all molecules report ONE length in %.2f%% of L1 units (n=%d) / %.2f%% of L2 (n=%d)"
              % (100 * res["raw_one_length_share_L1"], res["raw_n_units_U2_L1"],
                 100 * res["raw_one_length_share_L2"], res["raw_n_units_U2_L2"]))
        for k in KS:
            b = h.get("k%d" % k, {})
            if b.get("n_units"):
                print("    k=%d  n=%7d  A_obs %.4f  A_tech %.4f  Theta %.3f [%.3f, %.3f]"
                      % (k, b["n_units"], b["A_obs"], b["A_tech"], b["Theta"], b["Theta_ci"][0], b["Theta_ci"][1]))
        p2 = res["P2_cell_factor_L2"]
        if "psi_cell" in p2:
            print("    Psi_cell %.4f  (shuffle null [%.4f, %.4f])"
                  % (p2["psi_cell"], p2["psi_null_ci"][0], p2["psi_null_ci"][1]))

    tag = "_%s" % only if only else ""
    p = os.path.join(RES, "capacity_within%s.json" % tag)
    json.dump(out, open(p, "w"), indent=1)
    print("\nwrote", os.path.abspath(p))


if __name__ == "__main__":
    main()
