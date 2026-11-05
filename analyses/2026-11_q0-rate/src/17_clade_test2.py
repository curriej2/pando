"""Q0 Step 1C', per group: inherited copies, in two tiers (re-proposal approved 2026-11-05, Tier A rule amended
before the run and approved: notes/q0_draft.md).  Flags, trees, Lambda_max, shuffles (B = 20,000, within clone x
capture quintile) and the doublet call reuse src/16_clade_test.py.

Pairs: clones >= 20 evaluable cells; (clone C, tape z) with >= 3 flagged cells among C's cells evaluable on z.
TIER A (no tree): carrier share K/n >= 0.5.  Copy-prefix sharing = share of random carrier pairs (400) whose second
  molecules share their first delta+1 inserts (equal delta, all non-empty); null = same for random pairs of flagged
  entries on tape z in OTHER clones of the arm.  ratio = obs / null (inf if null 0 and obs > 0).
  Reading: ratio >= 2 in >= 50% of Tier A pairs => inherited from the clone founder.
  Descriptive: delta concordance sum(p^2) obs vs null, share of carriers with delta = 0.
TIER B (tree): eligible iff n >= 80 AND R_z > 0 (held-out tape).  Lambda_max vs shuffles; Bonferroni over eligible
  pairs.  Reading: >= 50% significant with copy-prefix ratio >= 2 => gains within clones too.
Abandon (pre-set): a mouse with < 10 eligible Tier B pairs.
Cross-clone: per tape, clones where it is Tier A vs clones tested.
Doublet call: cells with >= 5 flagged tapes, >= 50% of them not lineage carriers [lineage carriers = carriers inside a
significant Tier B clade OR carriers of a Tier A pair with ratio >= 2 -- disclosed choice], and partner omega_c above
Step 1D'''s null 99th pct.
Writes results/clade2_<group>.json (aggregates), results/clade2_pairs_<group>.tsv.gz (gitignored),
results/clade2_example_<group>.json (strongest Tier B pair, n <= 400; gitignored).
"""
import collections
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("m16", os.path.join(HERE, "16_clade_test.py"))
C16 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C16)
L13, M, F, SITES = C16.L13, C16.M, C16.F, C16.SITES
B, MINT, MINCLONE, MINFLAG, NB, SEED = 20_000, 10, 20, 3, 80, 9112026


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    ev = L13.build(group)
    tapes = F.tapes_166(); tix = {z: i for i, z in enumerate(tapes)}
    cell_codes, cells = pd.factorize(ev["CellID"]); ev["ci"] = cell_codes
    ev["ti"] = ev["TargetBC"].map(tix).to_numpy()
    ncell = len(cells)
    cell_clone = ev.groupby("ci")["clone"].first().reindex(range(ncell)).to_numpy()
    cap = ev.groupby("ci")["n_UMI"].sum().reindex(range(ncell)).to_numpy()
    capq = pd.qcut(pd.Series(cap).rank(method="first"), 5, labels=False).to_numpy()
    P = np.full((ncell, len(tapes)), -1, dtype=np.int64)
    d2 = ev["d"].to_numpy() >= 2
    codes, _ = pd.factorize(ev["Site1"] + "|" + ev["Site2"])
    P[ev["ci"].to_numpy()[d2], ev["ti"].to_numpy()[d2]] = codes[d2]
    E = np.zeros((ncell, len(tapes)), dtype=bool); E[ev["ci"].to_numpy(), ev["ti"].to_numpy()] = True
    Xf = np.zeros((ncell, len(tapes)), dtype=bool)
    fl = ev[ev["flag"]].copy()
    Xf[fl["ci"].to_numpy(), fl["ti"].to_numpy()] = True
    Acols = [s + "_A" for s in SITES]
    fl["delta"] = C16.lead_shared(fl[SITES].to_numpy(), fl[Acols].to_numpy())
    delta_of = {(c, t): dl for c, t, dl in zip(fl["ci"], fl["ti"], fl["delta"])}
    Arow = {(c, t): tuple(r) for c, t, r in zip(fl["ci"], fl["ti"], fl[Acols].to_numpy())}
    fl_by_tape = {t: g["ci"].to_numpy() for t, g in fl.groupby("ti")}

    def share_cp(xs, ys, t):
        hit = 0
        for x, y in zip(xs, ys):
            dx, dy = delta_of[(x, t)], delta_of[(y, t)]
            if dx != dy:
                continue
            k = dx + 1
            if Arow[(x, t)][:k] == Arow[(y, t)][:k] and all(s != "" for s in Arow[(x, t)][:k]):
                hit += 1
        return hit / max(len(xs), 1)

    def rand_pairs(arr, n=400):
        if len(arr) < 2:
            return arr[:0], arr[:0]
        a, b = rng.integers(0, len(arr), n), rng.integers(0, len(arr), n); k = a != b
        return arr[a[k]], arr[b[k]]

    csz = pd.Series(cell_clone).value_counts()
    clones = [c for c in csz.index if c != "__none__" and csz[c] >= MINCLONE]
    pairs = []
    for c in clones:
        mem = np.flatnonzero(cell_clone == c)
        nf = (Xf[mem] & E[mem]).sum(axis=0)
        pairs += [(c, int(t)) for t in np.flatnonzero(nf >= MINFLAG)]
    by_clone = collections.defaultdict(list)
    for c, t in pairs:
        by_clone[c].append(t)
    print(f"[pairs] {group}: {len(clones)} clones, {len(pairs)} pairs, {time.time() - t0:.0f}s", flush=True)

    rows, trees = [], {}
    for c, tl in by_clone.items():
        mem_all = np.flatnonzero(cell_clone == c)
        Pm = P[mem_all]; V = Pm >= 0; n0 = len(mem_all)
        need_tree = any(E[mem_all, t].sum() >= NB for t in tl)
        if need_tree:
            same = np.zeros((n0, n0), dtype=np.int16); co = np.zeros((n0, n0), dtype=np.int16)
            for t in range(len(tapes)):
                v = Pm[:, t]; ok = V[:, t]
                if ok.sum() < 2:
                    continue
                o = ok[:, None] & ok[None, :]
                co += o; same += o & (v[:, None] == v[None, :])
        for t in tl:
            sel = np.flatnonzero(E[mem_all, t]); mem = mem_all[sel]; n = len(mem)
            X = Xf[mem, t].astype(np.int32); K = int(X.sum())
            car = mem[X == 1]
            # Tier A quantities (computed for every pair; Tier A = carrier share >= 0.5)
            xa, ya = rand_pairs(car)
            cp_obs = share_cp(xa, ya, t) if len(xa) else np.nan
            other = fl_by_tape[t][cell_clone[fl_by_tape[t]] != c]
            xn, yn = rand_pairs(other)
            cp_null = share_cp(xn, yn, t) if len(xn) else np.nan
            ratio = (np.inf if cp_obs > 0 else np.nan) if cp_null == 0 else cp_obs / cp_null
            dc = np.array([delta_of[(x, t)] for x in car])
            pd_obs = np.bincount(dc, minlength=7) / len(dc)
            dn = np.array([delta_of[(x, t)] for x in other]) if len(other) else np.array([0])
            pd_null = np.bincount(dn, minlength=7) / len(dn)
            row = {"clone": c, "tape": tapes[t], "ti": t, "n": n, "carriers": K, "carrier_share": K / n,
                   "tierA": K / n >= 0.5, "cp_obs": cp_obs, "cp_null": cp_null, "cp_ratio": ratio,
                   "delta_conc_obs": float((pd_obs ** 2).sum()), "delta_conc_null": float((pd_null ** 2).sum()),
                   "delta0_share": float(pd_obs[0]), "eligibleB": False}
            # Tier B
            if n >= NB:
                v = Pm[sel, t]; ok = V[sel, t]
                o = ok[:, None] & ok[None, :]
                co_z = co[np.ix_(sel, sel)] - o
                sm_z = same[np.ix_(sel, sel)] - (o & (v[:, None] == v[None, :]))
                kap = np.where(co_z >= MINT, sm_z / np.maximum(co_z, 1), 0.0)
                D = 1.0 - kap; np.fill_diagonal(D, 0.0)
                Z = linkage(squareform(D, checks=False), method="average")
                sis = Z[(Z[:, 0] < n) & (Z[:, 1] < n)][:, :2].astype(int)

                def share_same(a, b):
                    okp = ok[a] & ok[b]
                    return float(np.mean(v[a][okp] == v[b][okp])) if okp.any() else np.nan
                ra, rb = rng.integers(0, n, 5000), rng.integers(0, n, 5000); kk = ra != rb
                Rz = 100 * (share_same(sis[:, 0], sis[:, 1]) - share_same(ra[kk], rb[kk])) if len(sis) else np.nan
                row["Rz_pts"] = Rz
                if np.isfinite(Rz) and Rz > 0:
                    sizes = np.concatenate([np.ones(n, int), Z[:, 3].astype(int)])
                    lam_obs, best = C16.lam_max(C16.node_counts(Z, X[:, None]), sizes, n, np.array([K]))
                    if best[0] >= 0:
                        strata = capq[mem]; Xn = np.empty((n, B), dtype=np.int32)
                        for q in np.unique(strata):
                            ix = np.flatnonzero(strata == q)
                            Xn[ix] = X[ix][np.argsort(rng.random((len(ix), B)), axis=0)]
                        lam_null = np.empty(B)
                        for s in range(0, B, 2000):
                            Cn = C16.node_counts(Z, Xn[:, s:s + 2000])
                            lam_null[s:s + 2000] = C16.lam_max(Cn, sizes, n, np.full(Cn.shape[1], K))[0]
                        del Xn
                        p = (1 + np.sum(lam_null >= lam_obs[0])) / (1 + B)
                        st, lv = [int(best[0])], []
                        while st:
                            x = st.pop()
                            if x < n:
                                lv.append(x)
                            else:
                                st.extend(Z[x - n, :2].astype(int).tolist())
                        lv = np.array(lv); k_in = int(X[lv].sum())
                        cin = mem[lv][X[lv] == 1]
                        xb, yb = rand_pairs(cin)
                        cpb = share_cp(xb, yb, t) if len(xb) else np.nan
                        row.update({"eligibleB": True, "lambda_max": float(lam_obs[0]), "p": float(p),
                                    "clade_size": len(lv), "clade_frac": len(lv) / n, "pi_in": k_in / len(lv),
                                    "pi_out": (K - k_in) / max(n - len(lv), 1), "cp_clade": cpb,
                                    "cp_ratio_clade": (np.inf if cpb > 0 else np.nan) if cp_null == 0 else cpb / cp_null,
                                    "_clade_carriers": [int(x) for x in cin]})
                        trees[(c, t)] = {"Z": Z.tolist(), "X": X.tolist(), "clade_leaves": lv.tolist(),
                                         "delta": [int(delta_of.get((int(x), t), -1)) for x in mem], "n": n,
                                         "clone": c, "tape": tapes[t], "lambda_max": float(lam_obs[0])}
            rows.append(row)
        print(f"[clone] {c}: {len(tl)} pairs, {time.time() - t0:.0f}s", flush=True)

    R = pd.DataFrame(rows)
    elig = R[R["eligibleB"]].copy()
    alpha = 0.05 / max(len(elig), 1)
    R["sigB"] = False
    if len(elig):
        R.loc[elig.index, "sigB"] = R.loc[elig.index, "p"] <= alpha
    lineage_carriers = set()
    for _, r in R.iterrows():
        if r["sigB"]:
            lineage_carriers.update((x, r["ti"]) for x in r["_clade_carriers"])
        if r["tierA"] and (r["cp_ratio"] >= 2 if np.isfinite(r["cp_ratio"]) or r["cp_ratio"] == np.inf else False):
            mem = np.flatnonzero((cell_clone == r["clone"]) & Xf[:, r["ti"]] & E[:, r["ti"]])
            lineage_carriers.update((int(x), r["ti"]) for x in mem)
    R.drop(columns=[c_ for c_ in ["_clade_carriers"] if c_ in R]).to_csv(
        os.path.join(RES, f"clade2_pairs_{group}.tsv.gz"), sep="\t", index=False)
    sigB = R[R["sigB"]]
    best_ex = None
    for (c, t), tr in trees.items():
        if bool(R[(R["clone"] == c) & (R["ti"] == t)]["sigB"].any()) and tr["n"] <= 400 and \
                (best_ex is None or tr["lambda_max"] > best_ex["lambda_max"]):
            best_ex = tr
    if best_ex:
        json.dump(best_ex, open(os.path.join(RES, f"clade2_example_{group}.json"), "w"))

    # doublet call
    lin2 = json.load(open(os.path.join(RES, f"lineage2_{group}.json")))
    om_thr = lin2["partner"].get("null_q99")
    tkey = (ev["Sample"] + "|" + ev["TargetBC"] + "|" + ev[SITES].agg("|".join, axis=1) + "|" +
            ev["m"].astype(str)).to_numpy()
    members = collections.defaultdict(list)
    for k, cc in zip(tkey, ev["ci"].to_numpy()):
        members[k].append(cc)
    cell_sample = ev.groupby("ci")["Sample"].first().reindex(range(ncell)).to_numpy()
    cand = np.flatnonzero(Xf.sum(axis=1) >= 5)
    doublets = 0
    for cc in cand:
        tt = np.flatnonzero(Xf[cc])
        if np.mean([(int(cc), int(t)) not in lineage_carriers for t in tt]) < 0.5 or om_thr is None:
            continue
        cnt = collections.Counter(); nd = 0
        for t in tt:
            a = Arow[(cc, t)]
            if sum(len(s) > 0 for s in a) < 3:
                continue
            nd += 1
            mA = int(fl.loc[(fl["ci"] == cc) & (fl["ti"] == t), "m_A"].iloc[0])
            k = cell_sample[cc] + "|" + tapes[t] + "|" + "|".join(a) + "|" + str(mA)
            cnt.update({cell_clone[x] for x in members.get(k, []) if x != cc} - {"__none__"})
        if nd >= 5 and cnt and cnt.most_common(1)[0][1] / nd > om_thr:
            doublets += 1

    A = R[R["tierA"]]
    ra = A["cp_ratio"].replace(np.inf, 1e9)
    per_tape = R.groupby("tape").agg(clones_tested=("clone", "size"), tierA_clones=("tierA", "sum"))
    out = {"group": group, "clones_ge20": len(clones), "pairs": len(R),
           "tierA_pairs": int(len(A)), "tierA_ratio_ge2_frac": float((ra >= 2).mean()) if len(A) else None,
           "tierA_ratio_undefined": int(A["cp_ratio"].isna().sum()) if len(A) else 0,
           "tierA_median_cp_obs": float(A["cp_obs"].median()) if len(A) else None,
           "tierA_median_cp_null": float(A["cp_null"].median()) if len(A) else None,
           "tierA_median_delta0_share": float(A["delta0_share"].median()) if len(A) else None,
           "tierA_median_delta_conc_obs": float(A["delta_conc_obs"].median()) if len(A) else None,
           "tierA_median_delta_conc_null": float(A["delta_conc_null"].median()) if len(A) else None,
           "tierA_median_carrier_share": float(A["carrier_share"].median()) if len(A) else None,
           "tapes_tierA_in_ge3_clones": int((per_tape["tierA_clones"] >= 3).sum()),
           "tapes_tierA_in_ge50pct_of_tested_clones_(>=3 tested)": int(
               ((per_tape["tierA_clones"] / per_tape["clones_tested"] >= 0.5) & (per_tape["clones_tested"] >= 3)).sum()),
           "tierB_pairs_n_ge80": int((R["n"] >= NB).sum()), "tierB_eligible": int(len(elig)),
           "tierB_bonferroni_p": alpha, "abandon_lt10_eligible": bool(len(elig) < 10),
           "tierB_significant_frac": float(R.loc[elig.index, "sigB"].mean()) if len(elig) else None,
           "tierB_significant_n": int(len(sigB)),
           "tierB_sig_median_clade_frac": float(sigB["clade_frac"].median()) if len(sigB) else None,
           "tierB_sig_median_pi_in_out": [float(sigB["pi_in"].median()), float(sigB["pi_out"].median())]
           if len(sigB) else None,
           "tierB_sig_cp_ratio_ge2_frac": float((sigB["cp_ratio_clade"].replace(np.inf, 1e9) >= 2).mean())
           if len(sigB) else None,
           "doublet_candidates": int(len(cand)), "doublets_called": doublets, "cells": int(ncell),
           "doublet_rate": doublets / ncell, "seconds": time.time() - t0}
    json.dump(out, open(os.path.join(RES, f"clade2_{group}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
