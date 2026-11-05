"""Q0 Step 1C, per group: are second molecules carried by whole clades (inherited copies)?
Proposal approved 2026-11-05 (notes/q0_draft.md "PROPOSAL (2026-11-05 ...): Step 1C").

Flags/second molecules exactly as Step 1D (src/13_lineage_attrib.py build(): edit-distinct, u_A >= 3, phi >= 0.2).
Clones with >= 20 evaluable cells; tested (clone C, tape z) pairs = >= 3 flagged cells among C's cells evaluable on z.
Tree (per pair): C's cells evaluable on z; distance 1 - kappa_full over tapes != z, kappa_full = share of co-observed
tapes (both cells' dominant molecule clean with >= 2 inserts) with identical first two inserts; < 10 co-observed
tapes => kappa_full = 0 (distance 1; disclosed choice).  UPGMA (average linkage).  Candidate clades = internal nodes
with >= 3 cells and fewer than all cells.
Tree check R_z (held-out tape): share of sister-leaf pairs with identical first two inserts of the DOMINANT molecule on
z, minus the same share for 5,000 random within-clone pairs (pct points).
Clade statistic: Lambda = Bernoulli log-likelihood gain (nats) of separate carrier rates in / out of the node vs one
rate, nodes with pi_in > pi_out; Lambda_max over nodes.  Null: carriers shuffled within (clone, arm-level capture
quintile), B = 20,000 (CHANGED from the proposal's 1,000, disclosed: with Bonferroni over tested pairs, 1,000 shuffles
cannot reach the corrected threshold).  p = (1 + #null >= obs) / (1 + B); significant iff p <= 0.05 / pairs (per arm).
Whole-clone carriers: carrier share among C's evaluable cells on z >= 0.5.
Divergence point delta_c = leading inserts shared by the dominant and second molecule.  Clade carriers (significant
pairs): modal share of delta vs Monte-Carlo expectation for the same number of draws from the arm's pooled delta;
copy-prefix sharing = share of carrier pairs whose second molecules share their first delta+1 inserts (equal delta),
vs random pairs of flagged entries on the same tape in the arm.
Doublet call: cells with >= 5 flagged tapes, >= 50% of them not carriers inside a significant clade, and partner-clone
omega_c above Step 1D'''s arm null 99th pct (results/lineage2_<group>.json).
Writes results/clade_<group>.json (aggregates), results/clade_pairs_<group>.tsv.gz (gitignored; per pair),
results/clade_example_<group>.json (the strongest pair's tree + carriers, for the worked-example panel; gitignored).
"""
import collections
import gzip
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
_spec = importlib.util.spec_from_file_location("m13", os.path.join(HERE, "13_lineage_attrib.py"))
L13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L13)
M, F, SITES = L13.M, L13.F, L13.SITES
B, MINT, MINCLONE, MINFLAG, SEED = 20_000, 10, 20, 3, 8112026


def lead_shared(a_rows, b_rows):
    out = np.zeros(len(a_rows), dtype=int)
    for i, (a, b) in enumerate(zip(a_rows, b_rows)):
        k = 0
        while k < 6 and a[k] != "" and b[k] != "" and a[k] == b[k]:
            k += 1
        out[i] = k
    return out


def node_counts(Z, X):
    """Carrier counts for every node (leaves 0..n-1, internal n..2n-2); X is n x R."""
    n = X.shape[0]
    C = np.zeros((2 * n - 1, X.shape[1]), dtype=np.int32)
    C[:n] = X
    for i, (a, b) in enumerate(Z[:, :2].astype(int)):
        C[n + i] = C[a] + C[b]
    return C


def ll(k, m):
    p = np.clip(k / np.maximum(m, 1), 1e-12, 1 - 1e-12)
    return np.where(m > 0, k * np.log(p) + (m - k) * np.log(1 - p), 0.0)


def lam_max(C, sizes, n, K):
    """Lambda_max per column; C node counts (2n-1 x R), sizes (2n-1), K total carriers (R)."""
    idx = np.flatnonzero((sizes >= 3) & (sizes < n))
    if len(idx) == 0:
        return np.zeros(C.shape[1]), np.full(C.shape[1], -1)
    k_in = C[idx]; m_in = sizes[idx][:, None]
    k_out = K[None, :] - k_in; m_out = n - m_in
    lam = ll(k_in, m_in) + ll(k_out, m_out) - ll(K[None, :], np.full_like(m_in, n))
    lam = np.where(k_in / m_in > k_out / np.maximum(m_out, 1), lam, 0.0)
    best = lam.argmax(axis=0)
    return lam.max(axis=0), idx[best]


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
    fl = ev[ev["flag"]]
    Xf[fl["ci"].to_numpy(), fl["ti"].to_numpy()] = True
    # divergence point per flagged entry
    fl = fl.copy()
    fl["delta"] = lead_shared(fl[SITES].to_numpy(), fl[[s + "_A" for s in SITES]].to_numpy())
    delta_of = {(c, t): dl for c, t, dl in zip(fl["ci"], fl["ti"], fl["delta"])}
    Arow = {(c, t): tuple(r) for c, t, r in zip(fl["ci"], fl["ti"], fl[[s + "_A" for s in SITES]].to_numpy())}
    pooled_delta = fl["delta"].to_numpy()

    csz = pd.Series(cell_clone).value_counts()
    clones = [c for c in csz.index if c != "__none__" and csz[c] >= MINCLONE]
    pairs = []
    for c in clones:
        mem = np.flatnonzero(cell_clone == c)
        nf = (Xf[mem] & E[mem]).sum(axis=0)
        for t in np.flatnonzero(nf >= MINFLAG):
            pairs.append((c, int(t)))
    npairs = len(pairs)
    alpha = 0.05 / max(npairs, 1)
    print(f"[pairs] {group}: {len(clones)} clones >= {MINCLONE}, {npairs} tested pairs, Bonferroni p <= {alpha:.2e}; "
          f"{time.time() - t0:.0f}s", flush=True)

    rows, best_example, clade_carriers = [], None, set()
    by_clone = collections.defaultdict(list)
    for c, t in pairs:
        by_clone[c].append(t)
    for c, tl in by_clone.items():
        mem_all = np.flatnonzero(cell_clone == c)
        Pm = P[mem_all]; V = Pm >= 0
        n0 = len(mem_all)
        same = np.zeros((n0, n0), dtype=np.int16); co = np.zeros((n0, n0), dtype=np.int16)
        for t in range(len(tapes)):
            v = Pm[:, t]; ok = V[:, t]
            if ok.sum() < 2:
                continue
            o = ok[:, None] & ok[None, :]
            co += o; same += o & (v[:, None] == v[None, :])
        for t in tl:
            sel = np.flatnonzero(E[mem_all, t])
            mem = mem_all[sel]; n = len(mem)
            v = Pm[sel, t]; ok = V[sel, t]
            o = ok[:, None] & ok[None, :]
            co_z = co[np.ix_(sel, sel)] - o
            sm_z = same[np.ix_(sel, sel)] - (o & (v[:, None] == v[None, :]))
            kap = np.where(co_z >= MINT, sm_z / np.maximum(co_z, 1), 0.0)
            D = 1.0 - kap; np.fill_diagonal(D, 0.0)
            Z = linkage(squareform(D, checks=False), method="average")
            X = Xf[mem, t].astype(np.int32)
            K = int(X.sum())
            sizes = np.concatenate([np.ones(n, int), Z[:, 3].astype(int)])
            # tree check
            sis = Z[(Z[:, 0] < n) & (Z[:, 1] < n)][:, :2].astype(int)
            def share_same(a, b):
                okp = ok[a] & ok[b]
                return float(np.mean(v[a][okp] == v[b][okp])) if okp.any() else np.nan
            ra, rb = rng.integers(0, n, 5000), rng.integers(0, n, 5000); keep = ra != rb
            Rz = 100 * (share_same(sis[:, 0], sis[:, 1]) - share_same(ra[keep], rb[keep])) if len(sis) else np.nan
            # observed + null
            Cobs = node_counts(Z, X[:, None])
            lam_obs, best_node = lam_max(Cobs, sizes, n, np.array([K]))
            if best_node[0] < 0:
                rows.append({"clone": c, "tape": tapes[t], "ti": t, "n": n, "carriers": K, "carrier_share": K / n,
                             "Rz_pts": Rz, "testable": False})
                continue
            strata = capq[mem]
            Xn = np.empty((n, B), dtype=np.int32)
            for q in np.unique(strata):
                ix = np.flatnonzero(strata == q)
                cols = np.argsort(rng.random((len(ix), B)), axis=0)
                Xn[ix] = X[ix][cols]
            lam_null = np.empty(B)
            for s in range(0, B, 2000):
                Cn = node_counts(Z, Xn[:, s:s + 2000])
                lam_null[s:s + 2000] = lam_max(Cn, sizes, n, np.full(Xn[:, s:s + 2000].shape[1], K))[0]
            p = (1 + np.sum(lam_null >= lam_obs[0])) / (1 + B)
            # clade members of best node
            bn = int(best_node[0])
            def leaves(node):
                st, out = [node], []
                while st:
                    x = st.pop()
                    if x < n:
                        out.append(x)
                    else:
                        st.extend(Z[x - n, :2].astype(int).tolist())
                return np.array(out)
            lv = leaves(bn); m_in = len(lv); k_in = int(X[lv].sum())
            pi_in = k_in / m_in; pi_out = (K - k_in) / max(n - m_in, 1)
            sig = p <= alpha
            car = mem[lv][X[lv] == 1]
            ds = np.array([delta_of[(cc, t)] for cc in car])
            mode_share = float(np.bincount(ds).max() / len(ds)) if len(ds) else np.nan
            sim = [np.bincount(rng.choice(pooled_delta, len(ds))).max() / len(ds) for _ in range(500)] if len(ds) else [np.nan]
            # copy-prefix sharing among clade carriers
            def cps(ca, cb):
                hit = 0
                for x, y in zip(ca, cb):
                    if delta_of[(x, t)] != delta_of[(y, t)]:
                        continue
                    k = delta_of[(x, t)] + 1
                    if Arow[(x, t)][:k] == Arow[(y, t)][:k] and all(s != "" for s in Arow[(x, t)][:k]):
                        hit += 1
                return hit / max(len(ca), 1)
            if len(car) >= 2:
                ia, ib = rng.integers(0, len(car), 400), rng.integers(0, len(car), 400); kk = ia != ib
                cps_clade = cps(car[ia[kk]], car[ib[kk]])
            else:
                cps_clade = np.nan
            if sig:
                clade_carriers.update((int(cc), t) for cc in car)
            whole = K / n >= 0.5
            rows.append({"clone": c, "tape": tapes[t], "ti": t, "n": n, "carriers": K, "carrier_share": K / n,
                         "Rz_pts": Rz, "lambda_max": float(lam_obs[0]), "null_q99": float(np.quantile(lam_null, 0.99)),
                         "null_max": float(lam_null.max()), "p": float(p), "significant": bool(sig),
                         "whole_clone": bool(whole), "clade_size": m_in, "clade_frac_of_clone": m_in / n,
                         "pi_in": pi_in, "pi_out": pi_out, "delta_mode_share": mode_share, "testable": True,
                         "delta_mode_share_null": float(np.mean(sim)), "copy_prefix_share": cps_clade})
            if sig and (best_example is None or lam_obs[0] > best_example["lambda_max"]) and n <= 400:
                best_example = {"lambda_max": float(lam_obs[0]), "clone": c, "tape": tapes[t], "n": n,
                                "Z": Z.tolist(), "X": X.tolist(), "clade_leaves": lv.tolist(),
                                "delta": [int(delta_of.get((int(cc), t), -1)) for cc in mem]}
        print(f"[clone] {c}: {len(tl)} pairs done, {time.time() - t0:.0f}s", flush=True)

    R_all = pd.DataFrame(rows)
    n_untestable = int((~R_all["testable"]).sum()) if len(R_all) else 0
    R = R_all[R_all["testable"]].copy() if len(R_all) else R_all
    for col in ("significant", "whole_clone"):
        if col in R:
            R[col] = R[col].astype(bool)
    R_all.to_csv(os.path.join(RES, f"clade_pairs_{group}.tsv.gz"), sep="\t", index=False)
    # random-pair copy-prefix null (flagged entries on the same tape, arm-wide)
    cps_null = []
    for t in R["ti"].unique() if len(R) else []:
        fc = fl[fl["ti"] == t]["ci"].to_numpy()
        if len(fc) < 2:
            continue
        ia, ib = rng.integers(0, len(fc), 300), rng.integers(0, len(fc), 300); kk = ia != ib
        hit = 0
        for x, y in zip(fc[ia[kk]], fc[ib[kk]]):
            if delta_of[(x, t)] == delta_of[(y, t)]:
                k = delta_of[(x, t)] + 1
                if Arow[(x, t)][:k] == Arow[(y, t)][:k] and all(s != "" for s in Arow[(x, t)][:k]):
                    hit += 1
        cps_null.append(hit / max(kk.sum(), 1))

    # doublet call
    lin2 = json.load(open(os.path.join(RES, f"lineage2_{group}.json")))
    om_thr = lin2["partner"].get("null_q99")
    nflag = Xf.sum(axis=1)
    cand = np.flatnonzero(nflag >= 5)
    tkey = (ev["Sample"] + "|" + ev["TargetBC"] + "|" + ev[SITES].agg("|".join, axis=1) + "|" +
            ev["m"].astype(str)).to_numpy()
    members = collections.defaultdict(list)
    for k, cc in zip(tkey, ev["ci"].to_numpy()):
        members[k].append(cc)
    cell_sample = ev.groupby("ci")["Sample"].first().reindex(range(ncell)).to_numpy()
    flc = fl.set_index(["ci", "ti"])
    doublets = 0
    for cc in cand:
        tt = np.flatnonzero(Xf[cc])
        notclade = np.mean([(int(cc), int(t)) not in clade_carriers for t in tt])
        if notclade < 0.5 or om_thr is None:
            continue
        cnt = collections.Counter(); nd = 0
        for t in tt:
            r = flc.loc[(cc, t)]
            if sum(len(r[s + "_A"]) > 0 for s in SITES) < 3:
                continue
            nd += 1
            k = (cell_sample[cc] + "|" + tapes[t] + "|" + "|".join(r[s + "_A"] for s in SITES) + "|" +
                 str(int(r["m_A"])))
            cs = {cell_clone[x] for x in members.get(k, []) if x != cc} - {"__none__"}
            cnt.update(cs)
        if nd >= 5 and cnt and cnt.most_common(1)[0][1] / nd > om_thr:
            doublets += 1
    sig = R[R["significant"]] if len(R) else R
    out = {"group": group, "clones_ge20": len(clones), "tested_pairs": npairs, "untestable_pairs": n_untestable, "bonferroni_p": alpha, "B": B,
           "tree_check_Rz_pos_frac": float((R["Rz_pts"] > 0).mean()) if len(R) else None,
           "tree_check_Rz_median_pts": float(R["Rz_pts"].median()) if len(R) else None,
           "significant_frac": float(R["significant"].mean()) if len(R) else None,
           "significant_n": int(R["significant"].sum()) if len(R) else 0,
           "whole_clone_frac_of_significant": float(sig["whole_clone"].mean()) if len(sig) else None,
           "whole_clone_frac_of_tested": float(R["whole_clone"].mean()) if len(R) else None,
           "sig_median_clade_size": float(sig["clade_size"].median()) if len(sig) else None,
           "sig_median_clade_frac": float(sig["clade_frac_of_clone"].median()) if len(sig) else None,
           "sig_median_pi_in": float(sig["pi_in"].median()) if len(sig) else None,
           "sig_median_pi_out": float(sig["pi_out"].median()) if len(sig) else None,
           "sig_median_delta_mode_share": float(sig["delta_mode_share"].median()) if len(sig) else None,
           "sig_median_delta_mode_share_null": float(sig["delta_mode_share_null"].median()) if len(sig) else None,
           "sig_median_copy_prefix_share": float(sig["copy_prefix_share"].median()) if len(sig) else None,
           "copy_prefix_share_null_median": float(np.median(cps_null)) if cps_null else None,
           "lambda_obs_vs_nullmax": {"lambda": R["lambda_max"].tolist(), "null_q99": R["null_q99"].tolist()}
           if len(R) else {},
           "delta_hist_sig_carriers": np.bincount(
               [delta_of[k] for k in clade_carriers], minlength=7).tolist() if clade_carriers else [],
           "delta_hist_pooled": np.bincount(pooled_delta, minlength=7).tolist(),
           "doublet_candidates_ge5_flags": int(len(cand)), "doublets_called": doublets,
           "cells": int(ncell), "doublet_rate": doublets / ncell, "seconds": time.time() - t0}
    json.dump(out, open(os.path.join(RES, f"clade_{group}.json"), "w"), indent=1)
    if best_example:
        json.dump(best_example, open(os.path.join(RES, f"clade_example_{group}.json"), "w"))
    print(json.dumps({k: v for k, v in out.items() if k not in ("lambda_obs_vs_nullmax",)}, indent=1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
