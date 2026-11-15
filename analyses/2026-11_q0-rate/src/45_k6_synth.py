"""Q0 K6-S (approved by Justin 2026-11-13; notes/q0_draft.md "PROPOSAL (2026-11-13): K6-S" + its amendments): a semi-synthetic
ground truth for the K6 MES rule.  The K6 algorithm is src/43 UNCHANGED (build_tree + the exact production solver, which agreed with
clique enumeration and brute force on all 20,532 real node problems); only its input is altered.

Input: src/43 load() -- kept molecules (molecule rule, prefix rule, variant collapse), doublets removed, labelled clones >= 2 cells.
Each synthetic unit gets its own clone label and unit-prefixed cell ids, so many units run through one build_tree independently.

Test C -- transplanted copies (sensitivity).  Unit = (clone C, host tape z, donor tape z'): C's molecules on z ('host') + C's
molecules on z' relabelled as tape z ('donor').  Donors are stratified by their NATURAL recovery in C (share of C's cells with a kept
edited z' molecule; no thinning -- amendment 2026-11-13) and hosts by node size (cells of C on z).  H_h, H_d = dominant sequences of
host and donor, each from its own molecules (each cell's top molecule; greedy most-frequent insert per site, ties lexicographic).
Scored at the first site L where H_h and H_d differ:  caught <=> exactly one of the two dominant symbols is kept.  Also: conflict
called on that pair; which source won; share of the unit's reported entries still from the losing source.
Realism (setting-free): co-detection = cells with both sources / cells with either; UMI share = donor UMIs / all UMIs over
co-detected cells (K4's phi); K4-style flip r = cells whose top molecule is the source present in FEWER cells / all cells.
⚠ Correction recorded before the run: the proposal compared co-detection with K4's phi_hat, which is a UMI share.  The abandon check
uses UMI share and r, on transplants shaped like K4's pairs (host >= 20 cells, both recoveries >= 0.5).

Test G -- merged distinct lineages (false conflicts + blind spot).  Unit = (clones A, B, tape z), cells from captures holding both.
Guards: relatedness (site-1 consensus agreement on <= 10% of commonly captured tapes, tape z excluded, >= 10 common tapes);
same-capture.  Ownership (corrected 2026-11-13): each clone's symbol = its dominant sequence from ITS OWN cells before pooling;
NO purity requirement after pooling; chance collisions descend to the first differing site.  False conflict <=> conflict on
(A's symbol, B's symbol).  Blind spot (approved 2026-11-13): BS_{A->B} = B cells whose REPORTED sequence passes through A's
symbol / B cells in the unit; both directions; stratified by A's share of the shared captures' cells.
Disclosed simplification: the prefix rule and variant collapse are not re-applied ACROSS sources (host vs donor), which matters only
for chance-identical prefixes (probability ~ q per site).
K6-T additions (approved 2026-11-14): extended tau grid (via src/43 TAUS), outcome scoring (caught <=> < 2 cells still hold
surviving molecules of both sources; flip entries f0/f1), per-pair (n, k, p) inputs of each test pair, cost counted only where the
cross pair was a conflict.
K6-E additions (approved 2026-11-14): per setting, UMI-rule flips (C: reports from the copy winning fewer cells, majority
recomputed in the state scored, fl0/fl1_j; G: fg0/fg1_j) and missing added (C: mc_j within the pair, mc_all_j whole unit; G: mg_j
vanished-only and lostc_j), denominator e0; keepmin_j = K6 kept the copy winning fewer cells.
K6-M additions (approved 2026-11-14): MSETS = base K6 (half, 0.05, 2) + K6-M post-step (c, eps), scored as extra columns j >= len(SETTINGS)
(out['k6m'] has the map); mgx_j = G genuine entries changed or vanished where the cross pair conflicted; assignment check of R branches at
the transplant's divergence node by true copy -> results/k6m_assign_<group>.tsv.gz (GITIGNORED) + out['k6m']['assignment'].
Writes results/k6s_<group>.json (aggregates) and results/k6s_units_<group>.tsv.gz (GITIGNORED: clone ids).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/45_k6_synth.py Mouse3
"""
import importlib.util
import json
import os
import sys
import time
from collections import Counter

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k6", os.path.join(HERE, "43_k6_mes.py"))
M = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(M)
TIES, TAUS, WMINS, BIG, EK = M.TIES, M.TAUS, M.WMINS, M.BIG, M.EK
SETTINGS = [(t, tau, w) for t in TIES for w in WMINS for tau in TAUS]
# K6-M (approved 2026-11-14, notes "PROPOSAL (2026-11-14, rewritten): K6-M"): post-step on the base K6 setting; (tie, tau, w_min, c [nats], eps)
M_BASE = ("half", 0.05, 2)
M_CS = [0.0, float(np.log(3)), float(np.log(10))]
M_EPS = [0.02, 0.05]
MSETS = [M_BASE + (c, e) for e in M_EPS for c in M_CS]
ALL = SETTINGS + MSETS
SEED = 13112026 + 45
SIZE_BINS = [(2, 4), (5, 9), (10, 19), (20, 99), (100, 10 ** 9)]
SIZE_LAB = ["2-4", "5-9", "10-19", "20-99", ">=100"]
REC_EDGES = [0, 0.2, 0.4, 0.6, 0.8, 1.0001]
COD_EDGES = [0, 0.1, 0.2, 0.3, 0.5, 1.0001]
AB_EDGES = [0, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0001]
C_PER_CELL, C_MAX = 80, 2000
G_MAX, TAPES_PER_PAIR, GUARD, MIN_COMMON = 500, 20, 0.10, 10
ROWS_PER_BATCH = 2_000_000
SCOLS = [f"S{i}" for i in range(6)]


def sbin(n):
    for i, (lo, hi) in enumerate(SIZE_BINS):
        if lo <= n <= hi:
            return i
    return -1


def ebin(x, edges):
    return int(np.searchsorted(edges, x, side="right") - 1)


def dominant(tups):
    path = []
    cur = tups
    for k in range(6):
        nxt = [t for t in cur if len(t) > k and t[:k] == tuple(path)]
        if not nxt:
            break
        vc = Counter(t[k] for t in nxt)
        path.append(sorted(vc.items(), key=lambda kv: (-kv[1], kv[0]))[0][0])
        cur = nxt
    return tuple(path)


def first_diff(a, b):
    for k in range(min(len(a), len(b))):
        if a[k] != b[k]:
            return k + 1
    return None                                          # identical or one a prefix of the other


def top_rows(df):
    """Index labels of each entry's top molecule: n_UMI desc, depth desc (exact tie -> deeper), key asc."""
    s = df.sort_values(EK + ["n_UMI", "d", "key"], ascending=[True, True, False, False, True])
    return s.drop_duplicates(EK).index


# --------------------------------------------------------------------------------------------- K6 on a batch of units
def k6m_lambda(B, Bm, P, ch_of, pidx_of, conf, selb, px, py):
    """K6-M: for every kept branch at a node with >= 1 called conflict that was itself in no called conflict (R), count x = its cells also
    holding a kept conflict-winner (W), y = its cells also holding a dropped branch (D), with plug-in phi_W = |D cells & W cells| / |D cells|,
    phi_D = same / |W cells|.  Returns {eps: (node, bid, n, x, y, phiW, phiD, Lambda)} with Lambda = ln P(x,y|genuine) - ln P(x,y|copy) [nats]."""
    pnode = P["node"].to_numpy()
    cnodes = np.unique(pnode[conf])
    if not len(cnodes):
        return {e: tuple(np.zeros(0) for _ in range(8)) for e in M_EPS}
    need = np.concatenate([ch_of[nd] for nd in cnodes])
    cell = B["CellID"].astype("category").cat.codes.to_numpy().astype(np.int64)
    nc = int(cell.max()) + 1
    keys = []
    for k in range(6):
        m = Bm[:, k] >= 0
        if m.any():
            bb = Bm[m, k]; mm = np.isin(bb, need)
            keys.append(bb[mm] * nc + cell[m][mm])
    kk = np.unique(np.concatenate(keys))
    kb, kc = kk // nc, kk % nc
    cuts = np.flatnonzero(np.r_[True, kb[1:] != kb[:-1]])
    cells_of = dict(zip(kb[cuts], np.split(kc, cuts[1:])))
    rows = []
    for nd in cnodes:
        bids = ch_of[nd]; pi = pidx_of[nd]; ci = pi[conf[pi]]
        inconf = set(px[ci].tolist()) | set(py[ci].tolist())
        W = [b for b in bids if selb[b] and b in inconf]
        D = [b for b in bids if not selb[b]]
        R = [b for b in bids if selb[b] and b not in inconf]
        if not R or not W or not D:
            continue
        cW = np.unique(np.concatenate([cells_of[b] for b in W])); cD = np.unique(np.concatenate([cells_of[b] for b in D]))
        both = np.intersect1d(cW, cD, assume_unique=True).size
        phiW = min(max(both / cD.size, 1e-3), 1 - 1e-3); phiD = min(max(both / cW.size, 1e-3), 1 - 1e-3)
        for b in R:
            cb = cells_of[b]
            rows.append((nd, b, cb.size, int(np.isin(cb, cW, assume_unique=True).sum()), int(np.isin(cb, cD, assume_unique=True).sum()), phiW, phiD))
    out = {}
    A = np.array(rows, dtype=float) if rows else np.zeros((0, 7))
    for e in M_EPS:
        n, x, y, fW, fD = A[:, 2], A[:, 3], A[:, 4], A[:, 5], A[:, 6]
        lam = (x * np.log(e / fW) + (n - x) * np.log((1 - e) / (1 - fW)) + y * np.log(fD / e) + (n - y) * np.log((1 - fD) / (1 - e)))
        out[e] = (A[:, 0].astype(np.int64), A[:, 1].astype(np.int64), n, x, y, fW, fD, lam)
    return out


def run_batch(B, sets=None):
    sets = ALL if sets is None else sets
    N, Bt, P, Bm = M.build_tree(B)
    bn, bU = Bt["n"].to_numpy(), Bt["U"].to_numpy()
    ch_of = {nd: g.to_numpy() for nd, g in Bt.groupby("node")["bid"]}
    pidx_of = {nd: g.to_numpy() for nd, g in P.groupby("node").groups.items()} if len(P) else {}
    px, py = P["bid_x"].to_numpy(), P["bid_y"].to_numpy()
    gx, gy, tt = (P[c].to_numpy().astype(float) for c in ("gx", "gy", "t"))
    nx_, ny_ = P["n_x"].to_numpy().astype(float), P["n_y"].to_numpy().astype(float)
    pnode = P["node"].to_numpy()
    eid = B.groupby(EK, sort=False).ngroup().to_numpy()
    order = np.lexsort((B["key"].to_numpy(), -B["d"].to_numpy(), -B["n_UMI"].to_numpy(), eid))
    n_ent = int(eid.max() + 1)
    eo = eid[order]; f = np.r_[True, eo[1:] != eo[:-1]]
    base = np.full(n_ent, -1, np.int64); base[eo[f]] = order[f]
    Bm_safe = np.where(Bm < 0, 0, Bm)
    res = {}
    lamR = None
    for st in sets:
        if len(st) == 5:                                                   # K6-M post-step on the base K6 selection
            conf, selb0 = res[M_BASE][0], res[M_BASE][1]
            if lamR is None:
                lamR = k6m_lambda(B, Bm, P, ch_of, pidx_of, conf, selb0, px, py)
            _, rb, _, _, _, _, _, lam = lamR[st[4]]
            selb = selb0.copy(); selb[rb[lam <= st[3]]] = False
            surv = np.all((Bm < 0) | selb[Bm_safe], axis=1)
            so = order[surv[order]]; e2 = eid[so]
            f1 = np.r_[True, e2[1:] != e2[:-1]] if len(e2) else np.zeros(0, bool)
            rep = np.full(n_ent, -1, np.int64); rep[e2[f1]] = so[f1]
            res[st] = (conf, selb, rep, surv)
            continue
        tie, tau, w = st
        h = TIES[tie]
        wyx, wxy = gy + h * tt, gx + h * tt
        conf = ((wyx >= w) & (wyx / nx_ > tau)) | ((wxy >= w) & (wxy / ny_ > tau))
        selb = np.ones(len(Bt), bool)
        for nd in np.unique(pnode[conf]):
            pi = pidx_of[nd]; ci = pi[conf[pi]]
            bids = ch_of[nd]; loc = {b: i for i, b in enumerate(bids)}
            edges = [(loc[px[i]], loc[py[i]]) for i in ci]
            wts = [int(bn[b]) * BIG + int(bU[b]) for b in bids]
            _, ps, _ = M.solve_production(len(bids), edges, wts)
            keep = {bids[i] for i in ps}
            for b in bids:
                if b not in keep:
                    selb[b] = False
        surv = np.all((Bm < 0) | selb[Bm_safe], axis=1)
        so = order[surv[order]]; e2 = eid[so]
        f1 = np.r_[True, e2[1:] != e2[:-1]] if len(e2) else np.zeros(0, bool)
        rep = np.full(n_ent, -1, np.int64); rep[e2[f1]] = so[f1]
        res[st] = (conf, selb, rep, surv)
    nkey = {(c, z, k, p): nd for nd, c, z, k, p in zip(N["node"], N["clone"], N["z"], N["k"], N["parent"])}
    bkey = {(nd, ch): b for b, nd, ch in zip(Bt["bid"], Bt["node"], Bt["child"])}
    pkey = {(a, b): i for i, (a, b) in enumerate(zip(px, py))}
    ent_first = np.full(n_ent, -1, np.int64); ent_first[eid[::-1]] = np.arange(len(eid))[::-1]
    return {"res": res, "lamR": lamR, "Bm": Bm, "bnode": Bt["node"].to_numpy(), "nkey": nkey, "bkey": bkey, "pkey": pkey, "eid": eid, "base": base, "n_ent": n_ent,
            "ent_first": ent_first, "bn": bn, "px": px, "pm": P["m"].to_numpy(), "pgx": gx, "pgy": gy, "pt": tt}


def locate(R, unit_clone, z, H1, H2, L):
    parent = ".".join(H1[:L - 1])
    nd = R["nkey"].get((unit_clone, z, L, parent))
    if nd is None:
        return None
    b1, b2 = R["bkey"].get((nd, H1[L - 1])), R["bkey"].get((nd, H2[L - 1]))
    if b1 is None or b2 is None:
        return None
    return b1, b2, R["pkey"].get((min(b1, b2), max(b1, b2)))


def batches(units, frames):
    cur, n = [], 0
    for u in units:
        cur.append(u); n += len(frames[u])
        if n >= ROWS_PER_BATCH:
            yield cur; cur, n = [], 0
    if cur:
        yield cur


# --------------------------------------------------------------------------------------------- main
def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    km, elig, ndbl = M.load(group, t0)
    km["tup"] = [tuple(r[:d]) for r, d in zip(km[SCOLS].to_numpy(dtype=object), km["d"].to_numpy())]
    tops = km.loc[top_rows(km)]
    tgrp = tops.groupby(["clone", "TargetBC"]).indices
    def tops_of(c, z, S=None):
        ix = tgrp.get((c, z))
        if ix is None:
            return []
        t = tops.iloc[ix]
        if S is not None:
            t = t[t["cap"].isin(S)]
        return list(t["tup"])
    grp = {k: v for k, v in km.groupby(["clone", "TargetBC"]).indices.items()}
    cells_C = km.groupby("clone")["CellID"].nunique()
    ct = km.drop_duplicates(["clone", "TargetBC", "CellID"]).groupby(["clone", "TargetBC"]).size().rename("n").reset_index()
    ct["rec"] = ct["n"] / ct["clone"].map(cells_C)
    rec = {(c, z): r for c, z, r in zip(ct["clone"], ct["TargetBC"], ct["rec"])}
    tapes_of = ct.groupby("clone")["TargetBC"].apply(set).to_dict()
    print(f"[prep] {len(ct):,} clone x tape combos, {time.time() - t0:.0f}s", flush=True)

    # ======================= Test C sampling
    by_clone = {c: g for c, g in ct.groupby("clone")}
    host_by_bin = {i: ct[(ct["n"] >= lo) & (ct["n"] <= hi)][["clone", "TargetBC", "n"]].to_numpy() for i, (lo, hi) in enumerate(SIZE_BINS)}
    quota = {(i, j): 0 for i in range(len(SIZE_BINS)) for j in range(len(REC_EDGES) - 1)}
    triples, seen = [], set()
    for (i, j) in list(quota):
        hosts = host_by_bin[i]
        if not len(hosts):
            continue
        att = 0
        while quota[(i, j)] < C_PER_CELL and att < 20 * C_PER_CELL:
            att += 1
            c, z, n = hosts[rng.integers(len(hosts))]
            g = by_clone[c]
            dn = g[(g["TargetBC"] != z) & (g["rec"] >= REC_EDGES[j]) & (g["rec"] < REC_EDGES[j + 1])]
            if not len(dn):
                continue
            zp = dn["TargetBC"].to_numpy()[rng.integers(len(dn))]
            if (c, z, zp) in seen:
                continue
            seen.add((c, z, zp)); triples.append((c, z, zp)); quota[(i, j)] += 1
    triples = triples[:C_MAX]
    print(f"[C] {len(triples)} transplants sampled; quota filled {sum(v >= C_PER_CELL for v in quota.values())}/{len(quota)} cells, "
          f"{time.time() - t0:.0f}s", flush=True)

    # ======================= Test G sampling
    cap_of = km.drop_duplicates(["clone", "cap", "CellID"])
    clone_caps = cap_of.groupby("clone")["cap"].apply(set).to_dict()
    cells_cap_clone = cap_of.groupby(["clone", "cap"]).size().to_dict()
    cap_tot = km.drop_duplicates(["cap", "CellID"]).groupby("cap").size().to_dict()
    # site-1 consensus per clone x tape (each cell's top molecule, all captures)
    t1 = tops.assign(s1=[t[0] for t in tops["tup"]])
    cc = t1.groupby(["clone", "TargetBC", "s1"]).size().rename("k").reset_index()
    cc["tot"] = cc.groupby(["clone", "TargetBC"])["k"].transform("sum")
    cc = cc[cc["k"] >= 0.5 * cc["tot"]]
    cons = {c: dict(zip(g["TargetBC"], g["s1"])) for c, g in cc.groupby("clone")}
    clones = sorted(clone_caps)
    caps = sorted(cap_tot)
    cap_clones = {cp: [c for c in clones if cp in clone_caps[c]] for cp in caps}
    pair_strata = {}
    pairs, att, seenp = [], 0, set()
    guard_rej = 0
    per_stratum = max(1, G_MAX // 9)
    while len(pairs) < G_MAX and att < 200_000:
        att += 1
        cp = caps[rng.integers(len(caps))]
        cl = cap_clones[cp]
        if len(cl) < 2:
            continue
        a, b = (cl[i] for i in rng.choice(len(cl), 2, replace=False))
        key = tuple(sorted((a, b)))
        if key in seenp:
            continue
        seenp.add(key)
        S = clone_caps[a] & clone_caps[b]
        na = sum(cells_cap_clone.get((a, s), 0) for s in S); nb = sum(cells_cap_clone.get((b, s), 0) for s in S)
        lo_, hi_ = min(na, nb), max(na, nb)
        if lo_ < 2:
            continue
        stv = (min(sbin(lo_), 2), 0 if hi_ < 20 else (1 if hi_ < 100 else 2))
        if pair_strata.get(stv, 0) >= per_stratum:
            continue
        ca, cb = cons.get(a, {}), cons.get(b, {})
        common = set(ca) & set(cb)
        if len(common) < MIN_COMMON + 1:
            continue
        agree = sum(ca[t] == cb[t] for t in common)
        if agree / len(common) > GUARD + 0.05:                         # loose pre-filter; exact per-unit guard below
            guard_rej += 1
            continue
        pairs.append((a, b, S, na, nb, agree, len(common)))
        pair_strata[stv] = pair_strata.get(stv, 0) + 1
    print(f"[G] {len(pairs)} guarded pairs from {att:,} draws (guard rejections {guard_rej}); strata {pair_strata}, "
          f"{time.time() - t0:.0f}s", flush=True)

    # ======================= build unit frames
    keep_cols = ["CellID", "TargetBC", "clone", "d", "n_UMI", "key", "tup"] + SCOLS
    frames, meta = {}, {}
    u = 0
    for (c, z, zp) in triples:
        h = km.iloc[grp[(c, z)]][keep_cols].assign(src=0)
        dnr = km.iloc[grp[(c, zp)]][keep_cols].assign(src=1, TargetBC=z)
        Hh = dominant(tops_of(c, z))
        Hd = dominant(tops_of(c, zp))
        L = first_diff(Hh, Hd)
        f_ = pd.concat([h, dnr], ignore_index=True)
        f_["clone"] = f"C{u}"; f_["CellID"] = f"{u}|" + f_["CellID"]
        # realism (setting-free)
        pc = f_.assign(hh=f_["src"] == 0, hd=f_["src"] == 1).groupby("CellID")[["hh", "hd"]].any()
        co = pc.index[pc["hh"] & pc["hd"]]
        either = int((pc["hh"] | pc["hd"]).sum())
        fc = f_[f_["CellID"].isin(co)]
        ushare = float(fc.loc[fc["src"] == 1, "n_UMI"].sum() / fc["n_UMI"].sum()) if len(fc) else np.nan
        tp = f_.loc[top_rows(f_)]
        nh, nd_ = int(pc["hh"].sum()), int(pc["hd"].sum())
        minor = 1 if nd_ < nh else 0
        r = float((tp["src"] == minor).mean()) if len(tp) else np.nan
        meta[u] = {"test": "C", "clone": c, "z": z, "zp": zp, "unit_clone": f"C{u}", "H1": Hh, "H2": Hd, "L": L,
                   "host_n": int(nh), "host_rec": float(rec[(c, z)]), "donor_rec": float(rec[(c, zp)]), "codet": len(co) / max(either, 1),
                   "umi_share": ushare, "flip_r": r, "donor_depth": float(km.iloc[grp[(c, zp)]]["d"].mean())}
        frames[u] = f_; u += 1
    nC = u
    for (a, b, S, na, nb, agree, ncom) in pairs:
        ca, cb = cons.get(a, {}), cons.get(b, {})
        za, zb = tapes_of.get(a, set()), tapes_of.get(b, set())
        cand = []
        for z in sorted(za & zb):
            A_ = km.iloc[grp[(a, z)]]; B_ = km.iloc[grp[(b, z)]]
            A_ = A_[A_["cap"].isin(S)]; B_ = B_[B_["cap"].isin(S)]
            if A_["CellID"].nunique() >= 2 and B_["CellID"].nunique() >= 2:
                cand.append((z, A_, B_))
        if len(cand) > TAPES_PER_PAIR:
            cand = [cand[i] for i in sorted(rng.choice(len(cand), TAPES_PER_PAIR, replace=False))]
        for z, A_, B_ in cand:
            ag = agree - int(z in ca and z in cb and ca[z] == cb[z]); nco = ncom - int(z in ca and z in cb)
            if nco < MIN_COMMON or ag / nco > GUARD:
                continue
            Ha, Hb = dominant(tops_of(a, z, S)), dominant(tops_of(b, z, S))
            f_ = pd.concat([A_[keep_cols].assign(truth=0), B_[keep_cols].assign(truth=1)], ignore_index=True)
            f_["clone"] = f"G{u}"; f_["CellID"] = f"{u}|" + f_["CellID"]
            capsum = sum(cap_tot[s] for s in S)
            meta[u] = {"test": "G", "A": a, "B": b, "z": z, "unit_clone": f"G{u}", "H1": Ha, "H2": Hb, "L": first_diff(Ha, Hb),
                       "nA": int(A_["CellID"].nunique()), "nB": int(B_["CellID"].nunique()),
                       "abA": sum(cells_cap_clone.get((a, s), 0) for s in S) / capsum,
                       "abB": sum(cells_cap_clone.get((b, s), 0) for s in S) / capsum, "agree": ag / nco, "ncommon": nco}
            frames[u] = f_; u += 1
    print(f"[units] C {nC}, G {u - nC}; rows {sum(len(f) for f in frames.values()):,}, {time.time() - t0:.0f}s", flush=True)

    # ======================= run + score
    rows, arows = [], []
    JB = ALL.index(M_BASE)
    for bu in batches(list(frames), frames):
        B = pd.concat([frames[x].assign(unit=x) for x in bu], ignore_index=True)
        R = run_batch(B)
        eu = B["unit"].to_numpy()[R["ent_first"]]
        ent_idx = pd.Series(np.arange(R["n_ent"])).groupby(eu).indices
        src = B["src"].to_numpy() if "src" in B else None
        truth = B["truth"].to_numpy() if "truth" in B else None
        tupc = B["tup"].to_numpy()
        eidb = R["eid"]
        is0 = (src == 0) if src is not None else np.zeros(len(B), bool)
        is1 = (src == 1) if src is not None else np.zeros(len(B), bool)
        e0 = np.zeros(R["n_ent"], bool); e0[eidb[is0]] = True             # unfiltered: entry holds a host / donor molecule
        if src is not None and R["lamR"] is not None:                      # K6-M assignment check: donor share of each branch's molecules
            Bm_ = R["Bm"]; nb_ = len(R["bn"]); ssum = np.zeros(nb_); scnt = np.zeros(nb_)
            sw = np.nan_to_num(src.astype(float))
            for k in range(6):
                mk = Bm_[:, k] >= 0
                ssum += np.bincount(Bm_[mk, k], weights=sw[mk], minlength=nb_); scnt += np.bincount(Bm_[mk, k], minlength=nb_)
            dsh = ssum / np.maximum(scnt, 1)
            lam_by_node = {e: pd.Series(np.arange(len(v[0]))).groupby(v[0]).indices for e, v in R["lamR"].items()}
        e1 = np.zeros(R["n_ent"], bool); e1[eidb[is1]] = True
        held = {}
        for st in ALL:                                                     # surviving host / donor molecules per entry
            sv = R["res"][st][3]
            a0 = np.zeros(R["n_ent"], bool); a0[eidb[is0 & sv]] = True
            a1 = np.zeros(R["n_ent"], bool); a1[eidb[is1 & sv]] = True
            held[st] = a0 & a1
        f1r = np.zeros(len(B), bool); f2r = np.zeros(len(B), bool)
        for x, rows_x in B.groupby("unit").indices.items():
            m = meta[x]; L = m["L"]
            if not L:
                continue
            p1, p2 = m["H1"][:L], m["H2"][:L]
            f1r[rows_x] = [t[:L] == p1 for t in tupc[rows_x]]
            f2r[rows_x] = [t[:L] == p2 for t in tupc[rows_x]]
        for x in bu:
            m = meta[x]; L = m["L"]
            ents = ent_idx.get(x, np.zeros(0, int))
            loc = locate(R, m["unit_clone"], m["z"], m["H1"], m["H2"], L) if L else None
            row = {"unit": x, **{k: v for k, v in m.items() if k not in ("H1", "H2")}, "scored": loc is not None}
            if loc is None:
                rows.append(row); continue
            b1, b2, pi = loc
            base_r = R["base"][ents]
            # K6-T: synthetic test pair statistics (setting-free); orientation 1 = H1's symbol, 2 = H2's symbol
            row["n1"], row["n2"] = int(R["bn"][b1]), int(R["bn"][b2])
            if pi is not None:
                one_is_x = R["px"][pi] == b1
                row["pm"] = int(R["pm"][pi]); row["pt"] = float(R["pt"][pi])
                row["g1"] = float(R["pgx"][pi] if one_is_x else R["pgy"][pi])   # cells where 1 beats 2
                row["g2"] = float(R["pgy"][pi] if one_is_x else R["pgx"][pi])   # cells where 2 beats 1
            else:
                row["pm"], row["pt"], row["g1"], row["g2"] = 0, 0.0, 0.0, 0.0
            row["ents"] = int(len(ents))
            if m["test"] == "C":
                row["R0"] = int((e0[ents] & e1[ents]).sum())
                bsrc = np.where(base_r >= 0, src[np.where(base_r >= 0, base_r, 0)], -1)
                n_h, n_d = int((bsrc == 0).sum()), int((bsrc == 1).sum())
                minor = 0 if n_h < n_d else 1                                    # tie -> donor counted as minority
                row["minor_src"] = minor; row["f0"] = int((bsrc == minor).sum())
                # K6-E (approved 2026-11-14): UMI-rule flips = reports from the copy winning FEWER cells, majority recomputed in
                # the state scored; denominator = entries with a report before filtering
                row["e0"] = int((base_r >= 0).sum()); row["fl0"] = int(min(n_h, n_d))
                bbC = np.where(base_r >= 0, base_r, 0)
                divC = (base_r >= 0) & (f1r[bbC] | f2r[bbC])                    # baseline report inside the transplanted pair
            if m["test"] == "G":
                tr_e = truth[R["ent_first"][ents]]                # all rows of an entry share a cell, hence a clone
                bb = np.where(base_r >= 0, base_r, 0)
                thruA = (base_r >= 0) & f1r[bb]
                thruB = (base_r >= 0) & f2r[bb]
                row["bs_AB_base"] = float(thruA[tr_e == 1].mean()) if (tr_e == 1).any() else np.nan
                row["bs_BA_base"] = float(thruB[tr_e == 0].mean()) if (tr_e == 0).any() else np.nan
                row["e0"] = int((base_r >= 0).sum())                                # K6-E denominator
                row["fg0"] = int((thruA & (tr_e == 1)).sum() + (thruB & (tr_e == 0)).sum())   # K6-E flips before (UMI rule)
            for j, st in enumerate(ALL):
                conf, selb, rep, _ = R["res"][st]
                k1, k2 = bool(selb[b1]), bool(selb[b2])
                cf = bool(conf[pi]) if pi is not None else False
                rr = rep[ents]
                row[f"conf_{j}"] = cf; row[f"k1_{j}"] = k1; row[f"k2_{j}"] = k2
                has = rr >= 0
                if m["test"] == "C":
                    R1 = int(held[st][ents].sum())
                    caught_out = R1 < 2
                    row[f"R1_{j}"] = R1; row[f"co_{j}"] = caught_out
                    srep = np.where(has, src[np.where(has, rr, 0)], -1)
                    row[f"f1_{j}"] = 0 if caught_out else int((srep == row["minor_src"]).sum())
                    s_rep = src[rr[has]]
                    a0, a1 = int((s_rep == 0).sum()), int((s_rep == 1).sum())
                    row[f"fl1_{j}"] = min(a0, a1)                                # K6-E flips after filtering
                    row[f"mc_all_{j}"] = int(((base_r >= 0) & ~has).sum())      # K6-E missing added, whole unit
                    row[f"mc_{j}"] = int((divC & ~has).sum())                   # ... restricted to the transplanted pair
                    row[f"keepmin_{j}"] = bool(k1 != k2 and (0 if k1 else 1) == minor and n_h != n_d)
                    if k1 != k2:
                        lose = 1 if k1 else 0                     # k1 = host kept => donor (1) lost
                        row[f"lose_rep_{j}"] = float((s_rep == lose).mean()) if has.any() else np.nan
                    else:
                        row[f"lose_rep_{j}"] = float(min((s_rep == 0).mean(), (s_rep == 1).mean())) if has.any() else np.nan
                else:
                    r0 = np.where(has, rr, 0)
                    tA = has & f1r[r0]
                    tB = has & f2r[r0]
                    row[f"bs_AB_{j}"] = float(tA[tr_e == 1].mean()) if (tr_e == 1).any() else np.nan
                    row[f"bs_BA_{j}"] = float(tB[tr_e == 0].mean()) if (tr_e == 0).any() else np.nan
                    # genuine entries lost: owner cells whose baseline went through a dropped dominant symbol and changed / vanished
                    lost = 0
                    for keep_, thr, owner in ((k1, thruA, 0), (k2, thruB, 1)):
                        if not keep_:
                            lost += int(((tr_e == owner) & thr & (rr != base_r)).sum())
                    row[f"lost_{j}"] = lost / max(len(ents), 1)
                    row[f"lostc_{j}"] = lost if cf else 0                       # K6-T cost: only where the cross pair was a conflict
                    row[f"fg1_{j}"] = int((tA & (tr_e == 1)).sum() + (tB & (tr_e == 0)).sum())   # K6-E flips after
                    mg = 0
                    for keep_, thr, owner in ((k1, thruA, 0), (k2, thruB, 1)):
                        if not keep_:
                            mg += int(((tr_e == owner) & thr & ~has).sum())
                    row[f"mg_{j}"] = mg if cf else 0                            # K6-E: vanished-only part of lostc
                    flipb = (thruA & (tr_e == 1)) | (thruB & (tr_e == 0))
                    row[f"mgx_{j}"] = int(((base_r >= 0) & ~flipb & (rr != base_r)).sum()) if cf else 0   # K6-M: any genuine entry changed/vanished
            if m["test"] == "C" and R["lamR"] is not None and row[f"k1_{JB}"] != row[f"k2_{JB}"]:
                lose = 1 if row[f"k1_{JB}"] else 0
                nd = R["bnode"][b1]
                for e in M_EPS:
                    v = R["lamR"][e]
                    for i in lam_by_node[e].get(nd, []):
                        b = v[1][i]; sh = dsh[b] if lose == 1 else 1 - dsh[b]
                        cls = "lose" if sh >= 0.8 else ("keep" if sh <= 0.2 else "mixed")
                        for c in M_CS:
                            arows.append((x, m["clone"], e, c, cls, int(v[2][i]), bool(v[7][i] <= c), int(v[3][i]), int(v[4][i]), float(v[7][i])))
            rows.append(row)
        print(f"[batch] {len(bu)} units, {len(B):,} rows done, {time.time() - t0:.0f}s", flush=True)
    U = pd.DataFrame(rows)

    # ======================= aggregate
    out = {"group": group, "doublets_removed": ndbl, "settings": [list(map(str, s)) for s in SETTINGS]}
    Adf = pd.DataFrame(arows, columns=["unit", "clone", "eps", "c", "copy", "n", "dropped", "x", "y", "Lambda"])
    Adf.to_csv(os.path.join(RES, f"k6m_assign_{group}.tsv.gz"), sep="\t", index=False)
    asg = []
    nbin = pd.cut(Adf["n"], [0, 1, 2, 4, 9, 10 ** 9], labels=["1", "2", "3-4", "5-9", ">=10"]) if len(Adf) else None
    if len(Adf):
        for (e, c, cp, nb), g in Adf.assign(nb=nbin).groupby(["eps", "c", "copy", "nb"], observed=True):
            asg.append({"eps": e, "c": c, "copy": cp, "n_bin": str(nb), "branches": int(len(g)), "dropped_share": float(g["dropped"].mean()),
                        "cells": int(g["n"].sum())})
    chk = Adf[(Adf["eps"] == 0.02) & (Adf["c"] == 0.0) & (Adf["n"] >= 3)] if len(Adf) else Adf
    dl = float(chk.loc[chk["copy"] == "lose", "dropped"].mean()) if len(chk) and (chk["copy"] == "lose").any() else None
    dk = float(chk.loc[chk["copy"] == "keep", "dropped"].mean()) if len(chk) and (chk["copy"] == "keep").any() else None
    out["k6m"] = {"msettings": [list(map(str, s)) for s in MSETS], "j_offset": len(SETTINGS), "base_j": JB, "assignment": asg,
                  "abandon_check": {"drop_rate_losing_n_ge3": dl, "drop_rate_kept_n_ge3": dk,
                                    "n_losing": int((chk["copy"] == "lose").sum()) if len(chk) else 0,
                                    "n_kept": int((chk["copy"] == "keep").sum()) if len(chk) else 0,
                                    "ABANDON": bool(dl is not None and dk is not None and dl <= dk)}}
    C = U[(U["test"] == "C")]
    Cs = C[C["scored"]]
    real = Cs[(Cs["host_n"] >= 20) & (Cs["host_rec"] >= 0.5) & (Cs["donor_rec"] >= 0.5)]
    out["realism"] = {
        "transplants": int(len(C)), "scored": int(len(Cs)), "no_divergence_or_unlocated": int(len(C) - len(Cs)),
        "codet_quartiles": Cs["codet"].quantile([.25, .5, .75]).round(3).tolist() if len(Cs) else None,
        "k4_shaped_n": int(len(real)),
        "k4_shaped_umi_share_median": float(real["umi_share"].median()) if len(real) else None,
        "k4_shaped_flip_r_median": float(real["flip_r"].median()) if len(real) else None,
        "k4_shaped_codet_median": float(real["codet"].median()) if len(real) else None,
        "all_umi_share_median": float(Cs["umi_share"].median()) if len(Cs) else None,
        "all_flip_r_median": float(Cs["flip_r"].median()) if len(Cs) else None,
        "reference_K4": "r 0.36-0.45, UMI share (phi_hat) 0.45-0.51"}
    rr_ = out["realism"]
    rr_["ABANDON"] = bool(len(real) > 0 and not (0.25 <= rr_["k4_shaped_flip_r_median"] <= 0.55 and
                                                 0.3 <= rr_["k4_shaped_umi_share_median"] <= 0.7))
    G = U[(U["test"] == "G")]
    Gs = G[G["scored"]]
    out["G_pairs"] = int(len(pairs)); out["G_units"] = int(len(G)); out["G_scored"] = int(len(Gs))
    out["G_agree_quartiles"] = G["agree"].quantile([.25, .5, .75, 1.0]).round(3).tolist() if len(G) else None
    out["ABANDON_G_pairs_lt_50"] = bool(len(pairs) < 50)
    per = []
    for j, st in enumerate(SETTINGS):
        r = {"tie": st[0], "tau": st[1], "w_min": st[2]}
        if len(Cs):
            caught = Cs[f"k1_{j}"] != Cs[f"k2_{j}"]
            r["Se"] = float(caught.mean())
            r["Se_by_host_size"] = {SIZE_LAB[i]: [float(caught[Cs["host_n"].map(sbin) == i].mean()) if (Cs["host_n"].map(sbin) == i).any() else None,
                                                  int((Cs["host_n"].map(sbin) == i).sum())] for i in range(len(SIZE_BINS))}
            cb = Cs["codet"].map(lambda v: ebin(v, COD_EDGES))
            r["Se_by_codet"] = {f"{COD_EDGES[i]}-{min(COD_EDGES[i + 1], 1)}": [float(caught[cb == i].mean()) if (cb == i).any() else None, int((cb == i).sum())]
                                for i in range(len(COD_EDGES) - 1)}
            rb = Cs["donor_rec"].map(lambda v: ebin(v, REC_EDGES))
            r["Se_by_donor_rec"] = {f"{REC_EDGES[i]}-{min(REC_EDGES[i + 1], 1)}": [float(caught[rb == i].mean()) if (rb == i).any() else None, int((rb == i).sum())]
                                    for i in range(len(REC_EDGES) - 1)}
            r["Se_k4_shaped"] = float((real[f"k1_{j}"] != real[f"k2_{j}"]).mean()) if len(real) else None
            r["conflict_rate_C"] = float(Cs[f"conf_{j}"].mean())
            r["donor_won_share"] = float((Cs.loc[caught, f"k2_{j}"]).mean()) if caught.any() else None
            r["neither_kept"] = int((~Cs[f"k1_{j}"] & ~Cs[f"k2_{j}"]).sum())
            r["losing_source_reported_mean"] = float(Cs[f"lose_rep_{j}"].mean())
            co = Cs[f"co_{j}"].astype(bool)
            r["Se_out"] = float(co.mean())
            r["Se_out_k4_shaped"] = float(real[f"co_{j}"].astype(bool).mean()) if len(real) else None
            r["flip_prevented"] = float(1 - Cs[f"f1_{j}"].sum() / Cs["f0"].sum()) if Cs["f0"].sum() else None
            r["flip_prevented_k4_shaped"] = float(1 - real[f"f1_{j}"].sum() / real["f0"].sum()) if len(real) and real["f0"].sum() else None
        if len(Gs):
            fcv = Gs[f"conf_{j}"]
            r["FC"] = float(fcv.mean())
            sm = Gs[["nA", "nB"]].min(axis=1).map(sbin); lg = Gs[["nA", "nB"]].max(axis=1)
            lgb = np.where(lg < 20, "<20", np.where(lg < 100, "20-99", ">=100"))
            r["FC_by_sizes"] = {f"{SIZE_LAB[i]}|{l}": [float(fcv[(sm == i) & (lgb == l)].mean()), int(((sm == i) & (lgb == l)).sum())]
                                for i in range(len(SIZE_BINS)) for l in ("<20", "20-99", ">=100") if ((sm == i) & (lgb == l)).any()}
            r["FC_small_lt20"] = float(fcv[Gs[["nA", "nB"]].max(axis=1) < 20].mean()) if (Gs[["nA", "nB"]].max(axis=1) < 20).any() else None
            r["FC_any_ge20"] = float(fcv[Gs[["nA", "nB"]].max(axis=1) >= 20].mean()) if (Gs[["nA", "nB"]].max(axis=1) >= 20).any() else None
            r["genuine_dominant_dropped"] = float((~Gs[f"k1_{j}"] | ~Gs[f"k2_{j}"]).mean())
            r["genuine_entries_lost_mean_pct"] = float(100 * Gs[f"lost_{j}"].mean())
            ge = Gs[["nA", "nB"]].max(axis=1) >= 20
            r["genuine_deleted_pct"] = float(100 * Gs[f"lostc_{j}"].sum() / Gs["ents"].sum())
            r["genuine_deleted_pct_ge20"] = float(100 * Gs.loc[ge, f"lostc_{j}"].sum() / Gs.loc[ge, "ents"].sum()) if ge.any() else None
            # blind spot, both directions, by donor abundance
            bs = pd.concat([pd.DataFrame({"bs": Gs[f"bs_AB_{j}"], "base": Gs["bs_AB_base"], "ab": Gs["abA"], "n": Gs["nB"]}),
                            pd.DataFrame({"bs": Gs[f"bs_BA_{j}"], "base": Gs["bs_BA_base"], "ab": Gs["abB"], "n": Gs["nA"]})])
            bs = bs.dropna()
            ab = bs["ab"].map(lambda v: ebin(v, AB_EDGES))
            r["BS_pct"] = float(100 * np.average(bs["bs"], weights=bs["n"])) if len(bs) else None
            r["BS_base_pct"] = float(100 * np.average(bs["base"], weights=bs["n"])) if len(bs) else None
            r["BS_by_donor_abundance"] = {f"{AB_EDGES[i]}-{min(AB_EDGES[i + 1], 1)}": [float(100 * np.average(bs["bs"][ab == i], weights=bs["n"][ab == i])), int((ab == i).sum())]
                                          for i in range(len(AB_EDGES) - 1) if (ab == i).any()}
        per.append(r)
    out["per_setting"] = per
    # K6-T stop check (mice): outcome vs dominant-symbol K4-shaped Se must agree within 0.05
    dif = [abs(r["Se_out_k4_shaped"] - r["Se_k4_shaped"]) for r in per if r.get("Se_out_k4_shaped") is not None and r.get("Se_k4_shaped") is not None]
    out["outcome_vs_dominant_k4_maxdiff"] = float(max(dif)) if dif else None
    out["STOP_outcome_check"] = bool(group.startswith("Mouse") and dif and max(dif) > 0.05)
    out["runtime_s"] = time.time() - t0
    U.to_csv(os.path.join(RES, f"k6s_units_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k6s_{group}.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != "per_setting"}, indent=1, default=float))
    for r in per:
        if r["tie"] == "half" and r["tau"] == 0.1:
            print(json.dumps(r, default=float))


if __name__ == "__main__":
    main(sys.argv[1])
