"""Q0 K6 (approved by Justin 2026-11-12; notes/q0_draft.md "PROPOSAL (2026-11-12): K6" + the 2026-11-12 decisions block):
the mutually-exclusive-set (MES) rule over a 24-setting grid, with a clique-search cross-check of the solver.
(Numbered 43, not 41 as proposed: 41/42 were already taken by the doublet scripts.)

Input (as src/35): src/28 build_entries kept molecules (parse-clean, edited, n_UMI >= 2, omega >= 0.95, prefix rule keeps the
deeper, 1-nt variant collapse); doublet cells (f' >= 0.3, src/31 definition) removed; clones (ClonalBC) with >= 2 cells on the
tape.  Unit = clone C x tape z x parent node P (inserts at sites 1..k-1), k = 1..6.
  U_{A,c} = sum of UMIs of cell c's kept molecules under P with insert A at site k;  n_A = #cells with U_{A,c} > 0.
  w_{B|A} = sum_{c: U_A>0} [U_B > U_A] + h [U_B = U_A],  h = 0 ('gt'), 1/2 ('half'), 1 ('ge');  p_{B|A} = w_{B|A} / n_A.
  Direction A->B conflicts iff w_{B|A} >= w_min and p_{B|A} > tau.  MEP iff neither direction conflicts (an untested
  direction, w < w_min, counts as exclusive).  MES = clique of the MEP graph; S* = argmax sum_{i in S} n_i.
  Tie-break inside the solver (disclosed, not in the proposal): composite weight n_i * 1e9 + (branch UMIs), so equal coverage
  prefers more UMIs.
Key fact used for speed: once a node is reached, the molecules under it are exactly ALL molecules with that prefix (every one
passed the same selected ancestors), so pair statistics are computed once on the full prefix tree; each setting only
recomputes conflict flags, the solve, and reachability.
Solvers (must agree on every node): (i) production = connected pieces of the conflict graph, exact branching MWIS;
(ii) check = all maximal cliques of the MEP graph (networkx find_cliques), max composite weight and max union coverage;
cap 1e5 cliques per node -> networkx max_weight_clique; (iii) brute force on the whole node if <= 15 symbols, else on
pieces <= 15.  Plus a self-test on random graphs before the data.
Reporting: a cell holding two surviving molecules reports the higher n_UMI; exact tie -> deeper (Justin 2026-11-12);
then the lexicographic key.  No edit table is written.
Added 2026-11-13 (statistics only, algorithm unchanged): blind-spot monitor + w_min stability.
Writes results/k6_<group>.json (aggregates) and results/k6_pairs_<group>.tsv.gz (GITIGNORED: clone, tape, prefixes).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/43_k6_mes.py Mouse3
"""
import importlib.util
import itertools
import json
import os
import sys
import time

import networkx as nx
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k3d", os.path.join(HERE, "28_k3_describe.py"))
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)
SITES, EK = D.SITES, D.EK
CUT, MINC_DBL = 0.3, 20                       # doublet rule exactly as src/31/35
TIES = {"gt": 0.0, "half": 0.5, "ge": 1.0}
TAUS = [0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]   # 0.01/0.02 added 2026-11-14 (K6-E grid edge, Justin); 0.05-0.50 = K6-T grid, 0.05-0.20 = the original K6 grid
WMINS = [2, 3]
BIG = 10 ** 9
CLIQUE_CAP, BRUTE_MAX = 100_000, 15
NODE_BINS = [(2, 4), (5, 9), (10, 19), (20, 99), (100, 10 ** 9)]
SB = np.linspace(0, 1, 41)
SEED = 12112026 + 43


# ----------------------------------------------------------------------------------------------------------- solvers
def pieces_of(nv, edges):
    adj = [set() for _ in range(nv)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    seen, out = [False] * nv, []
    for s in range(nv):
        if seen[s]:
            continue
        comp, st = [], [s]; seen[s] = True
        while st:
            v = st.pop(); comp.append(v)
            for u in adj[v]:
                if not seen[u]:
                    seen[u] = True; st.append(u)
        out.append(sorted(comp))
    return out, adj


def better(a, b):
    """(weight, frozenset) comparison with a deterministic tie-break (lexicographically smaller sorted index tuple)."""
    if a[0] != b[0]:
        return a[0] > b[0]
    return tuple(sorted(a[1])) < tuple(sorted(b[1]))


def mwis_branch(verts, adj, w, memo):
    if not verts:
        return 0, frozenset()
    if verts in memo:
        return memo[verts]
    deg = {v: len(adj[v] & verts) for v in verts}
    iso = frozenset(v for v, dg in deg.items() if dg == 0)
    if iso:
        rw, rs = mwis_branch(verts - iso, adj, w, memo)
        res = (rw + sum(w[v] for v in iso), rs | iso)
        memo[verts] = res
        return res
    v = max(verts, key=lambda x: (deg[x], -x))
    iw, is_ = mwis_branch(verts - {v} - adj[v], adj, w, memo)
    take = (iw + w[v], is_ | {v})
    skip = mwis_branch(verts - {v}, adj, w, memo)
    res = take if better(take, skip) else skip
    memo[verts] = res
    return res


def solve_production(nv, edges, w):
    pcs, adj = pieces_of(nv, edges)
    tot, sel = 0, set()
    for p in pcs:
        if len(p) == 1:
            tot += w[p[0]]; sel.add(p[0]); continue
        pw, ps = mwis_branch(frozenset(p), adj, w, {})
        tot += pw; sel |= ps
    return tot, frozenset(sel), pcs


def solve_clique(nv, edges, w, cells):
    """Maximal cliques of the MEP graph (complement of the conflict graph)."""
    G = nx.complete_graph(nv)
    G.remove_edges_from(edges)
    best, bestu, ncl, capped = (-1, frozenset()), (-1, -1, frozenset()), 0, False
    for cl in nx.find_cliques(G):
        ncl += 1
        if ncl > CLIQUE_CAP:
            capped = True
            break
        fs = frozenset(cl)
        cand = (sum(w[i] for i in cl), fs)
        if better(cand, best):
            best = cand
        cov = len(set().union(*(cells[i] for i in cl)))
        if (cov, cand[0]) > bestu[:2]:
            bestu = (cov, cand[0], fs)
    if capped:
        for i in range(nv):
            G.nodes[i]["w"] = int(w[i])
        cl, wt = nx.max_weight_clique(G, weight="w")
        best, bestu = (int(wt), frozenset(cl)), (None, None, None)
    return best, bestu, ncl, capped


def brute_set(vs, edges, w):
    """Exact max-weight independent set of the conflict graph restricted to vertex list vs (len <= BRUTE_MAX)."""
    pos = {v: i for i, v in enumerate(vs)}
    em = [(1 << pos[a]) | (1 << pos[b]) for a, b in edges if a in pos and b in pos]
    masks = np.arange(1 << len(vs), dtype=np.int64)
    ok = np.ones(len(masks), bool)
    for e in em:
        ok &= (masks & e) != e
    W = np.zeros(len(masks), dtype=np.int64)
    for i, v in enumerate(vs):
        W = W + np.where((masks >> i) & 1, np.int64(w[v]), np.int64(0))
    W = np.where(ok, W, -1)
    return int(max(W))


def solve_brute(nv, edges, w, pcs):
    if nv <= BRUTE_MAX:
        return brute_set(list(range(nv)), edges, w), 0
    tot, unchecked = 0, 0
    for p in pcs:
        if len(p) > BRUTE_MAX:
            unchecked += 1
            continue
        tot += brute_set(p, edges, w)
    return (tot if unchecked == 0 else None), unchecked


def selftest(rng, n_graphs=3000):
    bad = 0
    for _ in range(n_graphs):
        nv = int(rng.integers(2, 13))
        dens = rng.uniform(0.05, 0.8)
        edges = [(a, b) for a, b in itertools.combinations(range(nv), 2) if rng.random() < dens]
        w = [int(x) for x in rng.integers(1, 6, nv) * BIG + rng.integers(0, 3, nv)]
        cells = [set(rng.choice(30, size=int(rng.integers(1, 8)), replace=False).tolist()) for _ in range(nv)]
        pw, ps, pcs = solve_production(nv, edges, w)
        (cw, cs), _, _, _ = solve_clique(nv, edges, w, cells)
        bw, _ = solve_brute(nv, edges, w, pcs)
        indep = not any(a in ps and b in ps for a, b in edges)
        if not (pw == cw == bw and indep):
            bad += 1
    return {"graphs": n_graphs, "disagreements": bad}


# ----------------------------------------------------------------------------------------------------------- input
def load(group, t0):
    E = D.build_entries(group, t0)
    ent, kept, Smol = E["ent"], E["kept"], E["Smol"]
    e0 = ent.copy()
    e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    e0.loc[e0["clone"] == "__none__", "n_C"] = 0
    car = e0[(e0["n_C"] >= MINC_DBL) & e0["fork"].notna()]
    mode = (car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    mode = mode[mode["k"] >= 3].rename(columns={"fork": "F0"})
    e0 = e0.merge(mode[["clone", "TargetBC", "F0"]], on=["clone", "TargetBC"], how="left")
    e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F0"])
    pc = e0.groupby("CellID").agg(n=("Y", "size"), yf=("foreign", "sum"))
    dbl = set(pc.index[(pc["yf"] / pc["n"]) >= CUT])
    ent = ent[~ent["CellID"].isin(dbl) & (ent["clone"] != "__none__")].reset_index(drop=True)
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    elig = ent[ent["n_C"] >= 2][EK + ["clone", "U", "n_C"]].reset_index(drop=True)
    km = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d", "n_UMI", "key"]].merge(elig, on=EK)
    Sk = Smol[km["mid"].to_numpy()]
    for i in range(6):
        km[f"S{i}"] = Sk[:, i]
    # blind-spot monitor (2026-11-13 re-proposal): number of distinct LABELLED clones in the same capture holding a kept molecule
    # with the same full insert sequence on the same tape (all clone sizes, doublets removed; unlabelled cells excluded)
    def seqs(S):
        return np.array([".".join(x for x in r if x != "") for r in S], dtype=object)
    al = kept[~kept["CellID"].isin(dbl)][EK + ["mid"]].copy()
    al["clone"] = al["CellID"].map(E["clone"]).fillna("__none__")
    al = al[al["clone"] != "__none__"]
    al["cap"] = al["CellID"].str.split("-1_", n=1).str[1]
    al["seq"] = seqs(Smol[al["mid"].to_numpy()])
    ncl = al.drop_duplicates(["cap", "TargetBC", "seq", "clone"]).groupby(["cap", "TargetBC", "seq"]).size().rename("n_clones_seq")
    km["cap"] = km["CellID"].str.split("-1_", n=1).str[1]
    km["seq"] = seqs(Sk)
    km = km.join(ncl, on=["cap", "TargetBC", "seq"])
    km["foreign"] = km["n_clones_seq"].fillna(1).to_numpy() >= 2          # own clone always counted once
    print(f"[input] {group}: {len(dbl):,} doublets removed; {len(elig):,} entries in clones >= 2 cells; "
          f"{len(km):,} molecules; foreign full-sequence match {100 * km['foreign'].mean():.2f}% of molecules; "
          f"{time.time() - t0:.0f}s", flush=True)
    return km.reset_index(drop=True), elig, len(dbl)


def build_tree(km):
    """Full prefix tree: node table, branch table, pair table, molecule x level branch-id matrix."""
    nm = len(km)
    cell = km["CellID"].astype("category").cat.codes.to_numpy().astype(np.int64)
    clone, z = km["clone"].to_numpy(dtype=object), km["TargetBC"].to_numpy(dtype=object)
    S = [km[f"S{i}"].to_numpy(dtype=object) for i in range(6)]
    d, u = km["d"].to_numpy(), km["n_UMI"].to_numpy().astype(np.int64)
    par = np.full(nm, "", dtype=object)
    Bm = np.full((nm, 6), -1, dtype=np.int64)
    nodes, branches, pairs = [], [], []
    noff = boff = 0
    for k in range(1, 7):
        idx = np.where(d >= k)[0]
        if not len(idx):
            break
        df = pd.DataFrame({"clone": clone[idx], "z": z[idx], "parent": par[idx], "child": S[k - 1][idx],
                           "cell": cell[idx], "u": u[idx], "row": idx})
        df["node"] = df.groupby(["clone", "z", "parent"], sort=False).ngroup().to_numpy() + noff
        df["bid"] = df.groupby(["node", "child"], sort=False).ngroup().to_numpy() + boff
        Bm[idx, k - 1] = df["bid"].to_numpy()
        bc = df.groupby(["node", "bid", "cell"], sort=False)["u"].sum().reset_index()
        bc["umax"] = bc.groupby(["node", "cell"])["u"].transform("max")
        bc["own"] = bc["u"] == bc["umax"]
        bt = bc.groupby("bid").agg(node=("node", "first"), n=("cell", "size"), U=("u", "sum"),
                                   own_share=("own", "mean")).reset_index()
        bt = bt.merge(df.drop_duplicates("bid")[["bid", "child"]], on="bid")
        bt["k"] = k
        nt = df.drop_duplicates("node")[["node", "clone", "z", "parent"]].copy()
        nt["k"] = k
        nt = nt.merge(bt.groupby("node").size().rename("nchild").reset_index(), on="node")
        nt = nt.merge(bc.groupby("node")["cell"].nunique().rename("ncell").reset_index(), on="node")
        nt["anc_row"] = df.drop_duplicates("node")["row"].to_numpy()
        # co-occurring sibling pairs
        bc["nb"] = bc.groupby(["node", "cell"])["bid"].transform("size")
        mm = bc[bc["nb"] >= 2][["node", "cell", "bid", "u"]]
        if len(mm):
            pr = mm.merge(mm, on=["node", "cell"], suffixes=("_x", "_y"))
            pr = pr[pr["bid_x"] < pr["bid_y"]]
            pr["gx"] = pr["u_x"] > pr["u_y"]; pr["gy"] = pr["u_y"] > pr["u_x"]; pr["t"] = pr["u_x"] == pr["u_y"]
            pa = pr.groupby(["node", "bid_x", "bid_y"]).agg(m=("cell", "size"), gx=("gx", "sum"), gy=("gy", "sum"),
                                                          t=("t", "sum")).reset_index()
            pairs.append(pa)
        nodes.append(nt); branches.append(bt)
        noff += len(nt); boff += len(bt)
        par = np.where(d >= k, np.where(par == "", S[k - 1], par + "." + S[k - 1]), par)
    N = pd.concat(nodes, ignore_index=True).sort_values("node").reset_index(drop=True)
    Bt = pd.concat(branches, ignore_index=True).sort_values("bid").reset_index(drop=True)
    P = pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame(columns=["node", "bid_x", "bid_y", "m", "gx", "gy", "t"])
    P = P.merge(Bt[["bid", "n"]].rename(columns={"bid": "bid_x", "n": "n_x"}), on="bid_x")
    P = P.merge(Bt[["bid", "n"]].rename(columns={"bid": "bid_y", "n": "n_y"}), on="bid_y")
    P = P.sort_values(["node", "bid_x", "bid_y"]).reset_index(drop=True)
    assert (N["node"].to_numpy() == np.arange(len(N))).all() and (Bt["bid"].to_numpy() == np.arange(len(Bt))).all()
    return N, Bt, P, Bm


# ----------------------------------------------------------------------------------------------------------- main
def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    st = selftest(rng)
    print(f"[selftest] {st}", flush=True)
    if st["disagreements"]:
        raise SystemExit("solver self-test failed -- stop")
    km, elig, ndbl = load(group, t0)
    N, Bt, P, Bm = build_tree(km)
    print(f"[tree] {len(N):,} nodes ({int((N['nchild'] >= 2).sum()):,} with >= 2 children), {len(Bt):,} branches, "
          f"{len(P):,} co-occurring sibling pairs, {time.time() - t0:.0f}s", flush=True)

    # node / branch helpers
    nchild = N["nchild"].to_numpy()
    k_node = N["k"].to_numpy()
    anc = Bm[N["anc_row"].to_numpy()]                       # row's branch ids; node at level k uses columns < k-1
    anc_safe = np.where(anc < 0, 0, anc)
    anc_mask = (np.arange(6)[None, :] >= (k_node[:, None] - 1)) | (anc < 0)   # True = column not an ancestor
    nC_map = elig.drop_duplicates(["clone", "TargetBC"]).set_index(["clone", "TargetBC"])["n_C"]
    N["n_C"] = nC_map.reindex(pd.MultiIndex.from_arrays([N["clone"], N["z"]])).to_numpy()
    N["stratum"] = np.where(N["n_C"] >= 20, ">=20", "2-19")
    bn, bU = Bt["n"].to_numpy(), Bt["U"].to_numpy()
    bnode = Bt["node"].to_numpy()
    lone_b = (bn == 1) & (nchild[bnode] >= 2)
    # blind-spot candidate branch: the cell is alone, at a node of >= 10 cells whose dominant sibling holds >= 90% of them
    ncell_node = N["ncell"].to_numpy()
    nmax_node = Bt.groupby("node")["n"].max().reindex(range(len(N))).to_numpy()
    cand_b = (bn == 1) & (ncell_node[bnode] >= 10) & (nmax_node[bnode] >= 0.9 * ncell_node[bnode])
    ch_of = {nd: g.to_numpy() for nd, g in Bt.groupby("node")["bid"]}
    pidx_of = {nd: g.to_numpy() for nd, g in P.groupby("node").groups.items()} if len(P) else {}
    # cell sets per branch (for union coverage), only for nodes that ever need solving -- built lazily
    cellcode = km["CellID"].astype("category").cat.codes.to_numpy()
    _bc = pd.DataFrame({"bid": Bm.ravel(), "cell": np.repeat(cellcode, 6)})
    _bc = _bc[_bc["bid"] >= 0].drop_duplicates()
    _bc = _bc[lone_b[_bc["bid"].to_numpy()] | (nchild[bnode[_bc["bid"].to_numpy()]] >= 2)]
    bid_cells = {b: set(g.tolist()) for b, g in _bc.groupby("bid")["cell"]}
    del _bc

    def cells_of(b):
        return bid_cells.get(b, set())

    # molecule order for reporting: n_UMI desc, depth desc (exact tie -> deeper), key asc
    km["eid"] = km.groupby(EK, sort=False).ngroup()
    order = np.lexsort((km["key"].to_numpy(), -km["d"].to_numpy(), -km["n_UMI"].to_numpy(), km["eid"].to_numpy()))
    eid_o = km["eid"].to_numpy()[order]
    first = np.r_[True, eid_o[1:] != eid_o[:-1]]
    n_ent = int(km["eid"].max() + 1)
    base_mid = np.full(n_ent, -1, np.int64); base_mid[eid_o[first]] = order[first]
    ent_stratum = (km.groupby("eid")["n_C"].first().reindex(range(n_ent)).to_numpy() >= 20)
    ent_U = km.groupby("eid")["U"].first().reindex(range(n_ent)).to_numpy()
    Bm_safe = np.where(Bm < 0, 0, Bm)
    mol_lone = np.any(lone_b[Bm_safe] & (Bm >= 0), axis=1)
    mol_lone_lvl = np.where(mol_lone, np.argmax(lone_b[Bm_safe] & (Bm >= 0), axis=1) + 1, 0)
    _cm = cand_b[Bm_safe] & (Bm >= 0)
    mol_cand = _cm.any(axis=1)
    mol_cand_lvl = np.where(mol_cand, np.argmax(_cm, axis=1) + 1, 0)
    mol_d = km["d"].to_numpy()
    mol_foreign = km["foreign"].to_numpy()

    # pair-level arrays
    px, py = P["bid_x"].to_numpy(), P["bid_y"].to_numpy()
    m, gx, gy, tt = (P[c].to_numpy().astype(float) for c in ("m", "gx", "gy", "t"))
    nx_, ny_ = P["n_x"].to_numpy().astype(float), P["n_y"].to_numpy().astype(float)
    pnode = P["node"].to_numpy()
    own_x, own_y = Bt["own_share"].to_numpy()[px], Bt["own_share"].to_numpy()[py]
    psi_max = np.maximum(m / nx_, m / ny_)
    pstrat = N["stratum"].to_numpy()[pnode]
    pncell = N["ncell"].to_numpy()[pnode]

    # K4 high-band forks
    k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{group}.tsv.gz"), sep="\t", usecols=["clone", "TargetBC", "band", "F"],
                     keep_default_na=False)
    k4 = k4[k4["band"] == "high"].reset_index(drop=True)
    nkey = {(c, zz, kk, pp): nd for nd, c, zz, kk, pp in zip(N["node"], N["clone"], N["z"], N["k"], N["parent"])}
    bkey = {(nd, ch): b for b, nd, ch in zip(Bt["bid"], Bt["node"], Bt["child"])}
    pkey = {(a, b): i for i, (a, b) in enumerate(zip(px, py))}
    k4_node, k4_pair, k4_status0 = [], [], []
    for r in k4.itertuples(index=False):
        dd, pp, ab = r.F.split("|"); a, b = ab.split("/")
        nd = nkey.get((r.clone, r.TargetBC, int(dd) + 1, pp))
        if nd is None:
            k4_node.append(-1); k4_pair.append(-1); k4_status0.append("node absent"); continue
        ba, bb = bkey.get((nd, a)), bkey.get((nd, b))
        if ba is None or bb is None:
            k4_node.append(nd); k4_pair.append(-1); k4_status0.append("branch absent"); continue
        k4_node.append(nd); k4_pair.append(pkey.get((min(ba, bb), max(ba, bb)), -1))
        k4_status0.append("ok" if k4_pair[-1] >= 0 else "never co-detected")
    k4_node, k4_pair = np.array(k4_node), np.array(k4_pair)
    print(f"[K4] {len(k4)} high-band forks; status {pd.Series(k4_status0).value_counts().to_dict()}", flush=True)

    # ---- grid
    cache, timing = {}, {"production": 0.0, "clique": 0.0, "brute": 0.0}
    chk = {"problems": 0, "pieces": 0, "max_piece": 0, "pieces_gt15": 0, "agree_n": 0, "agree_composite": 0,
           "same_set": 0, "diff_set_tie": 0, "brute_checked": 0, "brute_agree": 0, "brute_unchecked_pieces": 0,
           "clique_capped": 0, "max_cliques_node": 0, "union_ne_sum": 0, "union_gain_cells": [], "disagree": []}
    settings, confsets, s_hist = [], {}, {}
    for tie, h in TIES.items():
        wyx, wxy = gy + h * tt, gx + h * tt                     # w_{y|x} (y at least as strong in x's cells), w_{x|y}
        p_yx, p_xy = wyx / nx_, wxy / ny_
        s = np.maximum(p_yx, p_xy)
        for wmin in WMINS:
            tested = (np.maximum(wyx, wxy) >= wmin)
            s_hist[f"{tie}|{wmin}"] = {"all": np.histogram(s[tested], bins=SB)[0].tolist(), "n": int(tested.sum()),
                                       "K4": [float(s[i]) if i >= 0 else None for i in k4_pair]}
            for tau in TAUS:
                c_yx = (wyx >= wmin) & (p_yx > tau)
                c_xy = (wxy >= wmin) & (p_xy > tau)
                conf = c_yx | c_xy
                confsets[(tie, tau, wmin)] = conf
                selb = np.ones(len(Bt), bool)
                cnodes = np.unique(pnode[conf])
                for nd in cnodes:
                    pi = pidx_of[nd]
                    ci = pi[conf[pi]]
                    key = (nd, tuple(ci.tolist()))
                    if key not in cache:
                        bids = ch_of[nd]
                        loc = {b: i for i, b in enumerate(bids)}
                        edges = [(loc[px[i]], loc[py[i]]) for i in ci]
                        w = [int(bn[b]) * BIG + int(bU[b]) for b in bids]
                        ta = time.time(); pw, ps, pcs = solve_production(len(bids), edges, w); timing["production"] += time.time() - ta
                        cells = [cells_of(b) for b in bids]
                        ta = time.time(); (cw, cs), bu, ncl, capped = solve_clique(len(bids), edges, w, cells); timing["clique"] += time.time() - ta
                        ta = time.time(); bw, unch = solve_brute(len(bids), edges, w, pcs); timing["brute"] += time.time() - ta
                        chk["problems"] += 1
                        big = [len(p) for p in pcs if len(p) >= 2]
                        chk["pieces"] += len(big); chk["max_piece"] = max([chk["max_piece"]] + big)
                        chk["pieces_gt15"] += sum(1 for x in big if x > BRUTE_MAX)
                        chk["agree_n"] += int(pw // BIG == cw // BIG); chk["agree_composite"] += int(pw == cw)
                        chk["same_set"] += int(ps == cs); chk["diff_set_tie"] += int(ps != cs and pw == cw)
                        chk["clique_capped"] += int(capped); chk["max_cliques_node"] = max(chk["max_cliques_node"], ncl)
                        chk["brute_unchecked_pieces"] += unch
                        if bw is not None:
                            chk["brute_checked"] += 1; chk["brute_agree"] += int(bw == pw)
                        if pw // BIG != cw // BIG or (bw is not None and bw // BIG != pw // BIG):
                            chk["disagree"].append({"node": int(nd), "prod": int(pw // BIG), "clique": int(cw // BIG),
                                                    "brute": None if bw is None else int(bw // BIG)})
                        if bu[2] is not None and bu[2] != cs:
                            chk["union_ne_sum"] += 1
                            cov_sum = len(set().union(*(cells[i] for i in cs)))
                            chk["union_gain_cells"].append(int(bu[0] - cov_sum))
                        cache[key] = frozenset(bids[i] for i in ps)
                    keep = cache[key]
                    for b in ch_of[nd]:
                        if b not in keep:
                            selb[b] = False
                # reachability + survival
                surv = np.all((Bm < 0) | selb[Bm_safe], axis=1)
                node_reached = np.all(selb[anc_safe] | anc_mask, axis=1)
                so = order[surv[order]]
                eo = km["eid"].to_numpy()[so]
                f1 = np.r_[True, eo[1:] != eo[:-1]] if len(eo) else np.zeros(0, bool)
                rep = np.full(n_ent, -1, np.int64); rep[eo[f1]] = so[f1]
                missing_add = rep < 0
                changed = (rep >= 0) & (rep != base_mid)
                lone_rep = (rep >= 0) & mol_lone[np.where(rep >= 0, rep, 0)]
                reached_pair = node_reached[pnode]
                # K4
                k4_reached = np.array([nd >= 0 and node_reached[nd] for nd in k4_node])
                k4_caught = np.array([k4_reached[i] and k4_pair[i] >= 0 and conf[k4_pair[i]] for i in range(len(k4))])
                row = {"tie": tie, "tau": tau, "w_min": wmin,
                       "K4_total": int(len(k4)), "K4_reached": int(k4_reached.sum()), "K4_caught": int(k4_caught.sum()),
                       "K4_not_reached": int((~k4_reached).sum()),
                       "admissible": bool(k4_reached.sum() > 0 and k4_caught.sum() == k4_reached.sum()),
                       "conflicts_all": int(conf.sum()), "conflicts_reached": int((conf & reached_pair).sum()),
                       "nodes_with_conflict": int(len(cnodes)),
                       "branches_dropped": int((~selb).sum()), "molecules_dropped": int((~surv).sum()),
                       "molecules_total": int(len(surv))}
                for lab, msk in (("all", np.ones(n_ent, bool)), ("2-19", ~ent_stratum), (">=20", ent_stratum)):
                    nn = int(msk.sum())
                    row[f"entries_{lab}"] = nn
                    row[f"changed_pct_{lab}"] = float(100 * (changed & msk).sum() / max(nn, 1))
                    row[f"missing_added_pct_{lab}"] = float(100 * (missing_add & msk).sum() / max(nn, 1))
                    row[f"lone_reported_pct_{lab}"] = float(100 * (lone_rep & msk).sum() / max(nn, 1))
                lv = mol_lone_lvl[rep[lone_rep]]
                row["lone_reported_by_level"] = {str(L): int((lv == L).sum()) for L in range(1, 7)}
                row["lone_reported_U_median"] = float(np.median(ent_U[lone_rep])) if lone_rep.any() else None
                # blind-spot monitor (re-proposal 2026-11-12, approved 2026-11-13)
                rr = np.where(rep >= 0, rep, 0); has = rep >= 0
                cand_e = has & mol_cand[rr]
                bs = {"candidates": int(cand_e.sum()), "candidates_pct_entries": float(100 * cand_e.sum() / n_ent),
                      "candidates_by_level": {str(L): int((mol_cand_lvl[rr][cand_e] == L).sum()) for L in range(1, 7)}}
                for lab, msk in (("2-19", ~ent_stratum), (">=20", ent_stratum)):
                    bs[f"candidates_pct_{lab}"] = float(100 * (cand_e & msk).sum() / max(msk.sum(), 1))
                ex, wsum, per_d = 0.0, 0, {}
                for dd in range(2, 7):
                    cs_ = cand_e & (mol_d[rr] == dd); ct_ = has & ~mol_cand[rr] & (mol_d[rr] == dd)
                    if cs_.sum() == 0:
                        continue
                    fc, fo = mol_foreign[rr][cs_].mean(), (mol_foreign[rr][ct_].mean() if ct_.sum() else np.nan)
                    per_d[str(dd)] = {"cand": int(cs_.sum()), "cand_foreign_pct": float(100 * fc),
                                      "ctrl": int(ct_.sum()), "ctrl_foreign_pct": float(100 * fo)}
                    if ct_.sum():
                        ex += cs_.sum() * (fc - fo); wsum += cs_.sum()
                bs["by_depth"] = per_d
                bs["foreign_excess_pts_depth_matched"] = float(100 * ex / wsum) if wsum else None
                bs["excess_entries_est"] = float(ex)
                bs["excess_pct_of_entries"] = float(100 * ex / n_ent)
                row["blind_spot"] = bs
                row["other_reported_U_median"] = float(np.median(ent_U[(rep >= 0) & ~lone_rep]))
                # suspect conflicts / dominant flags
                susp = conf & (own_x >= 0.5) & (own_y >= 0.5) & (m / np.minimum(nx_, ny_) < 0.5)
                mep = ~conf
                tested_pair = np.maximum(wyx, wxy) >= wmin
                row["suspect_conflicts_all"] = int(susp.sum()); row["suspect_conflicts_reached"] = int((susp & reached_pair).sum())
                row["dominant_flags_tested"] = int((mep & tested_pair & (psi_max >= 0.5) & reached_pair).sum())
                row["dominant_flags_untested"] = int((mep & ~tested_pair & (psi_max >= 0.5) & reached_pair).sum())
                for lab in ("2-19", ">=20"):
                    msk = pstrat == lab
                    row[f"conflicts_reached_{lab}"] = int((conf & reached_pair & msk).sum())
                    row[f"suspect_reached_{lab}"] = int((susp & reached_pair & msk).sum())
                # amendment: untested share by node size (co-occurring pairs)
                floor_only = ((p_yx > tau) & (wyx < wmin)) | ((p_xy > tau) & (wxy < wmin))
                floor_only &= ~conf
                ut = {}
                for lo, hi in NODE_BINS:
                    msk = (pncell >= lo) & (pncell <= hi)
                    nn = int(msk.sum())
                    ut[f"{lo}-{hi if hi < 10 ** 9 else 'inf'}"] = {
                        "co_occurring_pairs": nn,
                        "untested_m_lt_wmin_pct": float(100 * ((m < wmin) & msk).sum() / max(nn, 1)),
                        "floor_only_pct": float(100 * (floor_only & msk).sum() / max(nn, 1))}
                row["untested_by_node_cells"] = ut
                settings.append(row)
                print(f"[grid] {tie:4s} tau={tau:.2f} wmin={wmin}: K4 {row['K4_caught']}/{row['K4_reached']} "
                      f"(not reached {row['K4_not_reached']}), conflicts {row['conflicts_reached']}, "
                      f"changed {row['changed_pct_all']:.3f}%, missing+ {row['missing_added_pct_all']:.3f}%, "
                      f"suspect {row['suspect_conflicts_reached']}, {time.time() - t0:.0f}s", flush=True)
                if chk["disagree"]:
                    break
            if chk["disagree"]:
                break
        if chk["disagree"]:
            break

    # Jaccard between neighbouring tau
    def jac(a, b):
        u = (a | b).sum()
        return float((a & b).sum() / u) if u else 1.0
    for row in settings:
        i = TAUS.index(row["tau"])
        me = confsets[(row["tie"], row["tau"], row["w_min"])]
        row["jaccard_lower"] = jac(me, confsets[(row["tie"], TAUS[i - 1], row["w_min"])]) if i > 0 and (row["tie"], TAUS[i - 1], row["w_min"]) in confsets else None
        row["jaccard_upper"] = jac(me, confsets[(row["tie"], TAUS[i + 1], row["w_min"])]) if i + 1 < len(TAUS) and (row["tie"], TAUS[i + 1], row["w_min"]) in confsets else None

    # w_min stability (re-proposal 2026-11-12, approved 2026-11-13)
    wstab = []
    for tie in TIES:
        for tau in TAUS:
            a2, a3 = confsets.get((tie, tau, 2)), confsets.get((tie, tau, 3))
            if a2 is None or a3 is None:
                continue
            r2 = next(r for r in settings if r["tie"] == tie and r["tau"] == tau and r["w_min"] == 2)
            r3 = next(r for r in settings if r["tie"] == tie and r["tau"] == tau and r["w_min"] == 3)
            row = {"tie": tie, "tau": tau, "jaccard_all": jac(a2, a3), "conf_w2": int(a2.sum()), "conf_w3": int(a3.sum()),
                   "d_changed_pts": r2["changed_pct_all"] - r3["changed_pct_all"],
                   "d_missing_added_pts": r2["missing_added_pct_all"] - r3["missing_added_pct_all"], "by_node_cells": {}}
            for lo, hi in NODE_BINS:
                msk = (pncell >= lo) & (pncell <= hi)
                row["by_node_cells"][f"{lo}-{hi if hi < 10 ** 9 else 'inf'}"] = {
                    "conf_w2": int((a2 & msk).sum()), "conf_w3": int((a3 & msk).sum()), "jaccard": jac(a2 & msk, a3 & msk)}
            wstab.append(row)
    ug = chk.pop("union_gain_cells")
    chk["union_gain_cells_median"] = float(np.median(ug)) if ug else None
    chk["union_gain_cells_max"] = int(max(ug)) if ug else None
    chk["timing_s"] = timing
    chk["STOP"] = bool(chk["disagree"])
    # pairs never co-detected, by node size (setting independent)
    never = {}
    multi = N[N["nchild"] >= 2]
    for lo, hi in NODE_BINS:
        sel = multi[(multi["ncell"] >= lo) & (multi["ncell"] <= hi)]
        tot = int((sel["nchild"] * (sel["nchild"] - 1) // 2).sum())
        co = int(((pncell >= lo) & (pncell <= hi)).sum())
        never[f"{lo}-{hi if hi < 10 ** 9 else 'inf'}"] = {"sibling_pairs": tot, "co_occurring": co, "never": tot - co}
    out = {"group": group, "selftest": st, "doublets_removed": ndbl, "entries": n_ent,
           "clones": int(elig["clone"].nunique()), "nodes": int(len(N)), "nodes_ge2_children": int((nchild >= 2).sum()),
           "branches": int(len(Bt)), "co_occurring_pairs": int(len(P)), "lone_branches": int(lone_b.sum()),
           "never_co_detected_by_node_cells": never, "K4_status": pd.Series(k4_status0).value_counts().to_dict(),
           "solver_check": chk, "settings": settings, "wmin_stability": wstab,
           "note": "lone_reported_* fields are the WITHDRAWN first blind-spot monitor (counts genuine terminal writes); use blind_spot",
           "foreign_molecule_pct": float(100 * mol_foreign.mean()), "s_hist": s_hist, "s_bins": SB.tolist(),
           "runtime_s": time.time() - t0}
    # per-pair table (GITIGNORED)
    PT = P.copy()
    PT["clone"] = N["clone"].to_numpy()[pnode]; PT["TargetBC"] = N["z"].to_numpy()[pnode]
    PT["k"] = k_node[pnode]; PT["parent"] = N["parent"].to_numpy()[pnode]
    PT["child_x"] = Bt["child"].to_numpy()[px]; PT["child_y"] = Bt["child"].to_numpy()[py]
    PT["own_x"], PT["own_y"], PT["node_cells"] = own_x, own_y, pncell
    bits = np.zeros(len(P), np.int64)
    for j, kk in enumerate(sorted(confsets)):
        bits |= confsets[kk].astype(np.int64) << j
    PT["conf_bits"] = bits
    out["conf_bits_order"] = [list(map(str, kk)) for kk in sorted(confsets)]
    PT.drop(columns=["bid_x", "bid_y", "node"]).to_csv(os.path.join(RES, f"k6_pairs_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k6_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("settings", "s_hist", "s_bins")}, indent=1, default=str))
    if chk["STOP"]:
        print("STOP: solvers disagree -- grid numbers are not to be reported", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
