"""Q0 copies figure set, ACT II extraction (approved by Justin 2026-11-16; notes/q0_draft.md "PROPOSAL (2026-11-16): Copies figure set, ACT II").
Setting: ties 1/2, tau 0.05, w_min 2 (src/45 M_BASE).  All statistics and decisions come from the production code: src/43 build_tree (node, branch
and pair tables) and src/45 run_batch (conflicts + exact max-coverage selection + survival + UMI-rule report).

  python 53_act2_extract.py toy          -> results/act2_toy.json (the hand-built clone, run through the production code)
  python 53_act2_extract.py <arm>        -> results/act2_detail_<arm>.json (GITIGNORED: per-cell UMIs of the drawn nodes, no ids) +
                                            results/act2_nodes_<arm>.tsv.gz (GITIGNORED: candidate ranking with clone / tape) +
                                            results/act2_gate_<arm>.json (aggregate gate)
Gallery selection rules (fixed in the proposal):
  case 1 (Mouse1): the site-1 node of the Act I candidate-3 clone x tape (results/act1_examples_Mouse1.tsv.gz, cand == 2).
  case 2 (mouse arms): node of 30-80 cells, no conflict, ranked by branches with >= 5 cells (desc); ties -> fewer branches in total, then more cells.
  case 3 (Initial): site-1 node of 20-60 cells with >= 1 conflict, ranked by number of branches (desc); ties -> more cells.
  Top 3 per arm stored; src/54 ranks case 2 across the mouse arms.
Gate: for every extracted node, the set of conflicting branch pairs must equal src/43's stored conf_bits at (half, 0.05, 2) in
results/k6_pairs_<arm>.tsv.gz (same clone, tape, level, parent); stop on mismatch.
"""
import importlib.util
import itertools
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k6s", os.path.join(HERE, "45_k6_synth.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
M = S.M
EK = M.EK
BASE = S.M_BASE
H = 0.5
ROWS = 2_000_000
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def labname(i):
    return LETTERS[i] if i < len(LETTERS) else f"{LETTERS[i // len(LETTERS) - 1]}{LETTERS[i % len(LETTERS)]}"


def frame(rows):
    """rows: (cell, inserts list, n_UMI) -> molecule frame in src/43 km format."""
    out = []
    for i, (c, ins, u) in enumerate(rows):
        r = {"CellID": c, "TargetBC": "toytape", "clone": "toyclone", "d": len(ins), "n_UMI": u, "key": "|".join(ins), "mid": i}
        for k in range(6):
            r[f"S{k}"] = ins[k] if k < len(ins) else ""
        out.append(r)
    return pd.DataFrame(out)


def node_detail(B, N, Bt, P, R, nd):
    """Everything the gallery draws for node nd, from the production tables."""
    conf, selb, rep, surv = R["res"][BASE]
    k = int(N.loc[nd, "k"])
    br = Bt[Bt["node"] == nd].sort_values(["n", "U"], ascending=False)
    lab = {b: labname(i) for i, b in enumerate(br["bid"])}
    Bm = R["Bm"]
    rows = np.flatnonzero(np.isin(Bm[:, k - 1], br["bid"].to_numpy()))
    sub = B.iloc[rows]
    bcol = Bm[rows, k - 1]
    cells = sub["CellID"].to_numpy()
    U = pd.DataFrame({"cell": cells, "b": bcol, "u": sub["n_UMI"].to_numpy()}).groupby(["cell", "b"])["u"].sum().unstack("b").fillna(0)
    eid = R["eid"]
    ent_of_cell = dict(zip(cells, eid[rows]))
    base, repA = R["base"], rep

    def branch_of(row):
        if row < 0:
            return "missing"
        b = Bm[row, k - 1]
        return lab.get(b, "other") if b >= 0 else "other"
    cl = []
    for c in U.index:
        e = ent_of_cell[c]
        cl.append({"U": {lab[b]: float(U.loc[c, b]) for b in U.columns}, "before": branch_of(base[e]), "after": branch_of(repA[e])})
    prs = []
    pi = np.flatnonzero(P["node"].to_numpy() == nd)
    for i in pi:
        x, y = int(P["bid_x"].iloc[i]), int(P["bid_y"].iloc[i])
        nx, ny = int(P["n_x"].iloc[i]), int(P["n_y"].iloc[i])
        gx, gy, t = float(P["gx"].iloc[i]), float(P["gy"].iloc[i]), float(P["t"].iloc[i])
        w_yx, w_xy = gy + H * t, gx + H * t                        # y at least as strong among x's cells; and vice versa
        d1 = bool(w_yx >= BASE[2] and w_yx / nx > BASE[1]); d2 = bool(w_xy >= BASE[2] and w_xy / ny > BASE[1])
        assert (d1 or d2) == bool(conf[i])
        prs.append({"x": lab[x], "y": lab[y], "m": int(P["m"].iloc[i]), "n_x": nx, "n_y": ny, "w_y_over_x": w_yx, "p_y_over_x": w_yx / nx,
                    "w_x_over_y": w_xy, "p_x_over_y": w_xy / ny, "conf_dir_x": d1, "conf_dir_y": d2, "conf": bool(conf[i])})
    return {"k": k, "node_cells": int(N.loc[nd, "ncell"]),
            "branches": [{"lab": lab[b], "n": int(n), "U": int(u), "kept": bool(selb[b])} for b, n, u in zip(br["bid"], br["n"], br["U"])],
            "pairs": prs, "cells": cl}


def toy():
    X, Y, Z, p, q, r, s = "X", "Y", "z", "p", "q", "r", "s"
    rows = [("c1", [X, p], 5), ("c1", [Y, r], 4), ("c2", [X, p], 3), ("c2", [Y, r], 3), ("c3", [X, p], 6), ("c3", [Y, r], 2),
            ("c4", [X, p], 2), ("c4", [Y, r], 5), ("c5", [X, p], 4), ("c6", [X, q], 3), ("c6", [Y, r], 4), ("c7", [X, q], 5),
            ("c7", [Y, r], 1), ("c8", [X, q], 2), ("c8", [Z, s], 1)]
    B = frame(rows)
    N, Bt, P, _ = M.build_tree(B)
    R = S.run_batch(B, sets=[BASE])
    N = N.set_index("node", drop=False)
    conf, selb, rep, _ = R["res"][BASE]
    out = {"setting": list(map(str, BASE)), "molecules": [{"cell": c, "ins": i, "u": u} for c, i, u in rows], "nodes": []}
    for nd in N["node"]:
        det = node_detail(B, N, Bt, P, R, nd)
        bt = Bt[Bt["node"] == nd].sort_values(["n", "U"], ascending=False)
        names = {labname(i): ch for i, ch in enumerate(bt["child"])}
        det["names"] = names
        det["parent"] = N.loc[nd, "parent"]
        # coverage of every conflict-free subset (for panel d)
        labs = [b["lab"] for b in det["branches"]]; n_of = {b["lab"]: b["n"] for b in det["branches"]}
        bad = {frozenset((pr["x"], pr["y"])) for pr in det["pairs"] if pr["conf"]}
        sets = []
        for kk in range(1, len(labs) + 1):
            for comb in itertools.combinations(labs, kk):
                if not any(frozenset(pq) in bad for pq in itertools.combinations(comb, 2)):
                    sets.append({"set": [names[c] for c in comb], "cells": int(sum(n_of[c] for c in comb))})
        det["exclusive_sets"] = sorted(sets, key=lambda z: -z["cells"])
        out["nodes"].append(det)
    # per-cell reports before / after (full histories)
    eid, base = R["eid"], R["base"]
    rep_rows = []
    for c in sorted(B["CellID"].unique()):
        e = eid[np.flatnonzero(B["CellID"].to_numpy() == c)[0]]
        b0, b1 = base[e], rep[e]
        rep_rows.append({"cell": c, "before": B["key"].iloc[b0], "after": B["key"].iloc[b1] if b1 >= 0 else "missing"})
    out["reports"] = rep_rows
    json.dump(out, open(os.path.join(RES, "act2_toy.json"), "w"), indent=1)
    print(json.dumps(out["reports"]), json.dumps([{k: v for k, v in n.items() if k in ("k", "parent", "branches", "pairs", "exclusive_sets")}
                                                  for n in out["nodes"]], indent=0)[:3000])


def run_arm(group):
    t0 = time.time()
    km, elig, ndbl = M.load(group, t0)
    fixed = None
    if group == "Mouse1":
        ex = pd.read_csv(os.path.join(RES, "act1_examples_Mouse1.tsv.gz"), sep="\t")
        e3 = ex[ex["cand"] == 2].iloc[0]
        fixed = (e3["clone"], e3["TargetBC"])
    clones = km.groupby("clone").size().sort_values()
    cidx = km.groupby("clone").indices
    batches, cur, n = [], [], 0
    for c, sz in clones.items():
        cur.append(c); n += sz
        if n >= ROWS:
            batches.append(cur); cur, n = [], 0
    if cur:
        batches.append(cur)
    cand_rows, store = [], {}
    for bi, bc in enumerate(batches):
        B = km.iloc[np.concatenate([cidx[c] for c in bc])].reset_index(drop=True)
        N, Bt, P, _ = M.build_tree(B)
        R = S.run_batch(B, sets=[BASE])
        conf = R["res"][BASE][0]
        N = N.set_index("node", drop=False)
        nconf = pd.Series(conf.astype(int)).groupby(P["node"].to_numpy()).sum().reindex(N.index).fillna(0).astype(int)
        nge5 = Bt[Bt["n"] >= 5].groupby("node").size().reindex(N.index).fillna(0).astype(int)
        T = pd.DataFrame({"node": N["node"], "clone": N["clone"], "z": N["z"], "k": N["k"], "parent": N["parent"], "ncell": N["ncell"],
                          "nchild": N["nchild"], "nge5": nge5.to_numpy(), "nconf": nconf.to_numpy(), "batch": bi})
        c2 = T[T["clone"].ne("") & T["ncell"].between(30, 80) & (T["nconf"] == 0) & (T["nge5"] >= 2)].assign(case=2) if group.startswith("Mouse") else T.iloc[:0]
        c3 = T[(T["k"] == 1) & T["ncell"].between(20, 60) & (T["nconf"] >= 1)].assign(case=3) if group == "Initial" else T.iloc[:0]
        c1 = T[(T["k"] == 1) & (T["clone"] == fixed[0]) & (T["z"] == fixed[1])].assign(case=1) if fixed else T.iloc[:0]
        for part in (c1, c2, c3):
            if len(part):
                cand_rows.append(part)
        print(f"[batch {bi + 1}/{len(batches)}] {len(B):,} rows, {time.time() - t0:.0f}s", flush=True)
    C = pd.concat(cand_rows, ignore_index=True) if cand_rows else pd.DataFrame()
    picks = []
    if len(C):
        for case, g in C.groupby("case"):
            if case == 2:
                g = g.sort_values(["nge5", "nchild", "ncell"], ascending=[False, True, False])
            elif case == 3:
                g = g.sort_values(["nchild", "ncell"], ascending=[False, False])
            picks.append(g.head(3).assign(rank=np.arange(1, min(3, len(g)) + 1)))
    Pk = pd.concat(picks, ignore_index=True) if picks else pd.DataFrame()
    Pk.to_csv(os.path.join(RES, f"act2_nodes_{group}.tsv.gz"), sep="\t", index=False)
    # gate source
    kp = pd.read_csv(os.path.join(RES, f"k6_pairs_{group}.tsv.gz"), sep="\t", dtype={"parent": str}, keep_default_na=False)
    order = [tuple(x) for x in json.load(open(os.path.join(RES, f"k6_{group}.json")))["conf_bits_order"]]
    bit = order.index((BASE[0], str(BASE[1]), str(BASE[2])))
    for bi in sorted(Pk["batch"].unique()) if len(Pk) else []:         # pass 2: rebuild only the batches holding a picked node
        B = km.iloc[np.concatenate([cidx[c] for c in batches[bi]])].reset_index(drop=True)
        N, Bt, P, _ = M.build_tree(B)
        R = S.run_batch(B, sets=[BASE])
        store[bi] = (B, N.set_index("node", drop=False), Bt, P, R)
    details, gates = [], []
    for _, row in Pk.iterrows():
        B, N, Bt, P, R = store[int(row["batch"])]
        det = node_detail(B, N, Bt, P, R, int(row["node"]))
        bt = Bt[Bt["node"] == int(row["node"])].sort_values(["n", "U"], ascending=False)
        names = {labname(i): ch for i, ch in enumerate(bt["child"])}
        mine = {frozenset((names[p_["x"]], names[p_["y"]])) for p_ in det["pairs"] if p_["conf"]}
        ref = kp[(kp["clone"] == row["clone"]) & (kp["TargetBC"] == row["z"]) & (kp["k"] == row["k"]) & (kp["parent"] == (row["parent"] or ""))]
        refc = {frozenset((a, b)) for a, b, cb in zip(ref["child_x"], ref["child_y"], ref["conf_bits"]) if (int(cb) >> bit) & 1}
        ok = (mine == refc) and (len(ref) == len(det["pairs"]))
        gates.append({"case": int(row["case"]), "rank": int(row["rank"]), "pairs": len(det["pairs"]), "conflicts": len(mine), "PASS": bool(ok)})
        det.update({"arm": group, "case": int(row["case"]), "rank": int(row["rank"]), "nge5": int(row["nge5"]), "nchild": int(row["nchild"])})
        details.append(det)
    json.dump(details, open(os.path.join(RES, f"act2_detail_{group}.json"), "w"), indent=1)
    g = {"group": group, "nodes": gates, "ALL_PASS": all(x["PASS"] for x in gates), "candidates_by_case": C.groupby("case").size().to_dict() if len(C) else {},
         "runtime_s": time.time() - t0}
    json.dump(g, open(os.path.join(RES, f"act2_gate_{group}.json"), "w"), indent=1, default=int)
    print(json.dumps(g, default=int))
    if not g["ALL_PASS"]:
        raise SystemExit("GATE FAILED: extracted conflicts differ from src/43 -- stop")


if __name__ == "__main__":
    toy() if sys.argv[1] == "toy" else run_arm(sys.argv[1])
