"""Q0 copies figure set, ACT IV extraction for Fig IV-2a (approved by Justin 2026-11-16; notes "PROPOSAL (2026-11-16): Copies figure set, ACT IV").
The Act I candidate-3 / Act II gallery-case-1 clone x tape (Mouse1), run through src/45 run_batch at (half, 0.05, 2) UNCHANGED; for every cell
the reported history (UMI rule over kept molecules) BEFORE and AFTER K6.  Inserts are written as integer codes (no sequences, no barcodes).
  python 57_act4_extract.py   -> results/act4_detail_Mouse1.json (GITIGNORED: per-cell histories as codes) + results/act4_gate.json
Gates: (1) the site-1 node's branches (n, UMIs, kept), sorted as in src/53, equal Act II gallery case 1 (results/act2_detail_Mouse1.json);
(2) BEFORE grouping vs Act I: counts of cells by reported copy (Act I used Park's Step5 winner, here the UMI rule) -- printed, not asserted.
"""
import importlib.util
import json
import os
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k6s", os.path.join(HERE, "45_k6_synth.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
M = S.M
BASE = S.M_BASE


def main():
    t0 = time.time()
    km, elig, ndbl = M.load("Mouse1", t0)
    ex = pd.read_csv(os.path.join(RES, "act1_examples_Mouse1.tsv.gz"), sep="\t")
    e3 = ex[ex["cand"] == 2]
    c, z = e3["clone"].iloc[0], e3["TargetBC"].iloc[0]
    B = km[(km["clone"] == c) & (km["TargetBC"] == z)].reset_index(drop=True)
    B["tup"] = [tuple(r[:d]) for r, d in zip(B[S.SCOLS].to_numpy(dtype=object), B["d"].to_numpy())]
    R = S.run_batch(B, sets=[BASE])
    N, Bt, P, _ = M.build_tree(B)
    conf, selb, rep, surv = R["res"][BASE]
    n1 = N[(N["k"] == 1)]["node"].to_numpy()
    assert len(n1) == 1
    br = Bt[Bt["node"] == n1[0]].sort_values(["n", "U"], ascending=False)
    mine = [(int(n), int(u), bool(selb[b])) for b, n, u in zip(br["bid"], br["n"], br["U"])]
    a2 = [d for d in json.load(open(os.path.join(RES, "act2_detail_Mouse1.json"))) if d["case"] == 1][0]
    ref = [(b["n"], b["U"], b["kept"]) for b in a2["branches"]]
    gate1 = mine == ref
    # copies = the two largest site-1 branches (Act II labels A = dropped, B = kept)
    sym = {ch: i for i, ch in enumerate(br["child"])}           # site-1 insert -> 0 (A), 1 (B), 2.. others
    codes = {}
    def enc(t):
        return [codes.setdefault(s, len(codes) + 1) for s in t]
    eid, base = R["eid"], R["base"]
    cells = []
    for e in range(R["n_ent"]):
        b0, b1 = base[e], rep[e]
        t0_ = B["tup"].iloc[b0]
        t1_ = B["tup"].iloc[b1] if b1 >= 0 else None
        cells.append({"before": enc(t0_), "after": enc(t1_) if t1_ is not None else None,
                      "copy_before": sym.get(t0_[0], -1) if len(t0_) else -1,
                      "copy_after": (sym.get(t1_[0], -1) if len(t1_) else -1) if t1_ is not None else None})
    lab = {0: "A", 1: "B"}
    cb = pd.Series([lab.get(x["copy_before"], "other") for x in cells]).value_counts().to_dict()
    ca = pd.Series([lab.get(x["copy_after"], "other") if x["copy_after"] is not None else "missing" for x in cells]).value_counts().to_dict()
    # Act I's copy A = branch in MORE cells among its qualifying molecules; map by size is not guaranteed (both 53 here) -> report both
    act1 = e3["win"].value_counts().to_dict()
    out = {"cells": cells, "copy_A_code": codes.get(br["child"].iloc[0]), "copy_B_code": codes.get(br["child"].iloc[1]),
           "kept": {"A": bool(selb[br["bid"].iloc[0]]), "B": bool(selb[br["bid"].iloc[1]])}}
    json.dump(out, open(os.path.join(RES, "act4_detail_Mouse1.json"), "w"), indent=1)
    g = {"gate_site1_node_equals_act2_case1": bool(gate1), "mine": mine, "act2": ref, "n_cells_k6": len(cells), "n_cells_act1": int(len(e3)),
         "before_by_copy_k6_umi_rule": cb, "after_by_copy": ca, "act1_park_winner_by_copy": act1,
         "note": "Act I labels A/B by cell counts among its own qualifying molecules; both copies hold 53 cells here, so A/B may be swapped vs K6's labels",
         "runtime_s": time.time() - t0}
    json.dump(g, open(os.path.join(RES, "act4_gate.json"), "w"), indent=1)
    print(json.dumps(g))
    if not gate1:
        raise SystemExit("GATE FAILED: site-1 node differs from Act II gallery case 1 -- stop")


if __name__ == "__main__":
    main()
