"""Q0 K6-M on the REAL edit table (approved by Justin 2026-11-14; notes "PROPOSAL (2026-11-14, rewritten): K6-M").
Runs K6 at the base setting (ties 1/2, tau 0.05, w_min 2) and each K6-M variant (c in {0, ln 3, ln 10} nats x eps in {0.02, 0.05}) on the
arm's full molecule table, reusing src/45's run_batch (which reuses src/43's tree + solver), batched by whole clones.
Per variant: % of entries whose report changed / went missing vs unfiltered, overall and by clone x tape size (n_C 2-19 / >= 20 cells),
and the number of branches K6-M drops.  GATE: the base-K6 changed / missing-added % must reproduce src/43's results/k6_<arm>.json at the
same setting to 0.01 points, else stop (different input or ordering).
Writes results/k6m_real_<arm>.json (aggregates only).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G analyses/2026-11_q0-rate/src/49_k6m_real.py Mouse3
"""
import importlib.util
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
SETS = [S.M_BASE] + S.MSETS
ROWS = 2_000_000


def main(group):
    t0 = time.time()
    km, elig, ndbl = M.load(group, t0)
    nC = km.drop_duplicates(["clone", "TargetBC", "CellID"]).groupby(["clone", "TargetBC"]).size()
    clones = km.groupby("clone").size().sort_values()
    batches, cur, n = [], [], 0
    for c, sz in clones.items():
        cur.append(c); n += sz
        if n >= ROWS:
            batches.append(cur); cur, n = [], 0
    if cur:
        batches.append(cur)
    cidx = km.groupby("clone").indices
    acc = {st: {"ent": np.zeros(3), "chg": np.zeros(3), "mis": np.zeros(3), "drop_br": 0} for st in SETS}
    nR = 0
    for bi, bc in enumerate(batches):
        B = km.iloc[np.concatenate([cidx[c] for c in bc])].reset_index(drop=True)
        R = S.run_batch(B, sets=SETS)
        ef = R["ent_first"]
        big = nC.reindex(pd.MultiIndex.from_arrays([B["clone"].to_numpy()[ef], B["TargetBC"].to_numpy()[ef]])).to_numpy() >= 20
        masks = [np.ones(R["n_ent"], bool), ~big, big]
        base = R["base"]
        sel0 = R["res"][S.M_BASE][1]
        if R["lamR"] is not None:
            nR += len(R["lamR"][S.M_EPS[0]][1])
        for st in SETS:
            conf, selb, rep, _ = R["res"][st]
            chg = (rep >= 0) & (rep != base); mis = rep < 0
            for i, mk in enumerate(masks):
                acc[st]["ent"][i] += mk.sum(); acc[st]["chg"][i] += (chg & mk).sum(); acc[st]["mis"][i] += (mis & mk).sum()
            acc[st]["drop_br"] += int((sel0 & ~selb).sum())
        print(f"[batch {bi + 1}/{len(batches)}] {len(B):,} rows, {time.time() - t0:.0f}s", flush=True)
    labs = ["all", "2-19", ">=20"]
    rows = []
    for st in SETS:
        a = acc[st]
        r = {"setting": list(map(str, st)), "k6m_branches_dropped_beyond_k6": a["drop_br"]}
        for i, l in enumerate(labs):
            r[f"entries_{l}"] = int(a["ent"][i])
            r[f"changed_pct_{l}"] = float(100 * a["chg"][i] / max(a["ent"][i], 1))
            r[f"missing_added_pct_{l}"] = float(100 * a["mis"][i] / max(a["ent"][i], 1))
        rows.append(r)
    ref = json.load(open(os.path.join(RES, f"k6_{group}.json")))["settings"]
    r43 = next(x for x in ref if x["tie"] == S.M_BASE[0] and abs(x["tau"] - S.M_BASE[1]) < 1e-9 and x["w_min"] == S.M_BASE[2])
    g = {k: (rows[0][k], r43[k]) for k in ("changed_pct_all", "missing_added_pct_all")}
    gate = all(abs(a - b) <= 0.01 for a, b in g.values())
    out = {"group": group, "base": list(map(str, S.M_BASE)), "gate_vs_src43": {"values": g, "PASS": gate},
           "leak_candidate_branches_R": nR, "per_setting": rows, "runtime_s": time.time() - t0}
    json.dump(out, open(os.path.join(RES, f"k6m_real_{group}.json"), "w"), indent=1, default=float)
    print(json.dumps({"gate": out["gate_vs_src43"], "R": nR,
                      "missing_added_pct_all": {"/".join(r["setting"][3:]) or "K6": round(r["missing_added_pct_all"], 3) for r in rows}}))
    if not gate:
        raise SystemExit("GATE FAILED: base K6 does not reproduce src/43 -- stop")


if __name__ == "__main__":
    main(sys.argv[1])
