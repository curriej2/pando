"""Q0 copies figure set, ACT I extraction (approved by Justin 2026-11-15; notes/q0_draft.md "PROPOSAL (2026-11-15): Copies figure set, ACT I").

Fig I-2 (prevalence).  Entry = (cell, tape) of Park's evaluable entries (clean Step5 winner; src/19 build_all) with >= 1 clean EDITED row.
Per entry, distinct structures (src/19 keystr: sites + monomer_num) counted along the pipeline (src/28 build_entries, unchanged):
  n0 all clean structures -> n1 ownership omega >= 0.95 (K2; structures without a K2 record fail, as in the pipeline's inner join)
  -> n2 also edited (d >= 1) -> n4 kept after the prefix + variant rules (= src/28 'kept').
Class (a), first that applies:  no qualifying molecule (n2 = 0) | one structure (n0 = 1) | PCR by-products only (n1 = 1) |
  same history read differently (n4 = 1) | >= 2 distinct histories (n4 >= 2; = src/28 Y).
Class (b), Y entries only, first that applies:  doublet cell (f' >= 0.3 foreign-fork share, exactly as src/31/33 -- the rule the pipeline
  applies) | no clone label | clone too small to judge (clone x tape not a K3-D pair with >= 20 cells at U >= 10) | clone-wide copy (entry's
  fork = the K3-D modal fork F, s(10) >= 0.5) | part-clone copy (fork = F, 0.1 <= s(10) < 0.5, Q < 0.05) | leakage pattern (same, Q >= 0.05)
  | part-clone, Q not available | sporadic (fork != F, or s(10) < 0.1).  s(10), Q, F from results/k3d_pairs_<arm>.tsv.gz (unchanged).
GATE: Y share over entries with >= 1 qualifying molecule must equal K3-D's recorded Y_rate_pct to 0.5 points, else stop.

Fig I-3 (example candidates).  Mouse arms only: K4 high band (s(10) >= 0.5) with Q < 0.05, 30-80 cells, delta = 0 (fork at site 1),
ranked by |r - 0.5|; top 3 written per arm (the figure script ranks across arms).  Per cell (doublets removed, exactly src/33): UMIs on
copy A / copy B (branch sums over qualifying molecules, A = branch in more cells), Park's reported copy (Step5 winner: A / B / ambiguous),
and the reported history's inserts (for coloured blocks; inserts re-coded as integers per example, no sequences leave the cluster).
Writes results/act1_prev_<arm>.json (aggregates) and results/act1_examples_<arm>.tsv.gz (GITIGNORED: clone / tape ids).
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
_spec = importlib.util.spec_from_file_location("k3d", os.path.join(HERE, "28_k3_describe.py"))
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)
K1 = D.K1
SITES, MINC, EK = D.SITES, D.MINC, D.EK
CUT = 0.3
A_CLASSES = ["no qualifying molecule", "one structure", "PCR by-products only", "same history, read differently", ">= 2 distinct histories"]
B_CLASSES = ["doublet cell", "no clone label", "clone too small to judge", "clone-wide copy", "part-clone copy", "leakage pattern",
             "part-clone, Q n/a", "sporadic"]


def main(group):
    t0 = time.time()
    E = D.build_entries(group, t0)
    ent, ev, kept = E["ent"], E["ev"], E["kept"]
    # ---- class (a): structures along the pipeline
    _, rows = K1.build_all(group)
    R = rows.merge(ev[EK], on=EK)
    R["key"] = K1.keystr(R, SITES, "m")
    R["d"] = K1.depth_cols(R, SITES)
    R = R.drop_duplicates(EK + ["key"])
    T = pd.concat([pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str}, keep_default_na=False,
                               na_values={"omega": [""]}, usecols=["CellID", "TargetBC", "key", "omega"])
                   for lab, _, _ in D.F.GROUPS[group]], ignore_index=True).drop_duplicates(EK + ["key"])
    R = R.merge(T, on=EK + ["key"], how="left")
    R["own"] = R["omega"].fillna(-1) >= 0.95
    R["no_k2"] = R["omega"].isna()
    g = R.assign(ed=R["d"] >= 1, q=R["own"] & (R["d"] >= 1)).groupby(EK)
    A = pd.DataFrame({"n0": g.size(), "n1": g["own"].sum(), "n2": g["q"].sum(), "edited": g["ed"].sum(), "no_k2": g["no_k2"].sum()})
    A = A[A["edited"] >= 1]
    n4 = kept.groupby(EK).size().rename("n4")
    A = A.join(n4).fillna({"n4": 0})
    cls = np.select([A["n2"] == 0, A["n0"] == 1, A["n1"] == 1, A["n4"] == 1], A_CLASSES[:4], default=A_CLASSES[4])
    A["cls"] = cls
    A = A.reset_index()
    ya = (A["cls"] == A_CLASSES[4])
    # consistency with the pipeline's Y
    yent = ent.set_index(EK)["Y"]
    chk = A[A["n2"] >= 1].set_index(EK).join(yent, how="left")
    mism = int((chk["Y"].fillna(False).astype(bool) != (chk["cls"] == A_CLASSES[4])).sum())
    k3 = json.load(open(os.path.join(RES, f"k3d_{group}.json")))
    y_share = float(100 * ya[A["n2"] >= 1].mean())
    gate = abs(y_share - k3["Y_rate_pct"]) <= 0.5

    # ---- doublets exactly as src/31 / src/33
    e0 = ent.copy()
    e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    e0.loc[e0["clone"] == "__none__", "n_C"] = 0
    car = e0[(e0["n_C"] >= MINC) & e0["fork"].notna()]
    mode = (car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    mode = mode[mode["k"] >= 3].rename(columns={"fork": "F0"})
    e0 = e0.merge(mode[["clone", "TargetBC", "F0"]], on=["clone", "TargetBC"], how="left")
    e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F0"])
    pc = e0.groupby("CellID").agg(n=("Y", "size"), yf=("foreign", "sum"))
    dbl = set(pc.index[(pc["yf"] / pc["n"]) >= CUT])

    # ---- class (b) for Y entries
    Y = ent[ent["Y"]][EK + ["clone", "fork"]].copy()
    kp = pd.read_csv(os.path.join(RES, f"k3d_pairs_{group}.tsv.gz"), sep="\t", usecols=["clone", "TargetBC", "F", "n10", "s10", "Q"])
    kp = kp[kp["n10"] >= MINC]
    Y = Y.merge(kp, on=["clone", "TargetBC"], how="left")
    isF = Y["F"].notna() & (Y["fork"] == Y["F"])
    s10 = Y["s10"].fillna(0)
    condB = [Y["CellID"].isin(dbl), Y["clone"] == "__none__", Y["n10"].isna(),
             isF & (s10 >= 0.5), isF & (s10 >= 0.1) & (Y["Q"] < 0.05), isF & (s10 >= 0.1) & (Y["Q"] >= 0.05), isF & (s10 >= 0.1)]
    Y["cls"] = np.select(condB, B_CLASSES[:7], default=B_CLASSES[7])

    out = {"group": group, "entries": int(len(A)), "class_a": {c: int((A["cls"] == c).sum()) for c in A_CLASSES},
           "class_a_pct": {c: float(100 * (A["cls"] == c).mean()) for c in A_CLASSES},
           "structures_without_k2_record": int(A["no_k2"].sum()),
           "y_entries": int(len(Y)), "class_b": {c: int((Y["cls"] == c).sum()) for c in B_CLASSES},
           "class_b_pct_of_Y": {c: float(100 * (Y["cls"] == c).mean()) for c in B_CLASSES},
           "class_b_pct_of_entries": {c: float(100 * (Y["cls"] == c).sum() / len(A)) for c in B_CLASSES},
           "gate": {"Y_share_pct_over_qualifying_entries": y_share, "k3d_Y_rate_pct": k3["Y_rate_pct"], "PASS": bool(gate),
                    "entries_qualifying": int((A["n2"] >= 1).sum()), "k3d_entries": k3["entries"],
                    "class_vs_pipeline_Y_mismatches": mism},
           "doublet_cells": len(dbl)}

    # ---- Fig I-3 candidates (mouse arms)
    if group.startswith("Mouse"):
        k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{group}.tsv.gz"), sep="\t")
        cand = k4[(k4["band"] == "high") & (k4["Q"] < 0.05) & (k4["cells"].between(30, 80)) & (k4["d"] == 0)].copy()
        cand["rank_key"] = (cand["r"] - 0.5).abs()
        cand = cand.sort_values("rank_key").head(3)
        out["candidates"] = cand[["cells", "r", "r_hat", "phi_hat", "D", "both_cells", "s10", "Q", "amb_share"]].round(4).to_dict(orient="records")
        recs = []
        mol = E["mol"]
        clone = E["clone"]
        for ci, (_, p) in enumerate(cand.iterrows()):
            c, z = p["clone"], p["TargetBC"]
            dd, pre, xy = p["F"].split("|")
            dd = int(dd); x, y = xy.split("/")
            m = mol[(mol["TargetBC"] == z) & (mol["CellID"].map(clone) == c) & ~mol["CellID"].isin(dbl)].copy()
            S = np.stack([m[s].fillna("").to_numpy(dtype=object) for s in SITES], axis=1)
            at = S[:, dd]
            prefix_ok = np.array([".".join(r[:dd]) == pre for r in S])
            m["br"] = np.where(prefix_ok & (at == x), "x", np.where(prefix_ok & (at == y), "y", "amb"))
            nx_, ny_ = m[m["br"] == "x"]["CellID"].nunique(), m[m["br"] == "y"]["CellID"].nunique()
            Abr = "x" if nx_ >= ny_ else "y"
            Asym, Bsym = (x, y) if Abr == "x" else (y, x)
            u = m[m["br"] != "amb"].groupby(["CellID", "br"])["n_UMI"].sum().unstack("br").reindex(columns=["x", "y"]).fillna(0)
            cells = ent[(ent["TargetBC"] == z) & (ent["clone"] == c) & ~ent["CellID"].isin(dbl)][EK]
            w = cells.merge(ev[EK + SITES], on=EK, how="left").reset_index(drop=True)
            Sw = np.stack([w[s].fillna("").to_numpy(dtype=object) for s in SITES], axis=1)
            win = np.where(Sw[:, dd] == Asym, "A", np.where(Sw[:, dd] == Bsym, "B", "amb"))
            syms = {}
            for k_, row in enumerate(Sw):
                wid = w["CellID"].iloc[k_]
                uA = float(u.loc[wid, Abr]) if wid in u.index else 0.0
                uB = float(u.loc[wid, "y" if Abr == "x" else "x"]) if wid in u.index else 0.0
                codes = [syms.setdefault(sv, len(syms) + 1) if sv else 0 for sv in row]
                recs.append({"arm": group, "cand": ci, "clone": c, "TargetBC": z, "cell_idx": k_, "UA": uA, "UB": uB, "win": win[k_],
                             **{f"h{i}": codes[i] for i in range(6)}, "symA": syms.setdefault(Asym, len(syms) + 1),
                             "symB": syms.setdefault(Bsym, len(syms) + 1), "r": p["r"], "r_hat": p["r_hat"], "cells_k4": p["cells"]})
        pd.DataFrame(recs).to_csv(os.path.join(RES, f"act1_examples_{group}.tsv.gz"), sep="\t", index=False)
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"act1_prev_{group}.json"), "w"), indent=1)
    print(json.dumps({k: out[k] for k in ("entries", "class_a_pct", "class_b_pct_of_Y", "gate")}, indent=1))
    if not gate:
        raise SystemExit("GATE FAILED: Y share does not reproduce K3-D -- stop")


if __name__ == "__main__":
    main(sys.argv[1])
