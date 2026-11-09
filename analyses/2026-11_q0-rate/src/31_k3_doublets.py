"""Q0 K3-D follow-up (approved by Justin 2026-11-09; notes/q0_draft.md): doublets after accounting for real copies, and D2/D3
re-run with doublet-like cells removed.  Entries exactly as src/28 (build_entries: molecule + prefix rules).

f'_c  = share of the cell's entries whose second history is NOT its clone's modal fork on that tape (modal fork from src/28's
        definition, clones >= 20 evaluable cells, counted only if carried by >= 3 cells).  Cells outside such clones: f' = f.
UMI ratio = the cell's total UMIs on qualifying molecules (sum_z U_cz) / the arm's median (independent check: doublet ~ 2).
Cuts c in {none, 0.2, 0.3, 0.4}: drop cells with f' >= c, recompute clone sizes, modal fork, carrier shares s(u), the shuffled
reference (B = 3, same scheme as src/28) and the D3 curves (bands at u = 10).
Writes results/k3d_dbl_<group>.json (aggregates).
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
U_GRID, MINC, B, SB = D.U_GRID, D.MINC, D.B, D.SB
CUTS = [None, 0.2, 0.3, 0.4]
FB = np.linspace(0, 1, 51)
SEED = 9112026 + 31


def shares_with_shuffle(ent, Smol, alphabet, U, rng):
    ent = ent.copy()
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    ent.loc[ent["clone"] == "__none__", "n_C"] = 0
    pairs = D.modal_shares(ent, "fork", U, "obs")
    shuf = []
    carriers = ent[ent["Y"]]
    for b in range(B):
        perm = carriers.groupby(["cap", "TargetBC"])["mid_s"].transform(
            lambda s: s.sample(frac=1, random_state=int(rng.integers(2 ** 31))).to_numpy())
        e2 = ent.copy()
        e2.loc[carriers.index, "mid_s"] = perm.to_numpy()
        isY2 = e2["mid_s"].notna().to_numpy()
        mt, ms = e2.loc[isY2, "mid_t"].astype(int).to_numpy(), e2.loc[isY2, "mid_s"].astype(int).to_numpy()
        cp, edd, dl = D.relations(Smol[mt], Smol[ms], alphabet)
        okp = ~cp & edd
        fk = np.full(isY2.sum(), None, dtype=object)
        fk[okp] = D.fork_key(Smol[mt][okp], Smol[ms][okp], dl[okp])
        e2["fork_sh"] = None
        e2.loc[isY2, "fork_sh"] = fk
        shuf.append(D.modal_shares(e2, "fork_sh", U, "sh"))
    return pairs, pd.concat(shuf, ignore_index=True)


def summarise(pairs, shuf):
    t10 = pairs[pairs["n10"] >= MINC].copy(); t10["s10"] = t10["s10"].fillna(0)
    sh10 = shuf.loc[shuf["n10"] >= MINC, "s10"].fillna(0)
    n = max(len(t10), 1)
    out = {"pairs": int(len(t10)),
           "s_ge_0.5_pairs": int((t10["s10"] >= 0.5).sum()), "s_ge_0.5_pct": float(100 * (t10["s10"] >= 0.5).sum() / n),
           "s_0.1_0.5_pct": float(100 * ((t10["s10"] >= 0.1) & (t10["s10"] < 0.5)).sum() / n),
           "shuffled_max": float(sh10.max()) if len(sh10) else None,
           "s_hist_obs": np.histogram(t10["s10"], bins=SB)[0].tolist(),
           "s_hist_shuf": np.histogram(sh10, bins=SB)[0].tolist(), "curves": {}}
    for lo, hi in [(0, 0.1), (0.1, 0.5), (0.5, 1.01)]:
        sel = t10[(t10["s10"] >= lo) & (t10["s10"] < hi)]
        pts = []
        for u in U_GRID:
            v = sel.loc[sel[f"n{u}"] >= 10, f"s{u}"].dropna()
            pts.append({"u": u, "pairs": int(len(v)), "median": float(v.median()) if len(v) else None})
        out["curves"][f"{lo}-{min(hi, 1)}"] = pts
    return out


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    E = D.build_entries(group, t0)
    ent, Smol, alphabet, U = E["ent"], E["Smol"], E["alphabet"], E["U"]
    # modal fork per clone x tape on all cells (src/28's definition), counted only if >= 3 carriers
    e0 = ent.copy()
    e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    e0.loc[e0["clone"] == "__none__", "n_C"] = 0
    car = e0[(e0["n_C"] >= MINC) & e0["fork"].notna()]
    mode = (car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    mode = mode[mode["k"] >= 3].rename(columns={"fork": "F"})
    e0 = e0.merge(mode[["clone", "TargetBC", "F"]], on=["clone", "TargetBC"], how="left")
    e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F"])          # NaN F => not equal => foreign
    pc = e0.groupby("CellID").agg(n=("Y", "size"), y=("Y", "sum"), yf=("foreign", "sum"), Utot=("U", "sum"))
    pc["f"] = pc["y"] / pc["n"]; pc["fp"] = pc["yf"] / pc["n"]
    pc["ratio"] = pc["Utot"] / pc["Utot"].median()
    out = {"group": group, "cells": int(len(pc)), "seed": SEED,
           "f_hist": np.histogram(pc["f"], bins=FB)[0].tolist(),
           "fp_hist": np.histogram(pc["fp"], bins=FB)[0].tolist(),
           "copies_removed_entries": int((e0["Y"] & ~e0["foreign"]).sum()),
           "Y_entries": int(e0["Y"].sum()),
           "ratio_by_fp_bin": [], "cut_table": []}
    bins = np.linspace(0, 1, 21)
    idx = np.clip(np.digitize(pc["fp"], bins) - 1, 0, 19)
    for b in range(20):
        sel = pc[idx == b]
        out["ratio_by_fp_bin"].append({"fp_lo": float(bins[b]), "cells": int(len(sel)),
                                       "ratio_median": float(sel["ratio"].median()) if len(sel) else None,
                                       "ratio_q25": float(sel["ratio"].quantile(0.25)) if len(sel) else None,
                                       "ratio_q75": float(sel["ratio"].quantile(0.75)) if len(sel) else None,
                                       "tapes_median": float(sel["n"].median()) if len(sel) else None})
    for c in [0.2, 0.3, 0.4]:
        sel = pc[pc["fp"] >= c]
        out["cut_table"].append({"cut": c, "cells": int(len(sel)), "pct": float(100 * len(sel) / len(pc)),
                                 "ratio_median": float(sel["ratio"].median()) if len(sel) else None,
                                 "rest_ratio_median": float(pc.loc[pc["fp"] < c, "ratio"].median()),
                                 "Y_entries_held_pct": float(100 * sel["y"].sum() / max(pc["y"].sum(), 1))})
    print(f"[f'] {group}: {json.dumps(out['cut_table'])}  {time.time() - t0:.0f}s", flush=True)
    out["reruns"] = {}
    for c in CUTS:
        keep = pc.index if c is None else pc.index[pc["fp"] < c]
        sub = ent[ent["CellID"].isin(set(keep))].reset_index(drop=True)
        pairs, shuf = shares_with_shuffle(sub, Smol, alphabet, U, rng)
        out["reruns"]["none" if c is None else str(c)] = summarise(pairs, shuf)
        r = out["reruns"]["none" if c is None else str(c)]
        print(f"[cut {c}] pairs {r['pairs']}, s>=0.5 {r['s_ge_0.5_pairs']} ({r['s_ge_0.5_pct']:.2f}%), "
              f"0.1-0.5 {r['s_0.1_0.5_pct']:.2f}%, shuffled max {r['shuffled_max']}, {time.time() - t0:.0f}s", flush=True)
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k3d_dbl_{group}.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
