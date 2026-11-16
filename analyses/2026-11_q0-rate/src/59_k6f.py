"""Q0 K6-F (approved by Justin 2026-11-16; notes/q0_draft.md "PROPOSAL (2026-11-16): K6-F"): is Initial's copy-flip shortfall caused by copies
split across subclades at site 1?
Data: src/43 load() kept molecules (molecule rule, prefix rule, variant collapse, doublets removed, labelled clones >= 2 cells).
  n_Cz = cells of clone C holding >= 1 kept edited molecule on tape z.
  pi_Cz(a) = cells of C holding a kept molecule on z whose site 1 is a, / n_Cz.
  a_c = site-1 insert of cell c's reported history (UMI rule: top n_UMI, exact tie -> deeper, then key).
  f_Cz(theta) = share of C x z's cells with pi_Cz(a_c) < theta;  theta in {0.3, 0.5, 0.7}, main 0.5.
F1: F = cell-weighted mean of f over C x z with n_Cz >= 20, within strata 20-49 / 50-99 / >= 100 cells.
F2: scored Copy Test units (results/k6s_units_<arm>.tsv.gz) classed by f_host = f_{C,z}, f_donor = f_{C,z'} at theta 0.5 (cut 0.2):
    clone-wide (both < 0.2) / one fragmented / both fragmented; per class 1 - sum fl1 / sum fl0 and missing per 1,000 entries (recorded K6-E
    columns at (half, 0.05, 2)).  Disclosed: f is coarse for tiny clones (n_Cz < 5 cannot fall below 0.5 except at n = 3); a host >= 20 cells split is
    reported alongside as a sensitivity, not as the test.
F2b: every scored Copy Test unit rebuilt (src/45 recipe) and run through src/45 run_batch at (half, 0.05, 2) UNCHANGED; each cell reporting the
    minority source after K6 (majority recomputed after filtering, ties -> donor as minority, as src/45) is a COIN-FLIP cell if it still holds a
    surviving molecule of the majority source, else a WRONG-COPY cell.  Gate: per unit, the two counts sum to the recorded fl1 (and fl0 reproduces).
Writes results/k6f_<arm>.json (aggregates) and results/k6f_units_<arm>.tsv.gz (GITIGNORED: clone ids).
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
BASE = S.M_BASE
JB = S.ALL.index(BASE)
THETAS = [0.3, 0.5, 0.7]
STRATA = [(20, 49), (50, 99), (100, 10 ** 9)]
SLAB = ["20-49", "50-99", ">=100"]
CUT = 0.2
KEEP = ["CellID", "TargetBC", "clone", "d", "n_UMI", "key", "tup"] + S.SCOLS


def main(group):
    t0 = time.time()
    km, elig, ndbl = M.load(group, t0)
    km["s1"] = km["S0"].astype(str)
    # ---------------- fragmentation per clone x tape
    cz = km.drop_duplicates(["clone", "TargetBC", "CellID"]).groupby(["clone", "TargetBC"]).size().rename("n")
    hold = km.drop_duplicates(["clone", "TargetBC", "s1", "CellID"]).groupby(["clone", "TargetBC", "s1"]).size().rename("k").reset_index()
    hold = hold.merge(cz.reset_index(), on=["clone", "TargetBC"])
    hold["pi"] = hold["k"] / hold["n"]
    tops = km.loc[S.top_rows(km)][["clone", "TargetBC", "CellID", "s1"]]
    tops = tops.merge(hold[["clone", "TargetBC", "s1", "pi", "n"]], on=["clone", "TargetBC", "s1"], how="left")
    assert tops["pi"].notna().all()
    F = tops.groupby(["clone", "TargetBC"]).agg(n=("n", "first"), **{f"f{t}": ("pi", lambda v, t=t: float((v < t).mean())) for t in THETAS})
    f_of = {k: v for k, v in zip(F.index, F["f0.5"])}
    print(f"[frag] {len(F):,} clone x tapes; {time.time() - t0:.0f}s", flush=True)
    out = {"group": group, "thetas": THETAS, "F1": {}}
    for t in THETAS:
        row = {}
        for (lo, hi), lab in zip(STRATA, SLAB):
            g = F[(F["n"] >= lo) & (F["n"] <= hi)]
            row[lab] = {"F": float((g[f"f{t}"] * g["n"]).sum() / g["n"].sum()) if len(g) else None, "clone_tapes": int(len(g)), "cells": int(g["n"].sum())}
        g = F[F["n"] >= 20]
        row["all_n_ge20"] = {"F": float((g[f"f{t}"] * g["n"]).sum() / g["n"].sum()) if len(g) else None, "clone_tapes": int(len(g)), "cells": int(g["n"].sum())}
        out["F1"][str(t)] = row
    out["share_clone_tapes_n_ge20_with_f_ge_cut"] = float((F.loc[F["n"] >= 20, "f0.5"] >= CUT).mean()) if (F["n"] >= 20).any() else None
    # ---------------- F2 / F2b on the Copy Test units
    U = pd.read_csv(os.path.join(RES, f"k6s_units_{group}.tsv.gz"), sep="\t", low_memory=False)
    C = U[(U["test"] == "C") & U["scored"].astype(str).eq("True")].copy()
    C["f_host"] = [f_of.get((c, z), np.nan) for c, z in zip(C["clone"], C["z"])]
    C["f_donor"] = [f_of.get((c, z), np.nan) for c, z in zip(C["clone"], C["zp"])]
    assert C[["f_host", "f_donor"]].notna().all().all()
    nfr = (C["f_host"] >= CUT).astype(int) + (C["f_donor"] >= CUT).astype(int)
    C["cls"] = np.array(["clone-wide", "one fragmented", "both fragmented"])[nfr.to_numpy()]
    km["tup"] = [tuple(r[:d]) for r, d in zip(km[S.SCOLS].to_numpy(dtype=object), km["d"].to_numpy())]
    grp = km.groupby(["clone", "TargetBC"]).indices
    frames = {}
    for u, c, z, zp in zip(C["unit"], C["clone"], C["z"], C["zp"]):
        h = km.iloc[grp[(c, z)]][KEEP].assign(src=0)
        dn = km.iloc[grp[(c, zp)]][KEEP].assign(src=1, TargetBC=z)
        f_ = pd.concat([h, dn], ignore_index=True)
        f_["clone"] = f"C{u}"; f_["CellID"] = f"{u}|" + f_["CellID"]
        frames[int(u)] = f_
    res = {}
    for bu in S.batches(list(frames), frames):
        B = pd.concat([frames[x].assign(unit=x) for x in bu], ignore_index=True)
        R = S.run_batch(B, sets=[BASE])
        _, _, rep, surv = R["res"][BASE]
        eid, base = R["eid"], R["base"]
        src = B["src"].to_numpy()
        n_ent = R["n_ent"]
        maj_hold = {0: np.zeros(n_ent, bool), 1: np.zeros(n_ent, bool)}
        for s_ in (0, 1):
            maj_hold[s_][eid[surv & (src == s_)]] = True
        eu = B["unit"].to_numpy()[R["ent_first"]]
        for x, ents in pd.Series(np.arange(n_ent)).groupby(eu).indices.items():
            b0, r1 = base[ents], rep[ents]
            bs = src[b0]
            n_h, n_d = int((bs == 0).sum()), int((bs == 1).sum())
            has = r1 >= 0
            asrc = np.where(has, src[np.where(has, r1, 0)], -1)
            a0, a1 = int((asrc == 0).sum()), int((asrc == 1).sum())
            mn = 0 if a0 < a1 else 1
            flip = has & (asrc == mn)
            coin = flip & maj_hold[1 - mn][ents]
            res[int(x)] = {"fl0_re": min(n_h, n_d), "fl1_re": min(a0, a1), "coin": int(coin.sum()), "wrong": int((flip & ~coin).sum())}
        print(f"[F2b] batch of {len(bu)} units done, {time.time() - t0:.0f}s", flush=True)
    R2 = pd.DataFrame.from_dict(res, orient="index")
    C = C.join(R2, on="unit")
    fl1 = C[f"fl1_{JB}"].astype(int); fl0 = C["fl0"].astype(int)
    bad = int(((C["coin"] + C["wrong"]) != fl1).sum() + (C["fl1_re"] != fl1).sum() + (C["fl0_re"] != fl0).sum())
    out["F2b_gate"] = {"units": int(len(C)), "mismatches": bad, "PASS": bad == 0}
    mcol = f"mc_all_{JB}"

    def summ(D):
        r = {}
        for k in ("clone-wide", "one fragmented", "both fragmented"):
            g = D[D["cls"] == k]
            f0s, f1s = int(g["fl0"].sum()), int(g[f"fl1_{JB}"].sum())
            r[k] = {"units": int(len(g)), "flips_before": f0s, "flips_after": f1s,
                    "share_removed": float(1 - f1s / f0s) if f0s else None,
                    "missing_per_1000": float(1000 * g[mcol].sum() / g["ents"].sum()) if len(g) else None,
                    "flips_after_per_1000": float(1000 * f1s / g["ents"].sum()) if len(g) else None,
                    "coin_flip_cells": int(g["coin"].sum()), "wrong_copy_cells": int(g["wrong"].sum())}
        tot1 = int(D[f"fl1_{JB}"].sum())
        r["fragmented_share_of_flips_after"] = float(D.loc[D["cls"] != "clone-wide", f"fl1_{JB}"].sum() / tot1) if tot1 else None
        r["all"] = {"units": int(len(D)), "share_removed": float(1 - tot1 / D["fl0"].sum()) if D["fl0"].sum() else None,
                    "flips_after_per_1000": float(1000 * tot1 / D["ents"].sum()), "coin_flip_cells": int(D["coin"].sum()),
                    "wrong_copy_cells": int(D["wrong"].sum()), "coin_per_1000": float(1000 * D["coin"].sum() / D["ents"].sum()),
                    "wrong_per_1000": float(1000 * D["wrong"].sum() / D["ents"].sum())}
        return r
    out["F2"] = summ(C)
    out["F2_sensitivity_host_ge20"] = summ(C[C["host_n"] >= 20])
    C[["unit", "clone", "z", "zp", "host_n", "codet", "f_host", "f_donor", "cls", "fl0", f"fl1_{JB}", mcol, "ents", "coin", "wrong"]].to_csv(
        os.path.join(RES, f"k6f_units_{group}.tsv.gz"), sep="\t", index=False)
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k6f_{group}.json"), "w"), indent=1)
    print(json.dumps({k: out[k] for k in ("F1", "F2b_gate")}, indent=0)[:1500])
    print(json.dumps(out["F2"], indent=0)[:1500])
    if not out["F2b_gate"]["PASS"]:
        raise SystemExit("GATE FAILED: F2b counts do not reproduce the recorded fl0 / fl1 -- stop")


if __name__ == "__main__":
    main(sys.argv[1])
