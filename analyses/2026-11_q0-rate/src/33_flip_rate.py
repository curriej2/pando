"""Q0 K4 (approved by Justin 2026-11-09; notes/q0_draft.md "PROPOSAL (2026-11-09): K4"): how prevalent is copy flipping in
Park's edit tables?

Entries as src/28 build_entries; doublets removed (f' >= 0.3, as src/31); clone sizes and modal forks recomputed on the
remaining cells (src/28 modal_shares).  Pairs: (clone, tape) with >= 20 cells at U >= 10 and s(10) >= 0.1 (bands >= 0.5, 0.1-0.5).
Fork F = (d = 0-based index of the first differing site, prefix = sites[:d], {x, y} = inserts at site d).
Branch of a molecule: A/B if sites[:d] == prefix and site d == x / y (A = branch present in MORE cells of the clone, among
qualifying molecules); else ambiguous.  Park's reported history = the Step5 winner (src/19 build_all ev; unclean winners are
not in ev and count as ambiguous).
r = cells with winner B / cells with winner A or B.  phi_c = U_B / (U_A + U_B) over qualifying molecules (molecule rule;
prefix-rule losers included -- a lagging molecule keeps its branch) in cells holding both; phi_hat pooled.
r_hat = mean_c P(B wins | U_c = U_A + U_B, phi_hat), ties 1/2 (approximation: Park's winner is a single structure, not a branch sum).
D = sum_c (B_c - U_c phi_hat)^2 / [U_c phi_hat (1 - phi_hat)] / (n - 1) over both-branch cells.
Q: from src/28's k3d_pairs table where its modal fork equals this run's (pre-doublet-removal Q; disclosed).
Writes results/k4_<group>.json (aggregates) and results/k4_pairs_<group>.tsv.gz (GITIGNORED: clone + tape).
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k3d", os.path.join(HERE, "28_k3_describe.py"))
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)
SITES, MINC, EK = D.SITES, D.MINC, D.EK
CUT = 0.3
PB = np.linspace(0, 1, 21)


def p_b_wins(U, phi):
    """P(X > U - X) + 0.5 P(X = U - X), X ~ Bin(U, phi); vectorised over U."""
    U = np.asarray(U, int)
    out = np.empty(len(U))
    for i, u in enumerate(U):
        x = np.arange(u + 1)
        pm = binom.pmf(x, u, phi)
        out[i] = pm[x > u - x].sum() + 0.5 * pm[x == u - x].sum()
    return out


def main(group):
    t0 = time.time()
    E = D.build_entries(group, t0)
    ent, mol, ev = E["ent"], E["mol"], E["ev"]
    # ---- doublets (f' >= CUT), exactly as src/31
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
    ent = ent[~ent["CellID"].isin(dbl)].reset_index(drop=True)
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    ent.loc[ent["clone"] == "__none__", "n_C"] = 0
    pairs = D.modal_shares(ent, "fork", E["U"], "obs")
    pairs = pairs[(pairs["n10"] >= MINC) & pairs["F"].notna()].copy()
    pairs["s10"] = pairs["s10"].fillna(0)
    pairs = pairs[pairs["s10"] >= 0.1].copy()
    pairs["band"] = np.where(pairs["s10"] >= 0.5, "high", "mid")
    fp = pairs["F"].str.split("|", expand=True)
    pairs["d"] = fp[0].astype(int); pairs["prefix"] = fp[1]
    xy = fp[2].str.split("/", expand=True); pairs["x"] = xy[0]; pairs["y"] = xy[1]
    print(f"[pairs] {group}: {len(dbl):,} doublets removed; {len(pairs):,} pairs (high {int((pairs['band'] == 'high').sum())}),"
          f" {time.time() - t0:.0f}s", flush=True)

    # ---- branch of every qualifying molecule in those clone x tape pairs
    clone = E["clone"]
    m = mol[~mol["CellID"].isin(dbl)][EK + SITES + ["n_UMI"]].copy()
    m["clone"] = m["CellID"].map(clone).fillna("__none__")
    m = m.merge(pairs[["clone", "TargetBC", "d", "prefix", "x", "y"]], on=["clone", "TargetBC"])
    S = np.stack([m[s].fillna("").to_numpy(dtype=object) for s in SITES], axis=1)
    pre = np.array([".".join(r[:d]) for r, d in zip(S, m["d"].to_numpy())], dtype=object)
    at = np.array([r[d] for r, d in zip(S, m["d"].to_numpy())], dtype=object)
    ok = pre == m["prefix"].to_numpy()
    m["br"] = np.where(ok & (at == m["x"].to_numpy()), "x", np.where(ok & (at == m["y"].to_numpy()), "y", "amb"))
    cb = (m[m["br"] != "amb"].groupby(["clone", "TargetBC", "CellID", "br"])["n_UMI"].sum().unstack("br")
          .reindex(columns=["x", "y"]).fillna(0).rename(columns={"x": "ux", "y": "uy"}).reset_index())
    cb.columns.name = None
    cov = cb.assign(hx=cb["ux"] > 0, hy=cb["uy"] > 0).groupby(["clone", "TargetBC"])[["hx", "hy"]].sum()
    pairs = pairs.merge(cov.rename(columns={"hx": "cells_x", "hy": "cells_y"}).reset_index(), on=["clone", "TargetBC"],
                        how="left")
    pairs["A"] = np.where(pairs["cells_x"] >= pairs["cells_y"], pairs["x"], pairs["y"])
    pairs["B"] = np.where(pairs["cells_x"] >= pairs["cells_y"], pairs["y"], pairs["x"])
    cb = cb.merge(pairs[["clone", "TargetBC", "x", "A"]], on=["clone", "TargetBC"])
    swap = cb["A"] != cb["x"]
    cb["UA"] = np.where(swap, cb["uy"], cb["ux"]); cb["UB"] = np.where(swap, cb["ux"], cb["uy"])

    # ---- Park's winner, labelled
    cells = ent[ent["n_C"] >= MINC][EK + ["clone"]].merge(pairs[["clone", "TargetBC", "d", "prefix", "A", "B"]],
                                                          on=["clone", "TargetBC"])
    w = cells.merge(ev[EK + SITES], on=EK, how="left")
    Sw = np.stack([w[s].fillna("").to_numpy(dtype=object) for s in SITES], axis=1)
    has = w[SITES[0]].notna().to_numpy()
    prew = np.array([".".join(r[:d]) for r, d in zip(Sw, w["d"].to_numpy())], dtype=object)
    atw = np.array([r[d] for r, d in zip(Sw, w["d"].to_numpy())], dtype=object)
    okw = has & (prew == w["prefix"].to_numpy())
    w["win"] = np.where(okw & (atw == w["A"].to_numpy()), "A", np.where(okw & (atw == w["B"].to_numpy()), "B", "amb"))
    w = w.merge(cb[["clone", "TargetBC", "CellID", "UA", "UB"]], on=["clone", "TargetBC", "CellID"], how="left")
    w[["UA", "UB"]] = w[["UA", "UB"]].fillna(0)

    # ---- per pair
    rows = []
    for (c, z), g in w.groupby(["clone", "TargetBC"]):
        nA, nB, nAmb = int((g["win"] == "A").sum()), int((g["win"] == "B").sum()), int((g["win"] == "amb").sum())
        both = g[(g["UA"] > 0) & (g["UB"] > 0)]
        phi = both["UB"].sum() / (both["UA"].sum() + both["UB"].sum()) if len(both) else np.nan
        ab = g[g["win"].isin(["A", "B"])]
        Uab = (ab["UA"] + ab["UB"]).astype(int).to_numpy()
        rhat = float(p_b_wins(Uab[Uab > 0], phi).mean()) if (len(ab) and np.isfinite(phi) and (Uab > 0).any()) else np.nan
        if len(both) >= 2 and np.isfinite(phi) and 0 < phi < 1:
            Uc = (both["UA"] + both["UB"]).to_numpy()
            Dsp = float(((both["UB"] - Uc * phi) ** 2 / (Uc * phi * (1 - phi))).sum() / (len(both) - 1))
        else:
            Dsp = np.nan
        rows.append({"clone": c, "TargetBC": z, "cells": len(g), "win_A": nA, "win_B": nB, "win_amb": nAmb,
                     "r": nB / (nA + nB) if nA + nB else np.nan, "r_hat": rhat, "phi_hat": phi, "D": Dsp,
                     "both_cells": len(both), "keepA_missing": int(((g["UA"] == 0) & (g["UB"] > 0)).sum()),
                     "phi_c": (both["UB"] / (both["UA"] + both["UB"])).to_numpy()})
    R = pd.DataFrame(rows).merge(pairs[["clone", "TargetBC", "band", "s10", "d", "F"]], on=["clone", "TargetBC"])
    q = pd.read_csv(os.path.join(RES, f"k3d_pairs_{group}.tsv.gz"), sep="\t", usecols=["clone", "TargetBC", "F", "Q"])
    R = R.merge(q.rename(columns={"F": "F28"}), on=["clone", "TargetBC"], how="left")
    R.loc[R["F28"] != R["F"], "Q"] = np.nan
    R["amb_share"] = R["win_amb"] / R["cells"]
    n_entries = len(ent)
    out = {"group": group, "doublets_removed": len(dbl), "entries_after": int(n_entries), "pairs": int(len(R)), "bands": {}}
    for band in ("high", "mid"):
        b = R[R["band"] == band]
        if not len(b):
            out["bands"][band] = {"pairs": 0}
            continue
        phis = np.concatenate([x for x in b["phi_c"]]) if len(b) else np.array([])

        def med(col, sub=b):
            v = sub[col].dropna()
            return float(v.median()) if len(v) else None

        def iqr(col, sub=b):
            v = sub[col].dropna()
            return [float(v.quantile(0.25)), float(v.quantile(0.75))] if len(v) else None
        qlo, qhi = b[b["Q"] < 0.05], b[b["Q"] >= 0.05]
        out["bands"][band] = {
            "pairs": int(len(b)), "cells": int(b["cells"].sum()), "win_A": int(b["win_A"].sum()), "win_B": int(b["win_B"].sum()),
            "win_amb": int(b["win_amb"].sum()), "amb_share_median": med("amb_share"),
            "r_median": med("r"), "r_iqr": iqr("r"), "r_hat_median": med("r_hat"), "phi_hat_median": med("phi_hat"),
            "D_median": med("D"), "D_gt3_pct": float(100 * (b["D"].dropna() > 3).mean()) if b["D"].notna().any() else None,
            "r_minus_rhat_median": med("dr", b.assign(dr=b["r"] - b["r_hat"])),
            "entries_flipped": int(b["win_B"].sum()), "entries_flipped_pct_of_arm": float(100 * b["win_B"].sum() / n_entries),
            "keepA_missing_pct_median": med("km", b.assign(km=100 * b["keepA_missing"] / b["cells"])),
            "delta0_pct": float(100 * (b["d"] == 0).mean()),
            "Q_lt_0.05": {"pairs": int(len(qlo)), "r_median": med("r", qlo)},
            "Q_ge_0.05": {"pairs": int(len(qhi)), "r_median": med("r", qhi)},
            "Q_missing": int(b["Q"].isna().sum()),
            "phi_c_hist": np.histogram(phis, bins=PB)[0].tolist(),
            "per_pair": b[["s10", "r", "r_hat", "phi_hat", "D", "Q", "amb_share"]].round(4).replace({np.nan: None})
                         .to_dict(orient="list")}
        print(f"[{band}] {json.dumps({k: v for k, v in out['bands'][band].items() if k not in ('per_pair', 'phi_c_hist')})}",
              flush=True)
    out["abandon_high_amb_gt_0.3"] = bool((out["bands"]["high"].get("amb_share_median") or 0) > 0.3)
    out["runtime_s"] = time.time() - t0
    R.drop(columns=["phi_c"]).to_csv(os.path.join(RES, f"k4_pairs_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k4_{group}.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
