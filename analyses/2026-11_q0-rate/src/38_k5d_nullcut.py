"""Q0 K5d (approved by Justin 2026-11-10; notes/q0_draft.md "PROPOSAL (2026-11-10): K5d"): a psi_large cut set by the
contamination null.

Input, descent, psi_large and the scoring rule are src/35 (K5a') unchanged (its functions are imported):
  psi_large = m^wc / max(n_g^wc, n_h^wc) over well-captured cells (U_cz >= 10); scored iff min n^wc >= 5 and m >= 3.
Null world b = 1..B (B = 20), two recipient laws:
  "uniform": each non-top molecule (rank >= 1) moved to a cell drawn uniformly, with replacement, from all evaluable cells of its
             capture on that tape (src/35 uniform_recipients); top molecules stay.
  "U":       the same, recipient drawn with probability proportional to its tape UMIs U_c (sensitivity).
F(c) = (1/B) sum_b #{scored null pairs with psi_large >= c}, c on {0.05, ..., 0.95}.
c* = smallest c with F(c) <= 1 (None if none); c*_U likewise; c_apply = max(c*, c*_U).  Call iff scored and psi_large >= c_apply.
Split-half stability: c* from draws 1-10 vs 11-20.
Same-clone doublet bound per called pair: psi_hd = hbar_C * n_S / n_C, hbar_C = mean over the clone's eligible cells on the tape
of h(cap, C) = d_cap * w_C,cap, d_cap = H_cap / (1 - sum_j w_j^2) (as src/37); n_S = all cells on the smaller (by n^wc) branch,
n_C = eligible cells of C on the tape.  Flag iff psi_large < 3 psi_hd.
Abandon: < 80% of K4 high-band forks at psi_large >= c_apply in any arm; or |c*(1-10) - c*(11-20)| > 0.10.
Writes results/k5d_<group>.json (aggregates) and results/k5d_pairs_<group>.tsv.gz (GITIGNORED).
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
_spec = importlib.util.spec_from_file_location("k5a", os.path.join(HERE, "35_blacklist_describe.py"))
A = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A)
D, EK, MINC, WC, CUT = A.D, A.EK, A.MINC, A.WC, A.CUT
B, SEED, BUDGET = 20, 9112026 + 38, 1.0
GRID = np.round(np.arange(0.05, 0.951, 0.05), 2)


def weighted_recipients(mols, ent, rng):
    """As src/35 uniform_recipients, but the recipient is drawn with probability proportional to its tape UMIs U."""
    pool = {k: (g["CellID"].to_numpy(), np.cumsum(g["U"].to_numpy(float))) for k, g in ent.groupby(["cap", "TargetBC"])}
    new = mols["CellID"].to_numpy().copy()
    for (cap, z), idx in mols.groupby(["cap", "TargetBC"]).indices.items():
        pc = pool.get((cap, z))
        if pc is None or pc[1][-1] <= 0:
            continue
        cells, cw = pc
        new[idx] = cells[np.searchsorted(cw, rng.random(len(idx)) * cw[-1], side="right").clip(max=len(cells) - 1)]
    return new


def exceed(x):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    return np.array([(x >= c - 1e-12).sum() for c in GRID], dtype=float)


def cstar(F):
    ok = np.where(F <= BUDGET)[0]
    return float(GRID[ok[0]]) if len(ok) else None


def main(group):
    t0 = time.time()
    E = D.build_entries(group, t0)
    ent, kept, Smol = E["ent"], E["kept"], E["Smol"]
    # doublets (f' >= CUT), as src/31 / src/35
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
    cellcap = pd.Series(pc.index.str.split("-1_", n=1).str[1], index=pc.index)
    Hcap = cellcap[cellcap.index.isin(dbl)].value_counts() / cellcap.value_counts()
    ent = ent[~ent["CellID"].isin(dbl)].reset_index(drop=True)
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    ent.loc[ent["clone"] == "__none__", "n_C"] = 0
    elig = ent[ent["n_C"] >= MINC][EK + ["clone", "cap", "U"]]
    km = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d", "rank"]].merge(elig, on=EK)
    Sk = Smol[km["mid"].to_numpy()]
    for i in range(6):
        km[f"S{i}"] = Sk[:, i]
    km["wc"] = km["U"] >= WC
    # same-clone doublet rate h(cap, C), as src/37
    cells = ent.drop_duplicates("CellID")[["CellID", "clone", "cap"]]
    w = cells.groupby(["cap", "clone"]).size() / cells.groupby("cap").size()
    h = {}
    for cap, wc in w.groupby(level=0):
        wv = wc.droplevel(0)
        s2 = float((wv[wv.index != "__none__"] ** 2).sum())
        dcap = float(Hcap.get(cap, 0.0)) / max(1 - s2, 1e-6)
        for cl, ww in wv.items():
            h[(cap, cl)] = dcap * float(ww)
    el = elig.copy()
    el["h"] = [h.get((c, cl), 0.0) for c, cl in zip(el["cap"], el["clone"])]
    hbar = el.groupby(["clone", "TargetBC"]).agg(hbar=("h", "mean"), nC=("h", "size"))
    print(f"[input] {group}: {len(dbl):,} doublets; {len(elig):,} eligible entries; {len(km):,} molecules; "
          f"{time.time() - t0:.0f}s", flush=True)

    # observed
    P, _ = A.descend(km)
    sc = P[P["scored"]].drop(columns=["cells"]).copy()
    print(f"[observed] {len(sc):,} scored pairs, {time.time() - t0:.0f}s", flush=True)
    # K4 positive control
    k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{group}.tsv.gz"), sep="\t", usecols=["clone", "TargetBC", "band", "F"],
                     keep_default_na=False)
    k4 = k4[k4["band"] == "high"].copy()
    f3 = k4["F"].str.split("|", expand=True)
    k4["k"] = f3[0].astype(int) + 1; k4["parent"] = f3[1]
    ab = f3[2].str.split("/", expand=True); k4["child_x"] = ab[0]; k4["child_y"] = ab[1]
    k4["isK4"] = True
    kk = ["clone", "TargetBC", "k", "parent", "child_x", "child_y"]
    sc = sc.merge(k4[kk + ["isK4"]], on=kk, how="left")
    sc["isK4"] = sc["isK4"].fillna(False).astype(bool)
    k4psi = P.merge(k4[kk], on=kk)["psi_large"].to_numpy()          # all K4 forks (scored or not)

    # null draws
    attr = elig.drop_duplicates(EK).set_index(EK)
    nt = (km["rank"] >= 1).to_numpy()
    ent_pool = ent[["CellID", "cap", "TargetBC", "U"]]
    draws = {"uniform": [], "U": []}
    nscored = {"uniform": [], "U": []}
    maxpsi = {"uniform": [], "U": []}
    for law in ("uniform", "U"):
        for b in range(B):
            rng = np.random.default_rng([SEED, b, 0 if law == "uniform" else 1])
            sh = km.copy()
            mv = sh[nt]
            sh.loc[nt, "CellID"] = (A.uniform_recipients(mv, ent_pool, rng) if law == "uniform"
                                    else weighted_recipients(mv, ent_pool, rng))
            sh = sh.drop(columns=["clone", "U"]).join(attr[["clone", "U"]], on=EK)
            sh = sh[sh["clone"].notna()].reset_index(drop=True)
            sh["wc"] = sh["U"] >= WC
            Ps, _ = A.descend(sh)
            x = Ps.loc[Ps["scored"], "psi_large"].to_numpy() if len(Ps) else np.array([])
            draws[law].append(exceed(x))
            nscored[law].append(int(len(x)))
            maxpsi[law].append(float(np.nanmax(x)) if len(x) else None)
            print(f"[null {law} {b + 1}/{B}] {len(x):,} scored, max {maxpsi[law][-1]}, {time.time() - t0:.0f}s", flush=True)
    Fu = np.mean(draws["uniform"], axis=0); FU = np.mean(draws["U"], axis=0)
    cs, csU = cstar(Fu), cstar(FU)
    cs1 = cstar(np.mean(draws["uniform"][:B // 2], axis=0)); cs2 = cstar(np.mean(draws["uniform"][B // 2:], axis=0))
    capply = None if (cs is None or csU is None) else max(cs, csU)

    # calls + doublet bound
    sc = sc.join(hbar, on=["clone", "TargetBC"])
    xs = sc["nwc_x"] <= sc["nwc_y"]
    sc["nS"] = np.where(xs, sc["n_x"], sc["n_y"])
    sc["psi_hd"] = sc["hbar"] * sc["nS"] / sc["nC"]
    sc["called"] = (sc["psi_large"] >= capply - 1e-12) if capply is not None else False
    sc["flag_hd"] = sc["called"] & (sc["psi_large"] < 3 * sc["psi_hd"])
    obs = exceed(sc["psi_large"])
    nk4 = len(k4)
    k4_ge = int((k4psi >= capply - 1e-12).sum()) if capply is not None else 0
    gi = lambda c: int(np.argmin(np.abs(GRID - c))) if c is not None else None
    obs_ca = int(sc["called"].sum())
    Fcs = float(Fu[gi(cs)]) if cs is not None else None
    split_bad = (cs1 is None or cs2 is None or abs(cs1 - cs2) > 0.10 + 1e-9)
    out = {"group": group, "B": B, "grid": GRID.tolist(), "budget_pairs": BUDGET,
           "observed_scored": int(len(sc)), "observed_ge": obs.astype(int).tolist(),
           "F_uniform": Fu.round(3).tolist(), "F_U": FU.round(3).tolist(),
           "F_uniform_min": np.min(draws["uniform"], axis=0).tolist(), "F_uniform_max": np.max(draws["uniform"], axis=0).tolist(),
           "F_U_min": np.min(draws["U"], axis=0).tolist(), "F_U_max": np.max(draws["U"], axis=0).tolist(),
           "null_scored_per_draw_mean": {k: float(np.mean(v)) for k, v in nscored.items()},
           "null_max_psi_large": {k: [m for m in v] for k, v in maxpsi.items()},
           "c_star": cs, "c_star_U": csU, "c_apply": capply, "c_star_half1": cs1, "c_star_half2": cs2,
           "F_at_c_star": Fcs, "F_U_at_c_star_U": float(FU[gi(csU)]) if csU is not None else None,
           "F_at_c_apply": float(Fu[gi(capply)]) if capply is not None else None,
           "observed_called": obs_ca, "observed_called_pct": float(100 * obs_ca / max(len(sc), 1)),
           "obs_over_F_at_c_star": (float(obs[gi(cs)] / Fcs) if (cs is not None and Fcs and Fcs > 0) else None),
           "observed_ge_0.5": int(obs[gi(0.5)]),
           "K4_forks": nk4, "K4_ge_c_apply": k4_ge, "K4_pct": float(100 * k4_ge / max(nk4, 1)),
           "K4_psi_large": np.round(k4psi, 4).tolist(),
           "flagged_hd": int(sc["flag_hd"].sum()),
           "psi_hd_called_median": float(sc.loc[sc["called"], "psi_hd"].median()) if obs_ca else None,
           "psi_hd_called_max": float(sc.loc[sc["called"], "psi_hd"].max()) if obs_ca else None,
           "called_by_level": sc.loc[sc["called"], "k"].value_counts().sort_index().to_dict(),
           "abandon_K4": bool(k4_ge < 0.8 * nk4), "abandon_split_half": bool(split_bad),
           "runtime_s": time.time() - t0}
    out["abandon"] = out["abandon_K4"] or out["abandon_split_half"]
    if group == "Initial":
        out["initial_at_0.5"] = {"called": int((sc["psi_large"] >= 0.5).sum()),
                                 "flagged_hd": int(((sc["psi_large"] >= 0.5) & (sc["psi_large"] < 3 * sc["psi_hd"])).sum())}
    sc.to_csv(os.path.join(RES, f"k5d_pairs_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k5d_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list)}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
