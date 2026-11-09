"""Q0 K5a (approved by Justin 2026-11-09; notes/q0_draft.md "PROPOSAL (2026-11-09): K5"): describe the co-occurrence share of
sibling branches in the prefix descent.  Nothing is blacklisted.

Input per (clone C, tape z): cells of C with doublets removed (f' >= 0.3, as src/31/33), clones >= 20 evaluable cells on z;
molecules = src/28 build_entries kept set (molecule rule, prefix rule, 1-nt variant collapse).  U_cz from src/28.
Descent, every branch: at level k = 1..6, parent = sites[:k-1], child = site k.  Coverage n_g = cells with >= 1 molecule on
branch parent+g; n_g^wc = the same among well-captured cells (U_cz >= 10).
Sibling pair (g, h) under one parent: m = cells with molecules on both; psi = (well-captured cells with both) / min(n_g^wc, n_h^wc).
Scored iff min(n_g^wc, n_h^wc) >= 5 and m >= 3; pairs with m >= 1 failing that are "too small"; pairs with m = 0 "never".
Descriptors: Q of the smaller branch (share of OTHER clones' cells in C's captures holding a kept molecule with that prefix);
median UMI ratio (cell tape UMIs / arm median, all cells as src/31) of the co-occurring cells; K4 high-band fork flag.
Shuffled reference (B = 1; disclosed): non-top kept molecules reassigned to cells drawn uniformly from ALL cells of the capture x
tape (corrected 2026-11-09; the first version permuted among original carriers only, an invalid null), psi recomputed.
K5a' (re-proposal approved 2026-11-09): psi_large = (well-captured cells with both) / max(n_g^wc, n_h^wc) added; the
copy vs contamination split is read on psi_large (psi above = psi_small).
Writes results/k5a_<group>.json (aggregates) and results/k5a_pairs_<group>.tsv.gz (GITIGNORED: clone, tape, prefixes).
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
SITES, MINC, EK = D.SITES, D.MINC, D.EK
CUT, WC, MINWC, MINM, SEED = 0.3, 10, 5, 3, 9112026 + 35
PSB = np.linspace(0, 1, 21)


def extend(parent, child):
    return np.where(parent == "", child, parent + "." + child)


def descend(M):
    """M: molecules with CellID, TargetBC, clone, wc, d, S0..S5.  Returns sibling-pair table over all levels and parent counts."""
    out, totals = [], []
    parent = np.full(len(M), "", dtype=object)
    S = [M[f"S{i}"].to_numpy(dtype=object) for i in range(6)]
    d = M["d"].to_numpy()
    for k in range(1, 7):
        sel = d >= k
        if not sel.any():
            break
        child = S[k - 1]
        g = pd.DataFrame({"clone": M["clone"].to_numpy()[sel], "TargetBC": M["TargetBC"].to_numpy()[sel],
                          "parent": parent[sel], "child": child[sel], "CellID": M["CellID"].to_numpy()[sel],
                          "wc": M["wc"].to_numpy()[sel]})
        g = g.drop_duplicates(["clone", "TargetBC", "parent", "child", "CellID"])
        key = ["clone", "TargetBC", "parent"]
        cov = g.groupby(key + ["child"]).agg(n=("CellID", "size"), nwc=("wc", "sum")).reset_index()
        nc = cov.groupby(key).size()
        totals.append({"k": k, "pairs_total": int((nc * (nc - 1) // 2).sum())})
        g["nch"] = g.groupby(key + ["CellID"])["child"].transform("size")
        mm = g[g["nch"] >= 2][key + ["CellID", "child", "wc"]]
        pr = mm.merge(mm, on=key + ["CellID"], suffixes=("_x", "_y"))
        pr = pr[pr["child_x"] < pr["child_y"]]
        agg = pr.groupby(key + ["child_x", "child_y"]).agg(m=("CellID", "size"), mwc=("wc_x", "sum")).reset_index()
        cells = pr.groupby(key + ["child_x", "child_y"])["CellID"].apply(list).rename("cells").reset_index()
        agg = agg.merge(cells, on=key + ["child_x", "child_y"])
        for side in ("x", "y"):
            agg = agg.merge(cov.rename(columns={"child": f"child_{side}", "n": f"n_{side}", "nwc": f"nwc_{side}"}),
                            on=key + [f"child_{side}"])
        agg["k"] = k
        out.append(agg)
        parent = np.where(sel, extend(parent, child), parent)
    P = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    if len(P):
        P["minwc"] = P[["nwc_x", "nwc_y"]].min(axis=1)
        P["maxwc"] = P[["nwc_x", "nwc_y"]].max(axis=1)
        P["psi"] = np.where(P["minwc"] > 0, P["mwc"] / P["minwc"].clip(lower=1), np.nan)          # psi_small
        P["psi_large"] = np.where(P["maxwc"] > 0, P["mwc"] / P["maxwc"].clip(lower=1), np.nan)
        P["scored"] = (P["minwc"] >= MINWC) & (P["m"] >= MINM)
    return P, pd.DataFrame(totals)


def uniform_recipients(mols, ent, rng):
    """K5c' / K5a' corrected reference: each molecule is reassigned to a cell drawn uniformly (with replacement) from ALL cells
    of its capture evaluable on that tape (rows of ent), not only from cells that already held a second molecule."""
    pool = {k: g["CellID"].to_numpy() for k, g in ent.groupby(["cap", "TargetBC"])}
    new = mols["CellID"].to_numpy().copy()
    for (cap, z), idx in mols.groupby(["cap", "TargetBC"]).indices.items():
        cells = pool.get((cap, z))
        if cells is not None and len(cells):
            new[idx] = cells[rng.integers(len(cells), size=len(idx))]
    return new


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    E = D.build_entries(group, t0)
    ent, kept, Smol, clone = E["ent"], E["kept"], E["Smol"], E["clone"]
    # doublets (f' >= CUT), as src/31
    e0 = ent.copy()
    e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    e0.loc[e0["clone"] == "__none__", "n_C"] = 0
    car = e0[(e0["n_C"] >= MINC) & e0["fork"].notna()]
    mode = (car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    mode = mode[mode["k"] >= 3].rename(columns={"fork": "F0"})
    e0 = e0.merge(mode[["clone", "TargetBC", "F0"]], on=["clone", "TargetBC"], how="left")
    e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F0"])
    pc = e0.groupby("CellID").agg(n=("Y", "size"), yf=("foreign", "sum"), Utot=("U", "sum"))
    pc["ratio"] = pc["Utot"] / pc["Utot"].median()
    dbl = set(pc.index[(pc["yf"] / pc["n"]) >= CUT])
    ent = ent[~ent["CellID"].isin(dbl)].reset_index(drop=True)
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    ent.loc[ent["clone"] == "__none__", "n_C"] = 0
    elig = ent[ent["n_C"] >= MINC][EK + ["clone", "cap", "U"]]
    # molecules of eligible entries
    km = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d", "rank"]].merge(elig, on=EK)
    Sk = Smol[km["mid"].to_numpy()]
    for i in range(6):
        km[f"S{i}"] = Sk[:, i]
    km["wc"] = km["U"] >= WC
    print(f"[input] {group}: {len(dbl):,} doublets removed; {len(elig):,} eligible entries, {len(km):,} molecules, "
          f"{time.time() - t0:.0f}s", flush=True)
    P, tot = descend(km)
    print(f"[descent] {len(P):,} co-occurring sibling pairs, {int(P['scored'].sum()):,} scored, {time.time() - t0:.0f}s",
          flush=True)

    # Q of the smaller branch (scored pairs)
    sc = P[P["scored"]].copy()
    small_x = sc["nwc_x"] <= sc["nwc_y"]
    sc["small"] = np.where(small_x, sc["child_x"], sc["child_y"])
    sc["full"] = extend(sc["parent"].to_numpy(dtype=object), sc["small"].to_numpy(dtype=object))
    need = sc[["TargetBC", "k", "full"]].drop_duplicates()
    allm = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d"]].copy()
    allm["clone"] = allm["CellID"].map(clone).fillna("__none__")
    allm["cap"] = allm["CellID"].str.split("-1_", n=1).str[1]
    Sa = Smol[allm["mid"].to_numpy()]
    par = np.full(len(allm), "", dtype=object)
    hits = []
    for k in range(1, 7):
        sel = allm["d"].to_numpy() >= k
        par = np.where(sel, extend(par, Sa[:, k - 1]), par)
        nk = need[need["k"] == k]
        if not len(nk):
            continue
        h = allm.loc[sel, ["CellID", "TargetBC", "clone", "cap"]].assign(full=par[sel], k=k).merge(nk, on=["TargetBC", "k", "full"])
        hits.append(h.drop_duplicates(["CellID", "TargetBC", "k", "full"]))
    hits = pd.concat(hits, ignore_index=True)
    hc = hits.groupby(["TargetBC", "k", "full", "cap", "clone"]).size().rename("h").reset_index()
    den = ent.groupby(["TargetBC", "cap", "clone"]).size().rename("e").reset_index()
    ccap = {c: set(g["cap"]) for c, g in elig.groupby("clone")}
    hidx = {kk: g for kk, g in hc.groupby(["TargetBC", "k", "full"])}
    didx = {kk: g for kk, g in den.groupby("TargetBC")}
    qv = []
    for r in sc.itertuples(index=False):
        caps = ccap.get(r.clone, set())
        hg = hidx.get((r.TargetBC, r.k, r.full))
        hh = 0 if hg is None else hg.loc[hg["cap"].isin(caps) & (hg["clone"] != r.clone), "h"].sum()
        dg = didx.get(r.TargetBC)
        dd = 0 if dg is None else dg.loc[dg["cap"].isin(caps) & (dg["clone"] != r.clone), "e"].sum()
        qv.append(hh / dd if dd else np.nan)
    sc["Q"] = qv
    rat = pc["ratio"]
    sc["umi_ratio_med"] = [float(np.median(rat.reindex(c).to_numpy())) for c in sc["cells"]]
    # K4 positive controls
    k4p = os.path.join(RES, f"k4_pairs_{group}.tsv.gz")
    k4 = pd.read_csv(k4p, sep="\t", usecols=["clone", "TargetBC", "band", "F"], keep_default_na=False)
    k4 = k4[k4["band"] == "high"].copy()
    f3 = k4["F"].str.split("|", expand=True)
    k4["k"] = f3[0].astype(int) + 1; k4["parent"] = f3[1]
    ab = f3[2].str.split("/", expand=True); k4["child_x"] = ab[0]; k4["child_y"] = ab[1]
    k4["isK4"] = True
    Pk = P.merge(k4[["clone", "TargetBC", "k", "parent", "child_x", "child_y", "isK4"]],
                 on=["clone", "TargetBC", "k", "parent", "child_x", "child_y"], how="left")
    Pk["isK4"] = Pk["isK4"].fillna(False).astype(bool)
    k4rows = Pk[Pk["isK4"]]
    sc = sc.merge(k4[["clone", "TargetBC", "k", "parent", "child_x", "child_y", "isK4"]],
                  on=["clone", "TargetBC", "k", "parent", "child_x", "child_y"], how="left")
    sc["isK4"] = sc["isK4"].fillna(False).astype(bool)
    k4_rec = int(((k4rows["scored"]) & (k4rows["psi"] >= 0.3)).sum())

    # shuffled reference: permute non-top kept molecules among cells within capture x tape
    sh = km.copy()
    nt = (sh["rank"] >= 1).to_numpy()
    sh.loc[nt, "CellID"] = uniform_recipients(sh[nt], ent, rng)   # corrected 2026-11-09: uniform over all cells, not carriers
    attr = elig.drop_duplicates(EK).set_index(EK)
    sh = sh.drop(columns=["clone", "U"]).join(attr[["clone", "U"]], on=EK)
    sh = sh[sh["clone"].notna()].reset_index(drop=True)            # recipients outside eligible clones leave the descent
    sh["wc"] = sh["U"] >= WC
    Ps, _ = descend(sh)

    def bands(x):
        x = x.dropna()
        return {"[0,.05)": int((x < 0.05).sum()), "[.05,.2)": int(((x >= 0.05) & (x < 0.2)).sum()),
                "[.2,.5)": int(((x >= 0.2) & (x < 0.5)).sum()), "[.5,1]": int((x >= 0.5).sum())}
    PB2 = np.linspace(0, 1, 21)
    shs = Ps[Ps["scored"]] if len(Ps) else Ps
    out_extra = {
        "scored_bands_large": bands(sc["psi_large"]),
        "by_level_large": {lab: bands(sc.loc[sel, "psi_large"]) for lab, sel in
                           (("1", sc["k"] == 1), ("2", sc["k"] == 2), (">=3", sc["k"] >= 3))},
        "by_Q_large": {lab: bands(sc.loc[sel, "psi_large"]) for lab, sel in
                       (("Q<0.05", sc["Q"] < 0.05), ("Q>=0.05", sc["Q"] >= 0.05), ("Q n/a", sc["Q"].isna()))},
        "K4_psi_large": Pk.loc[Pk["isK4"], "psi_large"].round(4).tolist(),
        "shuffled_bands_large": bands(shs["psi_large"]) if len(shs) else {},
        "shuffled_max_psi_large": float(shs["psi_large"].max()) if len(shs) else None,
        "hist2d_obs": np.histogram2d(sc["psi"].fillna(0), sc["psi_large"].fillna(0), bins=[PB2, PB2])[0].tolist(),
        "hist2d_shuf": np.histogram2d(shs["psi"].fillna(0), shs["psi_large"].fillna(0), bins=[PB2, PB2])[0].tolist()
        if len(shs) else [],
        "shuffled_per_pair": shs[["k", "psi", "psi_large"]].round(4).to_dict(orient="list") if len(shs) else {}}
    out = {"group": group, "doublets_removed": len(dbl), "eligible_entries": int(len(elig)),
           "pairs_total": int(tot["pairs_total"].sum()), "pairs_total_by_level": tot.to_dict(orient="list"),
           "co_occurring": int(len(P)), "never": int(tot["pairs_total"].sum() - len(P)),
           "too_small": int((~P["scored"]).sum()), "scored": int(P["scored"].sum()),
           "scored_bands": bands(sc["psi"]), "by_level": {}, "by_Q": {},
           "K4_high_forks": int(len(k4)), "K4_found_as_pairs": int(len(k4rows)),
           "K4_scored": int(k4rows["scored"].sum()), "K4_recovered_psi_ge_0.3": k4_rec,
           "K4_psi": k4rows["psi"].round(4).tolist(),
           "abandon_K4_lt_80pct": bool(len(k4) > 0 and k4_rec < 0.8 * len(k4)),
           "shuffled_scored": int(Ps["scored"].sum()) if len(Ps) else 0,
           "shuffled_max_psi": float(Ps.loc[Ps["scored"], "psi"].max()) if len(Ps) and Ps["scored"].any() else None,
           "hist": {}}
    for lab, sel in (("1", sc["k"] == 1), ("2", sc["k"] == 2), (">=3", sc["k"] >= 3)):
        out["by_level"][lab] = {"scored": int(sel.sum()), **bands(sc.loc[sel, "psi"])}
        ssel = (Ps["k"] == int(lab)) if lab != ">=3" else (Ps["k"] >= 3)
        out["hist"][lab] = {"obs": np.histogram(sc.loc[sel, "psi"].dropna(), bins=PSB)[0].tolist(),
                            "shuf": np.histogram(Ps.loc[Ps["scored"] & ssel, "psi"].dropna(), bins=PSB)[0].tolist()
                            if len(Ps) else []}
    for lab, sel in (("Q<0.05", sc["Q"] < 0.05), ("Q>=0.05", sc["Q"] >= 0.05), ("Q n/a", sc["Q"].isna())):
        out["by_Q"][lab] = {"scored": int(sel.sum()), **bands(sc.loc[sel, "psi"])}
    out.update(out_extra)
    out["per_pair"] = sc[["k", "psi", "psi_large", "minwc", "maxwc", "m", "Q", "umi_ratio_med", "isK4"]].round(4).replace({np.nan: None}).to_dict(orient="list")
    out["runtime_s"] = time.time() - t0
    sc.drop(columns=["cells"]).to_csv(os.path.join(RES, f"k5a_pairs_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k5a_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("per_pair", "hist", "K4_psi", "pairs_total_by_level",
                                                                "hist2d_obs", "hist2d_shuf", "shuffled_per_pair")}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
