"""Q0 Step 1c, Stage 1 (approved by Justin 2026-11-17; notes/q0_draft.md "PROPOSAL (2026-11-17): Step 1c, Stages 1-2"):
the REFINED edit table, with each entry's array length, beside Park's report on the same entries.

Universe: Park's called cells in our EditTable x the 166 tapes, raw TAPE rows (as src/06, src/19).  One row per (cell, tape).
PARK report  = Step5 winner row (max n_UMI), exactly Step 1M.
REFINED report:
  1. molecule rule (n_UMI >= 2, omega >= 0.95), prefix rule, 1-nt variant collapse  -- src/28 build_entries, unchanged;
  2. doublet cells removed (f' >= 0.3) and K6 units (labelled clone x tape, >= 2 cells) -- src/43 load, copied verbatim;
  3. K6 at (half, 0.05, 2) via src/45 run_batch, unchanged.  Outside K6's units: the UMI rule over kept molecules
     (n_UMI desc, deeper, key -- K6's own order), no K6 decision;
  4. JUNK FALLBACK, only for entries with no surviving clean edited molecule: the strongest junk / read-through molecule passing
     the same molecule rule (n_UMI desc, deeper, key), placed by its clean prefix h_1..h_d in its clone x tape K6 tree:
       A  on kept branches at every site            -> add back
       B  leaves the kept tree at a site <= d        -> missing
       C1 entry outside K6's units                   -> add back
       C2 prefix reaches a node/branch with no clean molecule -> add back
       D  junk token sits at a node where K6 dropped a sibling -> add back.
Per molecule: d = leading 7-nt sites (any 7-nt string is a write); m = monomer_num; censor
  ''  ordinary (first non-7-nt site empty, nothing junk after it)
  J   first non-7-nt site non-empty (junk token = write d+1)    -> Stage 3 term P(X >= d+1)
  R   read-through (note MONOMER_END)                          -> P(X >= d)
  H   first non-7-nt site empty, junk later (junk after a hole) -> ordinary entry (counted)
States: U d=0 | O m=6,1<=d<6 | F m=d=6 | C m=d<6 | P 1<=d<m<6 | X m>=7,d>=1 | J | R  (Step 1M's, extended).
Deferred counts: D1 = entry whose reported clean molecule has a qualifying junk molecule deeper (J: d_j+1, R/H: d_j) with an identical
shared prefix; D2 = junk-winner entry holding a qualifying clean edited molecule that sits on kept branches (placement A).
GATES (exact, else stop): G1 Park reports reproduce results/closed_<arm>.json; G2 the pipeline up to K6 reproduces
results/k6_<arm>.json at (half, 0.05, 2): doublets_removed, entries_all, changed / missing-added counts (src/49's 0.01-pt rule).
Writes results/refined_<arm>.tsv.gz (GITIGNORED: cell barcodes), results/refined_tapes_<arm>.tsv.gz (GITIGNORED: TargetBC),
results/refined_<arm>.json (aggregates + gates).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 64G --time 4:00:00 \
      analyses/2026-11_q0-rate/src/61_refined_table.py Mouse3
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
M6 = S.M                     # src/43
D = M6.D                     # src/28
K1 = D.K1                    # src/19
F, MM = K1.F, K1.M           # src/04 funnel, src/11
SITES, EK = F.SITES, ["CellID", "TargetBC"]
STATES_1M = ["U", "O", "F", "C", "P", "X"]
EDITED = ["O", "P", "C", "F", "X", "J", "R"]


# ------------------------------------------------------------------------------------------------------- per-row helpers
def classify(frame):
    """d = leading 7-nt sites; censor in {'', 'J', 'R', 'H'} (see docstring).  Rows must not be all-NA."""
    L = np.column_stack([frame[s].str.len().to_numpy() for s in SITES]).astype(int)
    not7 = L != 7
    j = np.where(not7.any(axis=1), np.argmax(not7, axis=1), 6)
    at = np.where(j < 6, L[np.arange(len(L)), np.minimum(j, 5)], 0)
    junk_any = ((L > 0) & (L != 7)).any(axis=1)
    rt = frame["note"].str.contains("MONOMER_END").to_numpy()
    cen = np.where(rt, "R", np.where(j == 6, "", np.where(at > 0, "J", np.where(junk_any, "H", ""))))
    return j.astype(int), cen.astype(object)


def state(d, m, cen):
    d, m, cen = np.asarray(d), np.asarray(m), np.asarray(cen, dtype=object)
    st = np.full(len(d), "", dtype=object)
    o = (cen == "") | (cen == "H")
    st[o & (d == 0)] = "U"
    st[o & (m == 6) & (d >= 1) & (d < 6)] = "O"
    st[o & (m == 6) & (d == 6)] = "F"
    st[o & (m == d) & (d >= 1) & (d < 6)] = "C"
    st[o & (d >= 1) & (d < m) & (m < 6)] = "P"
    st[o & (m >= 7) & (d >= 1)] = "X"
    st[cen == "J"] = "J"
    st[cen == "R"] = "R"
    return st


def rawkey(frame):
    """identical to src/20's raw key: sites joined by '|' + '|' + monomer_num (vectorised)."""
    return frame[SITES[0]].str.cat([frame[s] for s in SITES[1:]] + [frame["monomer_num"].astype(str)], sep="|")


def strongest(frame, dcol):
    """one row per entry: n_UMI desc, deeper, key asc."""
    f = frame.sort_values(EK + ["n_UMI", dcol, "key"], ascending=[True, True, False, False, True])
    return f.drop_duplicates(EK, keep="first")


# ------------------------------------------------------------------------------------------------------- inputs
def load_raw(group):
    """Exactly src/06 / src/19's universe: called cells in our EditTable x 166 tapes."""
    tset = set(F.tapes_166())
    et = pd.read_csv(os.path.join(F.OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0, usecols=[0])
    Fset = set(et.index)
    parts = []
    for label, path, cpath in F.GROUPS[group]:
        d, _ = F.load_member(label, path, cpath)
        parts.append(d[d["called"] & d["TargetBC"].isin(tset) & d["CellID"].isin(Fset)])
    return pd.concat(parts, ignore_index=True), sorted(tset), Fset


def load_k6(group, t0):
    """src/43 load, copied verbatim up to km (blind-spot columns omitted: not used by run_batch).  Also returns E and dbl."""
    E = D.build_entries(group, t0)
    ent, kept, Smol = E["ent"], E["kept"], E["Smol"]
    e0 = ent.copy()
    e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    e0.loc[e0["clone"] == "__none__", "n_C"] = 0
    car = e0[(e0["n_C"] >= M6.MINC_DBL) & e0["fork"].notna()]
    mode = (car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    mode = mode[mode["k"] >= 3].rename(columns={"fork": "F0"})
    e0 = e0.merge(mode[["clone", "TargetBC", "F0"]], on=["clone", "TargetBC"], how="left")
    e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F0"])
    pc = e0.groupby("CellID").agg(n=("Y", "size"), yf=("foreign", "sum"))
    dbl = set(pc.index[(pc["yf"] / pc["n"]) >= M6.CUT])
    ent = ent[~ent["CellID"].isin(dbl) & (ent["clone"] != "__none__")].reset_index(drop=True)
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    elig = ent[ent["n_C"] >= 2][EK + ["clone", "U", "n_C"]].reset_index(drop=True)
    km = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d", "n_UMI", "key"]].merge(elig, on=EK)
    Sk = Smol[km["mid"].to_numpy()]
    for i in range(6):
        km[f"S{i}"] = Sk[:, i]
    return E, dbl, elig, km.reset_index(drop=True)


def k2_table(group):
    return pd.concat([pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str},
                                  keep_default_na=False, na_values={"omega": [""]},
                                  usecols=["CellID", "TargetBC", "key", "n_UMI", "omega"])
                      for lab, _, _ in F.GROUPS[group]], ignore_index=True)


# ------------------------------------------------------------------------------------------------------- main
def main(group):
    t0 = time.time()
    out = {"group": group}

    # ---------------- PARK report + G1
    df, tapes, Fset = load_raw(group)
    df["allNA"] = (df[SITES].to_numpy() == "NA").all(axis=1)
    df["clean"] = MM.clean_mask(df)
    w = F.winners(df, "CellID").reset_index(drop=True)
    print(f"[raw] {len(df):,} rows, {len(w):,} entries (winners), {time.time() - t0:.0f}s", flush=True)
    wp = w[~w["allNA"]].reset_index(drop=True)
    pd_, pcen = classify(wp)
    pm = wp["monomer_num"].astype(int).to_numpy()
    pst = state(pd_, pm, pcen)
    keep1m = (pcen == "") & wp["clean"].to_numpy()                     # Step 1M: non-RT, junk-free (clean & not all-NA)
    J1 = json.load(open(os.path.join(RES, f"closed_{group}.json")))
    g1 = {"parsed_entries": int(len(wp)), "kept_nonrt_junkfree": int(keep1m.sum()),
          "state_counts": {s: int((keep1m & (pst == s)).sum()) for s in STATES_1M},
          "unclassified_kept": int((keep1m & (pst == "")).sum())}
    g1_pass = (g1["parsed_entries"] == J1["parsed_entries"] and g1["kept_nonrt_junkfree"] == J1["kept_nonrt_junkfree"]
               and all(g1["state_counts"][s] == J1["state_counts"][s] for s in STATES_1M)
               and g1["unclassified_kept"] == J1["unclassified_kept"])
    out["G1"] = {"pass": bool(g1_pass), "mine": g1, "recorded": {k: J1[k] for k in g1}}
    print(f"[G1] {'PASS' if g1_pass else 'FAIL'}: {g1} vs recorded "
          f"{ {k: J1[k] for k in g1} }", flush=True)
    if not g1_pass:
        json.dump(out, open(os.path.join(RES, f"refined_{group}.json"), "w"), indent=1)
        raise SystemExit("G1 failed -- stop")
    park = pd.DataFrame({"CellID": wp["CellID"].to_numpy(), "TargetBC": wp["TargetBC"].to_numpy(),
                         "p_d": pd_, "p_m": pm, "p_cen": pcen, "p_state": pst})
    # all-NA winners kept in the universe as p_state 'NA'
    wna = w[w["allNA"]]
    park = pd.concat([park, pd.DataFrame({"CellID": wna["CellID"].to_numpy(), "TargetBC": wna["TargetBC"].to_numpy(),
                                          "p_d": -1, "p_m": -1, "p_cen": "", "p_state": "NA"})], ignore_index=True)

    # per-tape junk concentration (Park winners; for the flagged-tape rule, merged across arms in src/62)
    jt = wp[pst == "J"].copy()
    jt["pos"] = pd_[pst == "J"]
    jt["tok"] = [r[p] for r, p in zip(jt[SITES].to_numpy(dtype=object), jt["pos"].to_numpy())]
    ed_t = pd.Series(np.isin(pst, ["O", "P", "C", "F", "X", "J"]), index=wp["TargetBC"]).groupby(level=0).sum()
    j_t = jt.groupby("TargetBC").size()
    modal = jt.groupby(["TargetBC", "pos", "tok"]).size().groupby(level=0).max()
    tapes_tab = pd.DataFrame({"edited_park": ed_t}).join(j_t.rename("junk_park")).join(modal.rename("junk_modal_pair"))
    tapes_tab = tapes_tab.fillna(0).astype(int).reset_index().rename(columns={"index": "TargetBC"})
    tapes_tab.to_csv(os.path.join(RES, f"refined_tapes_{group}.tsv.gz"), sep="\t", index=False)
    del jt

    # non-clean (junk / RT / hole), non-all-NA rows: the junk pool; clean rows of junk-winner entries: D2 pool
    jr = df[~df["clean"] & ~df["allNA"]][EK + SITES + ["monomer_num", "note"]].copy()
    win_clean = w[["CellID", "TargetBC", "clean"]].rename(columns={"clean": "win_clean"})
    cr = df[df["clean"]][EK + SITES + ["monomer_num", "note"]].merge(win_clean, on=EK)
    cr = cr[~cr["win_clean"]].drop(columns="win_clean")
    del df, w, wp
    k2 = k2_table(group)
    k2 = k2[k2["omega"] >= 0.95]
    def qualify(fr):
        fr = fr.copy()
        fr["key"] = rawkey(fr)
        fr = fr.merge(k2, on=EK + ["key"], how="inner")
        fr["d"], fr["cen"] = classify(fr)
        fr["m"] = fr["monomer_num"].astype(int)
        return fr.reset_index(drop=True)
    jr, cr = qualify(jr), qualify(cr)
    cr = cr[cr["d"] >= 1].reset_index(drop=True)
    del k2
    print(f"[pools] qualifying junk/RT/hole molecules {len(jr):,}; clean edited molecules in junk-winner entries {len(cr):,}; "
          f"{time.time() - t0:.0f}s", flush=True)

    # ---------------- REFINED pipeline up to K6 + G2
    E, dbl, elig, km = load_k6(group, t0)
    R = S.run_batch(km, sets=[S.M_BASE])
    conf, selb, rep, surv = R["res"][S.M_BASE]
    base, n_ent = R["base"], R["n_ent"]
    changed = (rep >= 0) & (rep != base)
    missing = rep < 0
    J6 = json.load(open(os.path.join(RES, f"k6_{group}.json")))
    r6 = [s for s in J6["settings"] if s["tie"] == "half" and s["tau"] == 0.05 and s["w_min"] == 2][0]
    ch_pct, mi_pct = 100 * changed.sum() / n_ent, 100 * missing.sum() / n_ent
    g2_pass = (len(dbl) == J6["doublets_removed"] and n_ent == r6["entries_all"]
               and abs(ch_pct - r6["changed_pct_all"]) < 0.01 and abs(mi_pct - r6["missing_added_pct_all"]) < 0.01)
    out["G2"] = {"pass": bool(g2_pass),
                 "mine": {"doublets_removed": len(dbl), "entries_all": int(n_ent), "changed": int(changed.sum()),
                          "missing_added": int(missing.sum()), "changed_pct": float(ch_pct), "missing_pct": float(mi_pct)},
                 "recorded": {"doublets_removed": J6["doublets_removed"], "entries_all": r6["entries_all"],
                              "changed_pct": r6["changed_pct_all"], "missing_pct": r6["missing_added_pct_all"]}}
    print(f"[G2] {'PASS' if g2_pass else 'FAIL'}: {out['G2']['mine']} vs {out['G2']['recorded']}, {time.time() - t0:.0f}s",
          flush=True)
    if not g2_pass:
        json.dump(out, open(os.path.join(RES, f"refined_{group}.json"), "w"), indent=1)
        raise SystemExit("G2 failed -- stop")

    mol, Smol, alphabet = E["mol"], E["Smol"], E["alphabet"]
    m_of = np.full(len(Smol), -1, np.int64)
    m_of[mol["mid"].to_numpy()] = mol["m"].astype(int).to_numpy()
    # reported clean molecule per entry: K6 inside units ...
    ef = R["ent_first"]
    rk = pd.DataFrame({"CellID": km["CellID"].to_numpy()[ef], "TargetBC": km["TargetBC"].to_numpy()[ef],
                       "mid": np.where(rep >= 0, km["mid"].to_numpy()[np.where(rep >= 0, rep, 0)], -1), "src": "k6"})
    # ... and the UMI rule (K6's order) outside them
    kept = E["kept"]
    kn = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d", "n_UMI", "key"]]
    unit_ent = rk[EK].assign(_u=1)
    kn = kn.merge(unit_ent, on=EK, how="left")
    kn = kn[kn["_u"].isna()].drop(columns="_u")
    kn = strongest(kn, "d")[EK + ["mid"]].assign(src="nounit")
    rc = pd.concat([rk, kn], ignore_index=True)
    rc.loc[rc["mid"] < 0, "src"] = "k6_missing"
    ok = rc["mid"].to_numpy() >= 0
    midc = np.where(ok, rc["mid"].to_numpy(), 0)
    Sc = Smol[midc]
    rc["d"] = np.where(ok, (Sc != "").cumprod(axis=1).sum(axis=1), -1)
    rc["m"] = np.where(ok, m_of[midc], -1)
    rare = np.zeros(len(rc), bool)
    for i in range(6):
        x = Sc[:, i]
        rare |= (x != "") & ~np.isin(x, list(alphabet))
    rc["rare7"] = ok & rare
    print(f"[report] clean reports: {rc['src'].value_counts().to_dict()}, {time.time() - t0:.0f}s", flush=True)

    # ---------------- placement in the K6 tree
    units = set(zip(elig["clone"], elig["TargetBC"]))
    nkey, bkey, bnode = R["nkey"], R["bkey"], R["bnode"]
    node_has_drop = np.zeros(int(bnode.max()) + 1 if len(bnode) else 1, bool)
    node_has_drop[bnode[~selb]] = True
    clone_of = pd.read_csv(MM.CLONES).set_index("CellID")["ClonalBC"]

    def place(clone, z, sites, d, token_write):
        if (clone, z) not in units:
            return "C1"
        parent = ""
        for k in range(1, d + 1):
            nd = nkey.get((clone, z, k, parent))
            if nd is None:
                return "C2"
            b = bkey.get((nd, sites[k - 1]))
            if b is None:
                return "C2"
            if not selb[b]:
                return "B"
            parent = sites[k - 1] if k == 1 else parent + "." + sites[k - 1]
        if token_write and d < 6:
            nd = nkey.get((clone, z, d + 1, parent))
            if nd is not None and node_has_drop[nd]:
                return "D"
        return "A"

    def place_frame(fr, write_col):
        cl = fr["CellID"].map(clone_of).fillna("__none__").to_numpy(dtype=object)
        Sx = fr[SITES].to_numpy(dtype=object)
        return np.array([place(c, z, s, int(d), bool(wr)) for c, z, s, d, wr in
                         zip(cl, fr["TargetBC"].to_numpy(dtype=object), Sx, fr["d"].to_numpy(), write_col)], dtype=object)

    # ---------------- assemble the universe
    tab = park.copy()
    tab["clone"] = tab["CellID"].map(clone_of).fillna("__none__")
    tab["dbl"] = tab["CellID"].isin(dbl)
    tab = tab.merge(rc[EK + ["src", "d", "m", "rare7"]].rename(columns={"src": "r_src", "d": "r_d", "m": "r_m"}),
                    on=EK, how="left")
    tab["r_src"] = tab["r_src"].fillna("none")
    tab.loc[tab["dbl"], "r_src"] = "doublet"
    tab["r_d"] = tab["r_d"].fillna(-1).astype(int)
    tab["r_m"] = tab["r_m"].fillna(-1).astype(int)
    tab["rare7"] = tab["rare7"].astype("boolean").fillna(False).astype(bool)
    tab["r_cen"] = ""
    # junk fallback for non-doublet entries with no surviving clean edited molecule
    need = tab[(~tab["dbl"]) & tab["r_src"].isin(["none", "k6_missing"])][EK]
    jn = jr.merge(need, on=EK, how="inner")
    js = strongest(jn, "d").reset_index(drop=True)
    js["place"] = place_frame(js, (js["cen"] == "J").to_numpy())
    print(f"[junk] fallback candidates {len(js):,}; placement {js['place'].value_counts().to_dict()}, "
          f"{time.time() - t0:.0f}s", flush=True)
    tab = tab.merge(js[EK + ["d", "m", "cen", "place"]].rename(columns={"d": "j_d", "m": "j_m", "cen": "j_cen"}),
                    on=EK, how="left")
    hasj = tab["place"].notna().to_numpy()
    addb = hasj & (tab["place"] != "B").to_numpy()
    tab.loc[addb, "r_src"] = "junk"
    tab.loc[hasj & ~addb, "r_src"] = "junk_B"
    tab.loc[addb, "r_d"] = tab.loc[addb, "j_d"].astype(int)
    tab.loc[addb, "r_m"] = tab.loc[addb, "j_m"].astype(int)
    tab.loc[addb, "r_cen"] = tab.loc[addb, "j_cen"]
    tab["place"] = tab["place"].fillna("")
    rep_ok = tab["r_src"].isin(["k6", "nounit", "junk"]).to_numpy()
    tab["r_state"] = np.where(rep_ok, state(tab["r_d"].to_numpy(), tab["r_m"].to_numpy(), tab["r_cen"].to_numpy()), "-")
    tab = tab.drop(columns=["j_d", "j_m", "j_cen"])

    # ---------------- deferred counts
    # D1: reported clean molecule + a qualifying junk molecule deeper with identical shared prefix
    rcl = tab[tab["r_src"].isin(["k6", "nounit"])][EK].merge(rc[EK + ["mid", "d"]], on=EK)
    jj = jr.merge(rcl, on=EK, suffixes=("", "_c"))
    d1_ent = 0
    if len(jj):
        Sj = jj[SITES].to_numpy(dtype=object); Scc = Smol[jj["mid"].to_numpy()]
        dj, dc = jj["d"].to_numpy(), jj["d_c"].to_numpy()
        L = np.minimum(dj, dc)
        compat = np.ones(len(jj), bool)
        for i in range(6):
            compat &= (i >= L) | (Sj[:, i] == Scc[:, i])
        implied = dj + (jj["cen"] == "J").to_numpy()
        flag = compat & (implied > dc)
        d1 = jj.loc[flag, EK].drop_duplicates()
        d1_ent = len(d1)
        tab = tab.merge(d1.assign(D1=True), on=EK, how="left")
    else:
        tab["D1"] = False
    tab["D1"] = tab["D1"].astype("boolean").fillna(False).astype(bool)
    # D2: clean edited qualifying molecules inside junk-winner entries that sit on kept branches
    crn = cr[~cr["CellID"].isin(dbl)].reset_index(drop=True)
    if len(crn):
        crn["place"] = place_frame(crn, np.zeros(len(crn), bool))
        d2 = crn.loc[crn["place"] == "A", EK].drop_duplicates()
        d2_tot = crn[EK].drop_duplicates().shape[0]
    else:
        d2, d2_tot = pd.DataFrame(columns=EK), 0
    tab = tab.merge(d2.assign(D2=True), on=EK, how="left")
    tab["D2"] = tab["D2"].astype("boolean").fillna(False).astype(bool)

    # ---------------- outputs
    cols = EK + ["clone", "dbl", "p_state", "p_d", "p_m", "p_cen", "r_src", "r_state", "r_d", "r_m", "r_cen", "rare7",
                 "place", "D1", "D2"]
    tab[cols].to_csv(os.path.join(RES, f"refined_{group}.tsv.gz"), sep="\t", index=False)
    rep_ok = tab["r_src"].isin(["k6", "nounit", "junk"]).to_numpy()
    nd_cells = set(tab.loc[~tab["dbl"], "CellID"])
    ret_cells = set(tab.loc[tab["r_state"].isin(EDITED), "CellID"])
    park_cells = set(tab["CellID"])
    out.update({
        "entries": int(len(tab)), "cells_park": len(park_cells), "doublet_cells": len(dbl),
        "cells_nondoublet": len(nd_cells), "cells_with_edited_refined": len(ret_cells),
        "cell_retention_pct": float(100 * len(ret_cells) / max(len(nd_cells), 1)),
        "r_src": tab["r_src"].value_counts().to_dict(),
        "p_state": tab["p_state"].value_counts().to_dict(),
        "r_state": tab.loc[rep_ok, "r_state"].value_counts().to_dict(),
        "p_cen": tab["p_cen"].value_counts().to_dict(),
        "r_cen": tab.loc[rep_ok, "r_cen"].value_counts().to_dict(),
        "junk_fallback": {"candidates": int((tab["place"] != "").sum()), "placement": js["place"].value_counts().to_dict(),
                          "added_back": int((tab["r_src"] == "junk").sum()),
                          "by_censor": js["cen"].value_counts().to_dict(),
                          "site1_junk_added": int(((tab["r_src"] == "junk") & (tab["r_cen"] == "J") & (tab["r_d"] == 0)).sum()),
                          "hole_added": int(((tab["r_src"] == "junk") & (tab["r_cen"] == "H")).sum())},
        "rare7_reported": int(tab["rare7"].sum()),
        "D1_entries": int(d1_ent), "D2_entries": int(len(d2)), "D2_junkwinner_entries_with_clean": int(d2_tot),
        "runtime_s": round(time.time() - t0)})
    json.dump(out, open(os.path.join(RES, f"refined_{group}.json"), "w"), indent=1, default=int)
    print(json.dumps({k: out[k] for k in ("entries", "cell_retention_pct", "r_src", "junk_fallback", "D1_entries",
                                          "D2_entries")}, default=int), flush=True)
    if out["cell_retention_pct"] < 95:
        print("[ABANDON] cell retention < 95% of non-doublet cells", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
