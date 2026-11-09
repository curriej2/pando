"""Q0 K3-D (approved by Justin 2026-11-09; notes/q0_draft.md "PROPOSAL (2026-11-09): K3-D"): DESCRIPTIVE look at doublets
and fork carrier shares.  No calls, no thresholds.

Rules applied first (decided): molecule rule (clean, n_UMI >= 2, omega >= 0.95) and prefix rule (a molecule prefix-compatible
with a deeper one -- every site filled in both identical -- is dropped; identical inserts at another monomer_num: keep the one
with more UMIs).  Then a survivor that is not edit-distinct (>= 2 nt at a shared site, both in the 99.95% alphabet) from a
stronger survivor is dropped (1-nt / artefact variants).  Kept molecules = G_cz.
Per cell c, tape z: U_cz = UMIs on qualifying molecules; Y_cz = |G_cz| >= 2; fork of the two strongest kept = (delta, shared
prefix, unordered pair of inserts at site delta).  f_c = sum_z Y_cz / entries of c.
Per clone C (ClonalBC, >= 20 evaluable cells) x tape z: modal fork F (most carriers); carrier share s(u) = cells of C with
U_cz >= u carrying F / cells of C with U_cz >= u, u in U_GRID.  Q (diagnostic): for each side of F, the consensus of the
carriers' side molecules (longest prefix shared by >= 50% of them); Q_side = share of OTHER clones' cells in C's captures,
evaluable on z, holding a kept molecule whose first L sites equal it; Q = max over sides.
Shuffled reference (B = 3): within capture x tape, the carriers' SECOND molecules are permuted; Y and the fork are recomputed
against each cell's own top; s recomputed.
Writes results/k3d_<group>.json (aggregates, histograms) and results/k3d_pairs_<group>.tsv.gz (GITIGNORED: clone + tape).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/28_k3_describe.py Mouse3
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
_spec = importlib.util.spec_from_file_location("k1", os.path.join(HERE, "19_chimera_k1.py"))
K1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(K1)
F, M, SITES = K1.F, K1.M, K1.SITES
U_GRID = [2, 4, 6, 8, 10, 15, 20, 30]
MINC, B, SEED = 20, 3, 9112026 + 28
SB = np.linspace(0, 1, 21)          # s histogram bins
FB = np.linspace(0, 1, 51)          # f_c histogram bins
EK = ["CellID", "TargetBC"]


def site_arrays(df, suf=""):
    S = np.stack([df[s + suf].fillna("").to_numpy(dtype=object) for s in SITES], axis=1)
    return S


def relations(a, b, alphabet):
    """a, b: (n, 6) object arrays of inserts ('' = empty).  Returns compat (identical at every site filled in both),
    ed (edit-distinct), delta (first site filled in both that differs; 99 if none)."""
    n = len(a)
    compat = np.ones(n, bool); ed = np.zeros(n, bool); delta = np.full(n, 99)
    for i in range(6):
        x, y = a[:, i], b[:, i]
        both = (x != "") & (y != "")
        diff = both & (x != y)
        compat &= ~diff
        delta = np.where((delta == 99) & diff, i, delta)
        if diff.any():
            xb, _ = M.to_bytes(pd.Series(x[diff])); yb, _ = M.to_bytes(pd.Series(y[diff]))
            hd = (xb != yb).sum(axis=1)
            ina = np.array([s in alphabet for s in x[diff]]) & np.array([s in alphabet for s in y[diff]])
            e = np.zeros(n, bool); e[np.where(diff)[0]] = (hd >= 2) & ina
            ed |= e
    return compat, ed, delta


def fork_key(top, sec, delta):
    out = []
    for t, s, d in zip(top, sec, delta):
        a, b = sorted((t[d], s[d]))
        out.append(f"{d}|{'.'.join(t[:d])}|{a}/{b}")
    return np.array(out, dtype=object)


def modal_shares(cells, forks, U, tag):
    """cells: DataFrame with clone, TargetBC, CellID, U, fork (None if not carrier).  Returns per-pair table."""
    c = cells[cells["n_C"] >= MINC]
    car = c[c[forks].notna()]
    mode = (car.groupby(["clone", "TargetBC", forks]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    j = c.merge(mode[["clone", "TargetBC", forks]].rename(columns={forks: "F"}), on=["clone", "TargetBC"], how="left")
    j["hasF"] = (j[forks] == j["F"]) & j["F"].notna()
    rows = []
    g = j.groupby(["clone", "TargetBC"])
    base = g.size().rename("n_cells")
    out = base.to_frame()
    out["F"] = g["F"].first()
    for u in U_GRID:
        sel = j[j["U"] >= u]
        gg = sel.groupby(["clone", "TargetBC"])
        out[f"n{u}"] = gg.size()
        out[f"k{u}"] = gg["hasF"].sum()
    out = out.fillna({f"n{u}": 0 for u in U_GRID} | {f"k{u}": 0 for u in U_GRID})
    for u in U_GRID:
        out[f"s{u}"] = np.where(out[f"n{u}"] > 0, out[f"k{u}"] / out[f"n{u}"].clip(lower=1), np.nan)
    return out.reset_index()


def build_entries(group, t0=None):
    """Molecule rule + prefix rule + variant collapse; per-entry top / second / U / fork (unchanged from the first run)."""
    t0 = time.time() if t0 is None else t0
    ev, rows = K1.build_all(group)
    ins = pd.concat([ev[s] for s in SITES]); ins = ins[ins.str.len() == 7]
    vc = ins.value_counts(); cum = vc.cumsum() / vc.sum()
    alphabet = set(vc.index[: int(np.searchsorted(cum.to_numpy(), 0.9995) + 1)])
    clone = ev.set_index("CellID")["clone"].groupby(level=0).first()
    # molecules: all clean rows of evaluable entries, with omega + n_UMI
    mol = rows.merge(ev[EK], on=EK)
    mol["key"] = K1.keystr(mol, SITES, "m")
    T = pd.concat([pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str},
                               keep_default_na=False, na_values={"omega": [""]},
                               usecols=["CellID", "TargetBC", "key", "n_UMI", "omega"])
                   for lab, _, _ in F.GROUPS[group]], ignore_index=True)
    mol = mol.merge(T, on=EK + ["key"], how="inner")
    mol = mol[mol["omega"] >= 0.95].reset_index(drop=True)
    mol["d"] = K1.depth_cols(mol, SITES)
    mol = mol[mol["d"] >= 1].reset_index(drop=True)              # an unedited row carries no history
    mol["mid"] = np.arange(len(mol))
    U = mol.groupby(EK)["n_UMI"].sum().rename("U")
    print(f"[mol] {len(mol):,} qualifying edited molecules, {len(U):,} entries, {time.time() - t0:.0f}s", flush=True)

    # pairwise relations inside entries with >= 2 molecules
    multi = mol[mol.groupby(EK)["mid"].transform("size") >= 2]
    P = multi[EK + ["mid", "d", "n_UMI"]].merge(multi[EK + ["mid", "d", "n_UMI"]], on=EK, suffixes=("_i", "_j"))
    P = P[P["mid_i"] != P["mid_j"]].reset_index(drop=True)
    Smol = site_arrays(mol)
    compat, ed, _ = relations(Smol[P["mid_i"].to_numpy()], Smol[P["mid_j"].to_numpy()], alphabet)
    di, dj, ui, uj = (P[c].to_numpy() for c in ("d_i", "d_j", "n_UMI_i", "n_UMI_j"))
    stronger_j = (uj > ui) | ((uj == ui) & (P["mid_j"].to_numpy() < P["mid_i"].to_numpy()))
    dom_prefix = compat & ((dj > di) | ((dj == di) & stronger_j))
    drop1 = set(P.loc[dom_prefix, "mid_i"].tolist())
    surv = ~P["mid_i"].isin(drop1).to_numpy() & ~P["mid_j"].isin(drop1).to_numpy()
    dom_var = surv & ~compat & ~ed & stronger_j
    drop2 = set(P.loc[dom_var, "mid_i"].tolist())
    kept = mol[~mol["mid"].isin(drop1 | drop2)].copy()
    kept = kept.sort_values(EK + ["n_UMI", "d"], ascending=[True, True, False, False])
    kept["rank"] = kept.groupby(EK).cumcount()
    print(f"[rules] dropped prefix {len(drop1):,}, variant {len(drop2):,}; kept {len(kept):,}, {time.time() - t0:.0f}s",
          flush=True)

    # per entry: top, second, Y, fork
    top = kept[kept["rank"] == 0].set_index(EK)
    sec = kept[kept["rank"] == 1].set_index(EK)
    ent = top[["mid"]].rename(columns={"mid": "mid_t"}).join(sec[["mid"]].rename(columns={"mid": "mid_s"}), how="left")
    ent = ent.join(U).reset_index()
    ent["clone"] = ent["CellID"].map(clone).fillna("__none__")
    ent["cap"] = ent["CellID"].str.split("-1_", n=1).str[1]
    isY = ent["mid_s"].notna().to_numpy()
    ent["fork"] = None
    if isY.any():
        mt, ms = ent.loc[isY, "mid_t"].astype(int).to_numpy(), ent.loc[isY, "mid_s"].astype(int).to_numpy()
        _, _, dl = relations(Smol[mt], Smol[ms], alphabet)
        ent.loc[isY, "fork"] = fork_key(Smol[mt], Smol[ms], dl)
    ent["Y"] = isY
    return {"ent": ent, "Smol": Smol, "alphabet": alphabet, "U": U, "kept": kept, "clone": clone,
            "n_mol": len(mol), "drop1": drop1, "drop2": drop2, "mol": mol, "ev": ev}


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    E = build_entries(group, t0)
    ent, Smol, alphabet, U, kept, clone = E["ent"], E["Smol"], E["alphabet"], E["U"], E["kept"], E["clone"]
    mol_n, drop1, drop2 = E["n_mol"], E["drop1"], E["drop2"]
    # per-cell f_c
    pc = ent.groupby("CellID").agg(n=("Y", "size"), y=("Y", "sum"))
    pc["f"] = pc["y"] / pc["n"]
    out = {"group": group, "entries": int(len(ent)), "cells": int(len(pc)),
           "Y_rate_pct": float(100 * ent["Y"].mean()),
           "rules": {"qualifying_molecules": int(mol_n), "dropped_prefix": len(drop1), "dropped_variant": len(drop2)},
           "f_hist": np.histogram(pc["f"], bins=FB)[0].tolist(),
           "f_quantiles": {str(q): float(np.quantile(pc["f"], q)) for q in (0.5, 0.9, 0.99, 0.999)},
           "f_vs_tapes": {"tapes_bins": [0, 40, 80, 120, 167],
                          "hist2d": np.histogram2d(pc["n"], pc["f"], bins=[[0, 40, 80, 120, 167], FB])[0].tolist()}}

    # clone x tape carrier shares
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    ent.loc[ent["clone"] == "__none__", "n_C"] = 0
    pairs = modal_shares(ent, "fork", U, "obs")

    # Q for pairs with a modal fork
    ent_k = ent[ent["n_C"] >= MINC]
    car = ent_k.merge(pairs[["clone", "TargetBC", "F"]], on=["clone", "TargetBC"])
    car = car[car["fork"] == car["F"]]
    side_rows = []
    for (c, z), g in car.groupby(["clone", "TargetBC"]):
        F_ = g["F"].iloc[0]; d = int(F_.split("|")[0]); xs = F_.split("|")[2].split("/")
        mids = np.concatenate([g["mid_t"].astype(int).to_numpy(), g["mid_s"].astype(int).to_numpy()])
        S = Smol[mids]
        for x in xs:
            Sx = S[S[:, d] == x]
            if not len(Sx):
                continue
            L = d + 1
            for LL in range(d + 1, 7):
                pf = ["|".join(r[:LL]) for r in Sx if r[LL - 1] != ""]
                if not pf:
                    break
                v, cnt = np.unique(pf, return_counts=True)
                if cnt.max() / len(Sx) >= 0.5:
                    L = LL; best = v[np.argmax(cnt)]
                else:
                    break
            if L == d + 1:
                best = "|".join(list(Sx[0, :d]) + [x])
            side_rows.append((c, z, x, L, best))
    sides = pd.DataFrame(side_rows, columns=["clone", "TargetBC", "x", "L", "pfx"])
    # kept molecules' prefixes at the needed lengths
    km = kept[EK + ["mid"]].copy()
    km["clone"] = km["CellID"].map(clone).fillna("__none__")
    km["cap"] = km["CellID"].str.split("-1_", n=1).str[1]
    hits = []
    Sk = Smol[km["mid"].to_numpy()]
    for L in sorted(sides["L"].unique()):
        ok = Sk[:, L - 1] != ""
        pf = pd.Series(["|".join(r[:L]) for r in Sk[ok]], index=km.index[ok])
        need = sides[sides["L"] == L][["TargetBC", "pfx"]].drop_duplicates()
        h = km.loc[ok, ["CellID", "TargetBC", "clone", "cap"]].assign(pfx=pf.values, L=L).merge(need, on=["TargetBC", "pfx"])
        hits.append(h.drop_duplicates(["CellID", "TargetBC", "pfx"]))
    hits = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame(columns=["CellID", "TargetBC", "clone", "cap", "pfx", "L"])
    hcount = hits.groupby(["TargetBC", "L", "pfx", "cap", "clone"]).size().rename("h").reset_index()
    den = ent.groupby(["TargetBC", "cap", "clone"]).size().rename("e").reset_index()
    ccap = ent[ent["n_C"] >= MINC][["clone", "cap"]].drop_duplicates()
    hidx = {k: g for k, g in hcount.groupby(["TargetBC", "L", "pfx"])}
    didx = {k: g for k, g in den.groupby("TargetBC")}
    cidx = {k: set(g["cap"]) for k, g in ccap.groupby("clone")}
    qv = []
    for r in sides.itertuples(index=False):
        caps = cidx.get(r.clone, set())
        hg = hidx.get((r.TargetBC, r.L, r.pfx))
        hh = 0 if hg is None else hg.loc[hg["cap"].isin(caps) & (hg["clone"] != r.clone), "h"].sum()
        dg = didx.get(r.TargetBC)
        dd = 0 if dg is None else dg.loc[dg["cap"].isin(caps) & (dg["clone"] != r.clone), "e"].sum()
        qv.append(hh / dd if dd else np.nan)
    sides["Q"] = qv
    q = sides.groupby(["clone", "TargetBC"]).agg(Q=("Q", "max"), Lmin=("L", "min")).reset_index()
    pairs = pairs.merge(q, on=["clone", "TargetBC"], how="left")
    pairs["delta"] = pairs["F"].map(lambda f: int(f.split("|")[0]) if isinstance(f, str) else np.nan)
    print(f"[pairs] {len(pairs):,} clone x tape pairs, {int(pairs['F'].notna().sum()):,} with a fork, "
          f"{time.time() - t0:.0f}s", flush=True)

    # Tier A marks (mice)
    pth = os.path.join(RES, f"clade2_pairs_{group}.tsv.gz")
    if os.path.exists(pth):
        pr = pd.read_csv(pth, sep="\t")
        ta = set(zip(pr.loc[pr["tierA"], "clone"], pr.loc[pr["tierA"], "tape"]))
        pairs["tierA"] = [(c, z) in ta for c, z in zip(pairs["clone"], pairs["TargetBC"])]
    else:
        pairs["tierA"] = False

    # shuffled reference
    shuf = []
    carriers = ent[ent["Y"]].copy()
    for b in range(B):
        perm = carriers.groupby(["cap", "TargetBC"])["mid_s"].transform(lambda s: s.sample(frac=1, random_state=int(
            rng.integers(2 ** 31))).to_numpy())
        e2 = ent.copy()
        e2.loc[carriers.index, "mid_s"] = perm.to_numpy()
        isY2 = e2["mid_s"].notna().to_numpy()
        mt, ms = e2.loc[isY2, "mid_t"].astype(int).to_numpy(), e2.loc[isY2, "mid_s"].astype(int).to_numpy()
        cp, edd, dl = relations(Smol[mt], Smol[ms], alphabet)
        okp = ~cp & edd
        fk = np.full(isY2.sum(), None, dtype=object)
        fk[okp] = fork_key(Smol[mt][okp], Smol[ms][okp], dl[okp])
        e2["fork_sh"] = None
        e2.loc[isY2, "fork_sh"] = fk
        ps = modal_shares(e2, "fork_sh", U, "sh")
        ps["b"] = b
        shuf.append(ps)
    shuf = pd.concat(shuf, ignore_index=True)

    # aggregates
    def hist_s(df, u, minn=MINC):
        x = df.loc[df[f"n{u}"] >= minn, f"s{u}"].fillna(0)
        return np.histogram(x, bins=SB)[0].tolist(), int(len(x))
    out["pairs_total"] = int(len(pairs))
    out["s_hist"] = {}
    for u in U_GRID:
        ho, no = hist_s(pairs, u); hs, ns = hist_s(shuf, u)
        out["s_hist"][str(u)] = {"obs": ho, "n_obs": no, "shuf": hs, "n_shuf_total_over_B": ns,
                                 "shuf_max": float(shuf.loc[shuf[f"n{u}"] >= MINC, f"s{u}"].fillna(0).max())
                                 if ns else None}
    t10 = pairs[pairs["n10"] >= MINC].copy()
    t10["s10"] = t10["s10"].fillna(0)
    bands = [(0, 0.1), (0.1, 0.5), (0.5, 1.01)]
    out["bands_u10"] = []
    for lo, hi in bands:
        sel = t10[(t10["s10"] >= lo) & (t10["s10"] < hi)]
        out["bands_u10"].append({"band": [lo, min(hi, 1)], "pairs": int(len(sel)),
                                 "pct": float(100 * len(sel) / max(len(t10), 1)),
                                 "Q_median": float(sel["Q"].median()) if sel["Q"].notna().any() else None,
                                 "delta0_pct": float(100 * (sel["delta"] == 0).mean()) if len(sel) else None,
                                 "tierA": int(sel["tierA"].sum())})
    # s vs u curves per band (bands defined at u = 10; pairs need >= 10 cells at that u to enter a point)
    curves = {}
    for lo, hi in bands:
        sel = t10[(t10["s10"] >= lo) & (t10["s10"] < hi)]
        pts = []
        for u in U_GRID:
            v = sel.loc[sel[f"n{u}"] >= 10, f"s{u}"].dropna()
            pts.append({"u": u, "pairs": int(len(v)), "median": float(v.median()) if len(v) else None,
                        "q25": float(v.quantile(0.25)) if len(v) else None,
                        "q75": float(v.quantile(0.75)) if len(v) else None})
        curves[f"{lo}-{min(hi, 1)}"] = pts
    out["s_vs_u"] = curves
    out["tierA_s10"] = t10.loc[t10["tierA"], "s10"].tolist()
    out["tierA_pairs_total"] = int(pairs["tierA"].sum())
    out["tierA_testable_u10"] = int(t10["tierA"].sum())
    out["runtime_s"] = time.time() - t0
    pairs.to_csv(os.path.join(RES, f"k3d_pairs_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k3d_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("f_hist", "f_vs_tapes", "s_hist", "tierA_s10")},
                     indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
