"""Q0 Step 1D', per group: are second molecules from the cell's own lineage or from contamination?
Proposal approved 2026-11-05 (notes/q0_draft.md "PROPOSAL (2026-11-05 ...): Step 1D'").

Flags exactly as Step 1D (src/11_multimolecule.py, whose helpers are imported): entry e = (CellID, tape), top row
T_e = Step5 winner, clean; A_e = highest-UMI clean edit-distinct alternative; flag iff u_A >= 3 and phi >= 0.2.
DEEP flagged entries: A_e carries >= 3 inserts.
M_e = other cells of the same capture whose (clean) top structure on tape z equals A_e exactly (sites + monomer_num).
Kinship kappa(c, c'; z) = over tapes != z on which both cells have a clean top row with >= 2 inserts (>= 10 such
tapes, else undefined), the share with identical first two inserts.
Per capture: kappa* = 99th percentile over 100,000 random cell pairs (one random tape excluded per pair);
sensitivity = share of 100,000 random clone-mate pairs (same ClonalBC) with kappa >= kappa*.
Classes: related (some c' in M_e with kappa >= kappa*; M_e capped at 50 random members), unrelated (M_e non-empty,
none related), private (M_e empty).  Null related share: per entry, min(|M_e|, 50) random same-capture cells.
Partner-clone test: high-g cells (g_c > Step 1D's null 99th pct from results/multi_<group>.json, >= 5 deep flags);
omega_c = max over clones K of the share of the cell's deep flags whose M_e contains a cell of K ("__none__" is not a
clone).  Null: match sets shuffled among deep flagged entries within (capture, tape), 20 permutations.
Writes results/lineage_<group>.json (aggregates + histogram counts).  Jihye Park's directory is read READ-ONLY.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G \
      analyses/2026-11_q0-rate/src/13_lineage_attrib.py Mouse3
"""
import collections
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("m11", os.path.join(HERE, "11_multimolecule.py"))
M = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(M)
F, SITES = M.F, M.SITES
NPAIR, CAP, NPERM, MINT, SEED = 100_000, 50, 20, 10, 6112026
KBINS = np.linspace(0, 1, 41)


def build(group):
    """Step 1D's flag computation, verbatim in logic."""
    tset = set(F.tapes_166())
    et = pd.read_csv(os.path.join(F.OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0, usecols=[0])
    Fset = set(et.index)
    parts = []
    for label, path, cpath in F.GROUPS[group]:
        d, _ = F.load_member(label, path, cpath)
        parts.append(d[d["called"] & d["TargetBC"].isin(tset) & d["CellID"].isin(Fset)])
    df = pd.concat(parts, ignore_index=True)
    df["m"] = df["monomer_num"].astype(int)
    df["clean"] = M.clean_mask(df)
    top_idx = F.winners(df, "CellID").index.to_numpy()
    df["top"] = False
    df.loc[top_idx, "top"] = True
    cl = pd.read_csv(M.CLONES).set_index("CellID")["ClonalBC"]
    top = df[df["top"]].copy()
    top["d"] = M.depth_of(top)
    top["clone"] = top["CellID"].map(cl).fillna("__none__")
    ev = top[top["clean"]].copy()
    ins = pd.concat([ev[s] for s in SITES]); ins = ins[ins.str.len() == 7]
    vc = ins.value_counts(); cum = vc.cumsum() / vc.sum()
    alphabet = set(vc.index[: int(np.searchsorted(cum.to_numpy(), 0.9995) + 1)])
    key = ["CellID", "TargetBC"]
    alt = df[(~df["top"]) & df["clean"]].merge(ev[key + SITES + ["m", "n_UMI"]], on=key, suffixes=("", "_T"))
    edit_d = np.zeros(len(alt), dtype=bool)
    for s in SITES:
        a, aok = M.to_bytes(alt[s]); t, tok = M.to_bytes(alt[s + "_T"])
        both = aok & tok & alt[s].isin(alphabet).to_numpy() & alt[s + "_T"].isin(alphabet).to_numpy()
        edit_d |= both & ((a != t).sum(axis=1) >= 2)
    ae = alt[edit_d]
    best = ae.loc[ae.groupby(key)["n_UMI"].idxmax()]
    ev = ev.merge(best[key + ["n_UMI", "m"] + SITES].rename(columns={"n_UMI": "u_A", "m": "m_A",
                                                                    **{s: s + "_A" for s in SITES}}),
                  on=key, how="left").reset_index(drop=True)
    ev["u_A"] = ev["u_A"].fillna(0).astype(int)
    uT, uA = ev["n_UMI"].to_numpy(), ev["u_A"].to_numpy()
    ev["flag"] = (uA >= M.U0) & (uA / (uT + uA) >= M.PHI0)
    return ev


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    ev = build(group)
    tapes = F.tapes_166()
    tix = {z: i for i, z in enumerate(tapes)}
    cell_codes, cells = pd.factorize(ev["CellID"])
    ev["ci"] = cell_codes
    ev["ti"] = ev["TargetBC"].map(tix).to_numpy()
    ncell = len(cells)
    cell_sample = ev.groupby("ci")["Sample"].first().reindex(range(ncell)).to_numpy()
    cell_clone = ev.groupby("ci")["clone"].first().reindex(range(ncell)).to_numpy()
    print(f"[build] {group}: {len(ev):,} evaluable entries, {int(ev['flag'].sum()):,} flagged, "
          f"{time.time() - t0:.0f}s", flush=True)

    # prefix-2 code matrix
    P = np.full((ncell, len(tapes)), -1, dtype=np.int64)
    d2 = ev["d"].to_numpy() >= 2
    codes, _ = pd.factorize(ev["Site1"] + "|" + ev["Site2"])
    P[ev["ci"].to_numpy()[d2], ev["ti"].to_numpy()[d2]] = codes[d2]

    def kappa(i, j, zx):
        out = np.full(len(i), np.nan)
        for s in range(0, len(i), 50_000):
            a, b = P[i[s:s + 50_000]], P[j[s:s + 50_000]]
            valid = (a >= 0) & (b >= 0)
            z = zx[s:s + 50_000]
            has = z >= 0
            valid[np.flatnonzero(has), z[has]] = False
            n = valid.sum(axis=1); mt = ((a == b) & valid).sum(axis=1)
            out[s:s + 50_000] = np.where(n >= MINT, mt / np.maximum(n, 1), np.nan)
        return out

    # per-capture calibration
    cal = {}
    for samp in pd.unique(cell_sample):
        idx = np.flatnonzero(cell_sample == samp)
        i = rng.choice(idx, NPAIR); j = rng.choice(idx, NPAIR)
        ok = i != j
        kr = kappa(i[ok], j[ok], rng.integers(0, len(tapes), ok.sum()))
        kstar = float(np.nanquantile(kr, 0.99))
        lab = cell_clone[idx]
        cdf = pd.DataFrame({"c": idx, "k": lab})
        cdf = cdf[cdf["k"] != "__none__"]
        grp = cdf.groupby("k")["c"].apply(np.array)
        grp = grp[grp.apply(len) >= 2]
        if len(grp):
            sizes = grp.apply(len).to_numpy()
            flat = np.concatenate(grp.to_numpy()); off = np.concatenate([[0], np.cumsum(sizes)[:-1]])
            pr = sizes.astype(float) * (sizes - 1)
            pick = rng.choice(len(grp), NPAIR, p=pr / pr.sum())
            sz = sizes[pick]
            i1 = (rng.random(NPAIR) * sz).astype(np.int64)
            i2 = (rng.random(NPAIR) * (sz - 1)).astype(np.int64); i2 += (i2 >= i1)
            ii, jj = flat[off[pick] + i1], flat[off[pick] + i2]
            km = kappa(ii, jj, rng.integers(0, len(tapes), NPAIR))
            sens = float(np.nanmean(km >= kstar)) if np.isfinite(km).any() else None
            km_cov = float(np.isfinite(km).mean())
        else:
            km, sens, km_cov = np.array([]), None, None
        cal[samp] = {"cells": int(len(idx)), "kappa_star": kstar, "random_pairs_defined": float(np.isfinite(kr).mean()),
                     "clone_mate_sensitivity": sens, "clone_mate_pairs_defined": km_cov,
                     "hist_random": np.histogram(kr[np.isfinite(kr)], KBINS)[0].tolist(),
                     "hist_clonemate": np.histogram(km[np.isfinite(km)], KBINS)[0].tolist() if len(km) else []}
        print(f"[cal] {samp}: kappa*={kstar:.4f} sens={sens} defined={cal[samp]['random_pairs_defined']:.3f}",
              flush=True)

    # match sets: top structure -> cells
    tkey = (ev["Sample"] + "|" + ev["TargetBC"] + "|" + ev[SITES].agg("|".join, axis=1) + "|" +
            ev["m"].astype(str)).to_numpy()
    members = collections.defaultdict(list)
    for k, c in zip(tkey, ev["ci"].to_numpy()):
        members[k].append(c)
    fl = ev[ev["flag"]].copy()
    Acols = [s + "_A" for s in SITES]
    LA = np.column_stack([fl[s].str.len().to_numpy() for s in Acols]) > 0
    fl["dA"] = np.where(LA.all(axis=1), 6, np.argmin(LA, axis=1))
    deep = fl[fl["dA"] >= 3].copy()
    akey = (deep["Sample"] + "|" + deep["TargetBC"] + "|" + deep[Acols].agg("|".join, axis=1) + "|" +
            deep["m_A"].astype(int).astype(str)).to_numpy()
    cls, nullrel, diffclone, absz, kmatch = [], [], [], [], []
    clone_sets = []
    pools = {sm_: np.flatnonzero(cell_sample == sm_) for sm_ in pd.unique(cell_sample)}

    def draw(arr, n):
        if len(arr) <= n:
            return arr
        u = np.unique(rng.integers(0, len(arr), 3 * n))[:n]
        return arr[u]
    for k, c, z, samp in zip(akey, deep["ci"].to_numpy(), deep["ti"].to_numpy(), deep["Sample"].to_numpy()):
        mem = np.array(members.get(k, []), dtype=np.int64)
        mem = mem[mem != c]
        absz.append(len(mem))
        cs = set(cell_clone[mem].tolist()) if len(mem) else set()
        cs.discard("__none__")
        clone_sets.append(frozenset(cs))
        ks = cal[samp]["kappa_star"]
        if len(mem) == 0:
            cls.append("private"); nullrel.append(0.0); diffclone.append(False); continue
        sm = draw(mem, CAP)
        kk = kappa(np.full(len(sm), c), sm, np.full(len(sm), z))
        kmatch.extend(kk[np.isfinite(kk)].tolist())
        rel = np.isfinite(kk) & (kk >= ks)
        if rel.any():
            cls.append("related")
            diffclone.append(bool(np.any(cell_clone[sm[rel]] != cell_clone[c])) or cell_clone[c] == "__none__")
        else:
            cls.append("unrelated"); diffclone.append(False)
        rnd = draw(pools[samp], min(CAP, len(mem)) + 1)
        rnd = rnd[rnd != c][: min(CAP, len(mem))]
        kn = kappa(np.full(len(rnd), c), rnd, np.full(len(rnd), z))
        nullrel.append(float(np.any(np.isfinite(kn) & (kn >= ks))))
    deep["cls"] = cls; deep["absz"] = absz
    cls = np.array(cls); nd = len(deep)
    share = {k: float(np.mean(cls == k)) for k in ("related", "unrelated", "private")}
    null_rel = float(np.mean(nullrel))
    rel_mask = cls == "related"
    out_lineage = {
        "flagged": int(len(fl)), "deep_flagged": nd, "deep_share_of_flagged": nd / max(len(fl), 1),
        "classes": share, "null_related": null_rel, "lineage_excess_pts": 100 * (share["related"] - null_rel),
        "related_with_different_clonalbc": float(np.mean(np.array(diffclone)[rel_mask])) if rel_mask.any() else None,
        "median_abundance_unrelated": float(np.median(np.array(absz)[cls == "unrelated"])) if (cls == "unrelated").any()
        else None,
        "median_abundance_related": float(np.median(np.array(absz)[rel_mask])) if rel_mask.any() else None,
        "hist_matched_kappa": np.histogram(np.array(kmatch), KBINS)[0].tolist(),
    }

    # partner-clone test
    multi = json.load(open(os.path.join(RES, f"multi_{group}.json")))
    q99 = multi["testD"]["null_q99"]
    g = ev.groupby("ci")["flag"].mean()
    ndeep = deep.groupby("ci").size()
    high = set(g.index[g > q99]) & set(ndeep.index[ndeep >= 5])
    deep = deep.reset_index(drop=True)
    sets = np.array(clone_sets, dtype=object)
    strata = pd.factorize(deep["Sample"] + "|" + deep["TargetBC"])[0]
    hi_mask = deep["ci"].isin(high).to_numpy()
    hi_ci = deep["ci"].to_numpy()[hi_mask]

    def omega(set_arr):
        num = collections.defaultdict(collections.Counter)
        for c, s in zip(hi_ci, set_arr):
            for k in s:
                num[c][k] += 1
        den = pd.Series(hi_ci).value_counts()
        om, own = {}, {}
        for c in den.index:
            if num[c]:
                k, n = num[c].most_common(1)[0]
                om[c] = n / den[c]; own[c] = (k == cell_clone[c])
            else:
                om[c] = 0.0; own[c] = False
        return om, own
    om_obs, own = omega(sets[hi_mask])
    null_vals = []
    base_idx = np.arange(len(deep))
    for _ in range(NPERM):
        pidx = M.within_shuffle(base_idx, strata, rng)
        null_vals.extend(omega(sets[pidx][hi_mask])[0].values())
    null_vals = np.array(null_vals)
    if len(om_obs):
        thr = float(np.quantile(null_vals, 0.99))
        ov = np.array(list(om_obs.values()))
        partner = {"high_g_cells": len(om_obs), "null_q99": thr, "obs_share_above": float(np.mean(ov > thr)),
                   "null_share_above": float(np.mean(null_vals > thr)),
                   "excess_pts": 100 * (float(np.mean(ov > thr)) - float(np.mean(null_vals > thr))),
                   "top_partner_is_own_clone": float(np.mean(list(own.values()))),
                   "hist_obs": np.histogram(ov, KBINS)[0].tolist(),
                   "hist_null_per_perm": (np.histogram(null_vals, KBINS)[0] / NPERM).tolist()}
    else:
        partner = {"high_g_cells": 0}
    summ = {"group": group, "calibration": cal, "lineage": out_lineage, "partner": partner,
            "seconds": time.time() - t0}
    json.dump(summ, open(os.path.join(RES, f"lineage_{group}.json"), "w"), indent=1)
    print(json.dumps({"lineage": {k: v for k, v in out_lineage.items() if not k.startswith("hist")},
                      "partner": {k: v for k, v in partner.items() if not k.startswith("hist")},
                      "calibration": {s: {k: v for k, v in c.items() if not k.startswith("hist")}
                                      for s, c in cal.items()}}, indent=1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
