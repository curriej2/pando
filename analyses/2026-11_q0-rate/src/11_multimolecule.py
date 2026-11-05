"""Q0 Step 1D, per group: more than one molecule per cell x tape -- copies, doublets or contamination?
Proposal approved 2026-11-05 (notes/q0_draft.md "PROPOSAL (2026-11-05 ...): Step 1D").

Rows = ALL raw TAPE_raw rows (each a distinct parsed structure, n_UMI >= 2) on Cell Ranger called cells that are rows
of our EditTable, 166 tapes, keyed by CellID (loader: analyses/2026-11_pipeline-trace/src/04_funnel.py; READ-ONLY).
Entry e = (CellID, tape).  Top row T_e = Step5 winner (max n_UMI, idxmax tie rule).  Evaluable iff T_e is CLEAN
(not "NA", note lacks MONOMER_END, every non-empty site is 7 nt).
Alphabet = the group's 7-nt inserts (from clean top rows), most frequent first, up to 99.95% cumulative frequency.
Edit-distinct alternative: a clean non-top row that, at some site j, carries a 7-nt alphabet insert where T_e also
carries a 7-nt alphabet insert and the two differ at >= 2 nt.  Length-distinct: identical sites, different monomer_num.
u_A = max n_UMI over edit-distinct alternatives; phi = u_A / (u_T + u_A).  Flag iff u_A >= 3 and phi >= 0.2
(grid u_A in {2,3,5} x phi in {0.1,0.2,0.33}).  Same thresholds define a length-distinct flag (for Test S only).
Foreign match (flagged entries): is A_e's exact structure (sites + monomer_num) the TOP structure of another cell
of the same capture?  -> other clone (cells with no ClonalBC count as other) / same clone only / none.
Test D: g_c over cells with >= 10 evaluable entries; null = flags shuffled across cells within (clone, tape), 20 perms.
Test K: clones with >= 20 evaluable cells, (clone, tape) pairs with >= 10 evaluable cells; h >= 0.5;
        null = flags shuffled across tapes within each cell, 20 perms.
Test S: short share s = (P+C)/(O+F+C+P) over evaluable edited entries, all vs entries with neither flag.
Writes results/multi_<group>.json (aggregates), results/multi_pertape_<group>.tsv.gz and
results/multi_percell_<group>.tsv.gz (gitignored).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/11_multimolecule.py Mouse3
"""
import collections
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FUNNEL = os.path.join(HERE, "..", "..", "2026-11_pipeline-trace", "src", "04_funnel.py")
CLONES = "/data1/choij10/justin/pando/data/cancer_metastasis/clonalbc_percell_hamming1_corrected.csv"
spec = importlib.util.spec_from_file_location("funnel", FUNNEL)
F = importlib.util.module_from_spec(spec)
spec.loader.exec_module(F)
SITES = F.SITES
GRID_U, GRID_PHI = (2, 3, 5), (0.1, 0.2, 0.33)
U0, PHI0 = 3, 0.2
NPERM, SEED = 20, 5112026


def clean_mask(d):
    S = d[SITES].to_numpy()
    na = (S == "NA").all(axis=1)
    L = np.column_stack([d[s].str.len().to_numpy() for s in SITES])
    junk = ((L > 0) & (L != 7)).any(axis=1)
    rt = d["note"].str.contains("MONOMER_END").to_numpy()
    return ~na & ~junk & ~rt


def depth_of(d):
    L = np.column_stack([d[s].str.len().to_numpy() for s in SITES]) > 0
    return np.where(L.all(axis=1), 6, np.argmin(L, axis=1))


def to_bytes(col):
    a = np.zeros((len(col), 7), dtype=np.uint8)
    ok = col.str.len().to_numpy() == 7
    if ok.any():
        a[ok] = np.frombuffer("".join(col[ok].tolist()).encode(), dtype=np.uint8).reshape(-1, 7)
    return a, ok


def within_shuffle(values, strata, rng):
    """Permute `values` within each stratum (vectorised)."""
    base = np.lexsort((np.arange(len(strata)), strata))
    perm = np.lexsort((rng.random(len(strata)), strata))
    out = np.empty_like(values)
    out[base] = values[perm]
    return out


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    tset = set(F.tapes_166())
    et = pd.read_csv(os.path.join(F.OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0, usecols=[0])
    Fset = set(et.index)
    parts = []
    for label, path, cpath in F.GROUPS[group]:
        d, _ = F.load_member(label, path, cpath)
        parts.append(d[d["called"] & d["TargetBC"].isin(tset) & d["CellID"].isin(Fset)])
    df = pd.concat(parts, ignore_index=True)
    del parts
    df["m"] = df["monomer_num"].astype(int)
    df["clean"] = clean_mask(df)
    top_idx = F.winners(df, "CellID").index.to_numpy()
    df["top"] = False
    df.loc[top_idx, "top"] = True
    cl = pd.read_csv(CLONES).set_index("CellID")["ClonalBC"]
    print(f"[load] {group}: {len(df):,} rows, {len(top_idx):,} entries, {time.time() - t0:.0f}s", flush=True)

    top = df[df["top"]].copy()
    top["d"] = depth_of(top)
    top["clone"] = top["CellID"].map(cl).fillna("__none__")
    ev = top[top["clean"]].copy()

    # alphabet from clean top rows
    ins = pd.concat([ev[s] for s in SITES])
    ins = ins[ins.str.len() == 7]
    vc = ins.value_counts()
    cum = vc.cumsum() / vc.sum()
    alphabet = set(vc.index[: int(np.searchsorted(cum.to_numpy(), 0.9995) + 1)])

    # alternatives: clean non-top rows of evaluable entries
    key = ["CellID", "TargetBC"]
    alt = df[(~df["top"]) & df["clean"]].merge(ev[key + SITES + ["m", "n_UMI"]], on=key, suffixes=("", "_T"))
    edit_d = np.zeros(len(alt), dtype=bool)
    same_all = np.ones(len(alt), dtype=bool)
    for s in SITES:
        a, aok = to_bytes(alt[s]); t, tok = to_bytes(alt[s + "_T"])
        both = aok & tok & alt[s].isin(alphabet).to_numpy() & alt[s + "_T"].isin(alphabet).to_numpy()
        edit_d |= both & ((a != t).sum(axis=1) >= 2)
        same_all &= (alt[s].to_numpy() == alt[s + "_T"].to_numpy())
    len_d = same_all & (alt["m"].to_numpy() != alt["m_T"].to_numpy())
    alt["edit_d"], alt["len_d"] = edit_d, len_d
    ae = alt[alt["edit_d"]]
    best = ae.loc[ae.groupby(key)["n_UMI"].idxmax()] if len(ae) else ae
    ev = ev.merge(best[key + ["n_UMI", "m"] + SITES].rename(columns={"n_UMI": "u_A", "m": "m_A",
                                                                    **{s: s + "_A" for s in SITES}}),
                  on=key, how="left")
    uL = alt[alt["len_d"]].groupby(key)["n_UMI"].max().rename("u_L")
    ev = ev.merge(uL, on=key, how="left")
    ev["u_A"] = ev["u_A"].fillna(0).astype(int)
    ev["u_L"] = ev["u_L"].fillna(0).astype(int)
    uT = ev["n_UMI"].to_numpy()
    uA, uLv = ev["u_A"].to_numpy(), ev["u_L"].to_numpy()
    phi = uA / (uT + uA)
    phiL = uLv / (uT + uLv)
    flag = (uA >= U0) & (phi >= PHI0)
    flagL = (uLv >= U0) & (phiL >= PHI0)
    ev["flag"] = flag
    n_ev = len(ev)
    grid = {f"u{u}_phi{p}": float(np.mean((uA >= u) & (phi >= p))) for u in GRID_U for p in GRID_PHI}

    # foreign match for flagged entries
    tops = top[top["clean"]]
    tkey = tops["Sample"] + "|" + tops["TargetBC"] + "|" + tops[SITES].agg("|".join, axis=1) + "|" + \
        tops["m"].astype(str)
    clone_count = collections.defaultdict(collections.Counter)
    for k, c in zip(tkey.to_numpy(), tops["clone"].to_numpy()):
        clone_count[k][c] += 1
    fe = ev[flag]
    akey = fe["Sample"] + "|" + fe["TargetBC"] + "|" + fe[[s + "_A" for s in SITES]].agg("|".join, axis=1) + "|" + \
        fe["m_A"].astype(int).astype(str)
    fm = collections.Counter()
    fm_by_depth = collections.defaultdict(collections.Counter)
    dA = (fe[[s + "_A" for s in SITES]].apply(lambda col: col.str.len() > 0)).to_numpy()
    dA = np.where(dA.all(axis=1), 6, np.argmin(dA, axis=1))
    for k, c, dd in zip(akey.to_numpy(), fe["clone"].to_numpy(), dA):
        cc = clone_count.get(k, {})
        tot = sum(cc.values())
        same = cc.get(c, 0) if c != "__none__" else 0
        cls = "other_clone" if tot - same > 0 else ("same_clone_only" if same > 0 else "none")
        fm[cls] += 1
        fm_by_depth["d<=2" if dd <= 2 else "d>=3"][cls] += 1
    nf = int(flag.sum())

    # Test S
    st = np.full(n_ev, "", dtype=object)
    m_, d_ = ev["m"].to_numpy(), ev["d"].to_numpy()
    st[(m_ == 6) & (d_ >= 1) & (d_ < 6)] = "O"; st[(m_ == 6) & (d_ == 6)] = "F"
    st[(m_ == d_) & (d_ >= 1) & (d_ < 6)] = "C"; st[(d_ >= 1) & (d_ < m_) & (m_ < 6)] = "P"
    ed = np.isin(st, ["O", "F", "C", "P"])
    sh = np.isin(st, ["C", "P"])
    single = ~flag & ~flagL
    s_all = float(sh[ed].mean()); s_single = float(sh[ed & single].mean())
    mA = ev["m_A"].to_numpy()
    fl_ed = flag & ed
    one_short = float(np.mean(((m_[fl_ed] < 6) & (mA[fl_ed] == 6)) | ((m_[fl_ed] == 6) & (mA[fl_ed] < 6)))) \
        if fl_ed.any() else None

    # capture + per-cell g
    cap = ev.groupby("CellID")["n_UMI"].sum()
    nE = ev.groupby("CellID").size()
    gc = ev.groupby("CellID")["flag"].mean()
    keepc = nE[nE >= 10].index
    capq = pd.qcut(cap.rank(method="first"), 5, labels=False)
    ev["capq"] = ev["CellID"].map(capq).to_numpy()
    flag_by_capq = {str(q + 1): float(ev.loc[ev["capq"] == q, "flag"].mean()) for q in range(5)}

    # Test D
    strata_D = pd.factorize(ev["clone"] + "|" + ev["TargetBC"])[0]
    cell_codes, cells = pd.factorize(ev["CellID"])
    nE_arr = np.bincount(cell_codes)
    use = np.isin(cells, keepc)
    g_obs = np.bincount(cell_codes, weights=flag.astype(float)) / nE_arr
    null_g = []
    for _ in range(NPERM):
        fp = within_shuffle(flag, strata_D, rng)
        null_g.append((np.bincount(cell_codes, weights=fp.astype(float)) / nE_arr)[use])
    null_g = np.concatenate(null_g)
    thr = float(np.quantile(null_g, 0.99))
    obs_share = float(np.mean(g_obs[use] > thr)); null_share = float(np.mean(null_g > thr))
    rho, rho_p = spearmanr(g_obs[use], cap.reindex(cells[use]).to_numpy())
    hist_bins = np.linspace(0, max(0.3, float(np.quantile(g_obs[use], 0.999))), 31)
    h_obs, _ = np.histogram(g_obs[use], bins=hist_bins)
    h_null, _ = np.histogram(null_g, bins=hist_bins)

    # Test K
    csize = ev.groupby("clone")["CellID"].nunique()
    big = set(csize[(csize >= 20) & (csize.index != "__none__")].index)
    kmask = ev["clone"].isin(big).to_numpy()
    pair = pd.factorize(ev["clone"] + "|" + ev["TargetBC"])[0]

    def conc(fl):
        sub_pair = pair[kmask]; sub_fl = fl[kmask].astype(float)
        n_p = np.bincount(sub_pair, minlength=pair.max() + 1)
        f_p = np.bincount(sub_pair, weights=sub_fl, minlength=pair.max() + 1)
        h = np.divide(f_p, n_p, out=np.zeros_like(f_p), where=n_p > 0)
        good = (n_p >= 10) & (h >= 0.5)
        tot = f_p[n_p >= 10].sum()
        return float(f_p[good].sum() / tot) if tot > 0 else float("nan")
    k_obs = conc(flag)
    k_null = float(np.mean([conc(within_shuffle(flag, cell_codes, rng)) for _ in range(NPERM)]))

    # per-tape + per-cell outputs
    pt = ev.groupby("TargetBC").agg(evaluable=("flag", "size"), flagged=("flag", "sum")).reset_index()
    pt.to_csv(os.path.join(RES, f"multi_pertape_{group}.tsv.gz"), sep="\t", index=False)
    pd.DataFrame({"CellID": cells, "n_evaluable": nE_arr, "g": g_obs,
                  "capture": cap.reindex(cells).to_numpy(), "clone": ev.groupby("CellID")["clone"].first()
                  .reindex(cells).to_numpy()}).to_csv(os.path.join(RES, f"multi_percell_{group}.tsv.gz"),
                                                      sep="\t", index=False)
    summ = {
        "group": group, "rows": int(len(df)), "entries": int(len(top)), "evaluable": n_ev,
        "alphabet_size": len(alphabet),
        "flagged": nf, "flagged_frac": nf / n_ev, "grid_flagged_frac": grid,
        "length_distinct_only_frac": float(np.mean(flagL & ~flag)),
        "foreign_match": {k: v / nf for k, v in fm.items()} if nf else {},
        "foreign_match_counts": dict(fm),
        "foreign_match_by_A_depth": {k: dict(v) for k, v in fm_by_depth.items()},
        "testS": {"s_all": s_all, "s_single": s_single, "delta_pts": 100 * (s_all - s_single),
                  "edited_all": int(ed.sum()), "edited_single": int((ed & single).sum()),
                  "flagged_one_short_one_6site": one_short},
        "testD": {"cells_used": int(use.sum()), "null_q99": thr, "obs_share_above": obs_share,
                  "null_share_above": null_share, "excess_pts": 100 * (obs_share - null_share),
                  "spearman_g_capture": float(rho), "spearman_p": float(rho_p),
                  "hist_bins": hist_bins.tolist(), "hist_obs": h_obs.tolist(),
                  "hist_null_per_perm": (h_null / NPERM).tolist()},
        "testK": {"clones_ge20": len(big), "share_flags_in_h_ge_0.5_obs": k_obs, "null": k_null,
                  "ratio": k_obs / k_null if k_null and k_null > 0 else None},
        "flag_by_capture_quintile": flag_by_capq,
        "seconds": time.time() - t0,
    }
    json.dump(summ, open(os.path.join(RES, f"multi_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("testD",)}, indent=1), flush=True)
    print(json.dumps({k: v for k, v in summ["testD"].items() if not k.startswith("hist")}, indent=1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
