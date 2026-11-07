"""Q0 check (Justin's request 2026-11-06): how prevalent are GENUINE second molecules once prefixes are removed?
Extended rule (Justin, 2026-11-06): if one structure is a prefix of the other (all shared inserts identical, any depth step;
also identical inserts with a different monomer_num), keep the deeper; the shallower adds no information.
Genuine second molecule = clean non-top row, n_UMI >= 2 (Park's floor), omega >= 0.95 (owns its UMIs, K2), NOT a prefix of the
top (and the top not a prefix of it).  Classified by relation to the top over shared sites: edit-distinct (>= 2 nt at a site,
both in the 99.95% alphabet), 1-nt variant, out-of-alphabet difference.
Per arm: % of evaluable cell x tape entries with >= 1 genuine second (any class / edit-distinct); for the strongest genuine
edit-distinct second: n_UMI bins, n_UMI ratio to the top, delta (first differing shared site, 0 = insert 1), and the share of
entries with >= 2 genuine edit-distinct seconds.  Entries/rows exactly as src/19 build_all; omega from k2_struct tables.
Writes results/k2_genuine_<group>.json (aggregates).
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


def main(group):
    t0 = time.time()
    ev, rows = K1.build_all(group)
    ins = pd.concat([ev[s] for s in SITES]); ins = ins[ins.str.len() == 7]
    vc = ins.value_counts(); cum = vc.cumsum() / vc.sum()
    alphabet = set(vc.index[: int(np.searchsorted(cum.to_numpy(), 0.9995) + 1)])
    key = ["CellID", "TargetBC"]
    top = ev[key + SITES + ["m", "n_UMI"]].copy()
    alt = rows[~rows["top"]].merge(top, on=key, suffixes=("", "_T"))
    n = len(alt)
    ed = np.zeros(n, bool); maxd = np.zeros(n, int); delta = np.full(n, 99)
    for i, s in enumerate(SITES):
        x, xok = M.to_bytes(alt[s].fillna("")); t, tok = M.to_bytes(alt[s + "_T"].fillna(""))
        both = xok & tok
        D = np.where(both, (x != t).sum(axis=1), 0)
        maxd = np.maximum(maxd, D)
        ed |= both & (D >= 2) & alt[s].isin(alphabet).to_numpy() & alt[s + "_T"].isin(alphabet).to_numpy()
        delta = np.where((delta == 99) & (D > 0), i, delta)
    alt["cls"] = np.where(ed, "edit-distinct", np.where(maxd >= 2, "out-of-alphabet",
                          np.where(maxd == 1, "1-nt variant", "prefix")))
    alt["delta"] = delta
    alt["key"] = K1.keystr(alt, SITES, "m")
    T = pd.concat([pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str},
                               keep_default_na=False, na_values={"omega": [""]},
                               usecols=["CellID", "TargetBC", "key", "n_UMI", "omega"])
                   for lab, _, _ in F.GROUPS[group]], ignore_index=True)
    alt = alt.merge(T.rename(columns={"n_UMI": "u_X"}), on=key + ["key"], how="left")
    found = float(alt["omega"].notna().mean())
    g = alt[(alt["omega"] >= 0.95) & (alt["cls"] != "prefix")]
    N = len(ev)
    out = {"group": group, "entries": int(N), "alt_rows": int(n), "alt_found_in_k2_pct": 100 * found,
           "alt_rows_by_class_pct": {c: float(100 * (alt["cls"] == c).mean()) for c in alt["cls"].unique()},
           "genuine_any_entries_pct": float(100 * g.groupby(key).ngroups / N),
           "genuine_by_class_entries_pct": {c: float(100 * g[g["cls"] == c].groupby(key).ngroups / N)
                                            for c in ("edit-distinct", "1-nt variant", "out-of-alphabet")}}
    e = g[g["cls"] == "edit-distinct"]
    if len(e):
        cnt = e.groupby(key).size()
        best = e.loc[e.groupby(key)["u_X"].idxmax()]
        u = best["u_X"].to_numpy()
        out["edit_distinct_strongest"] = {
            "entries": int(len(best)),
            "nUMI_bins_pct": {"2": float(100 * (u == 2).mean()), "3-4": float(100 * ((u >= 3) & (u <= 4)).mean()),
                              "5-9": float(100 * ((u >= 5) & (u <= 9)).mean()), ">=10": float(100 * (u >= 10).mean())},
            "nUMI_median": float(np.median(u)),
            "ratio_to_top_median": float((best["u_X"] / best["n_UMI"]).median()),
            "delta_pct": {str(k): float(v) for k, v in (100 * best["delta"].value_counts(normalize=True)).sort_index().items()},
            "entries_with_ge2_genuine_ed_pct": float(100 * (cnt >= 2).mean())}
        out["genuine_ed_entries_pct_at_nUMI_ge3"] = float(100 * (best["u_X"] >= 3).sum() / N)
        out["genuine_ed_entries_pct_at_nUMI_ge5"] = float(100 * (best["u_X"] >= 5).sum() / N)
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k2_genuine_{group}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
