"""Q0 Step 1K follow-up 2 (approved by Justin 2026-11-06): are own-UMI 'prefix' molecules deeper or shallower than the
winner, and how much depth does winner-take-all lose?  Spec + reading rule fixed before the run in notes/q0_draft.md
("Prefix-direction check").  Entries/rows exactly as src/19 build_all; omega from results/k2_struct_<capture>.tsv.gz.
Writes results/k2_prefix_<group>.json (aggregates).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/26_prefix_direction.py Mouse3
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
    key = ["CellID", "TargetBC"]
    top = ev[key + SITES + ["m", "n_UMI"]].copy()
    top["dT"] = K1.depth_cols(top, SITES)
    alt = rows[~rows["top"]].merge(top, on=key, suffixes=("", "_T"))
    alt["dX"] = K1.depth_cols(alt, SITES)
    same = np.ones(len(alt), bool)
    for s in SITES:
        a, t = alt[s].fillna("").to_numpy(), alt[s + "_T"].fillna("").to_numpy()
        both = (a != "") & (t != "")
        same &= ~both | (a == t)
    pre = alt[same & (alt["dX"].to_numpy() != alt["dT"].to_numpy())].copy()
    pre["key"] = K1.keystr(pre, SITES, "m")
    T = pd.concat([pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str},
                               keep_default_na=False, na_values={"omega": [""]},
                               usecols=["CellID", "TargetBC", "key", "n_UMI", "omega"])
                   for lab, _, _ in F.GROUPS[group]], ignore_index=True)
    pre = pre.merge(T.rename(columns={"n_UMI": "u_X"}), on=key + ["key"], how="left")
    found = float(pre["omega"].notna().mean()) if len(pre) else None
    own = pre[pre["omega"] >= 0.95]
    deep = own[own["dX"] > own["dT"]]
    shal = own[own["dX"] < own["dT"]]
    e_any = own.groupby(key).size().index
    e_deep = set(deep.groupby(key).size().index); e_shal = set(shal.groupby(key).size().index)
    nb = len(e_deep & e_shal)
    dd = deep.loc[deep.groupby(key)["dX"].idxmax()]          # deepest own-UMI prefix per entry
    n = len(ev)
    trans = pd.crosstab(dd["dT"], dd["dX"])
    out = {"group": group, "entries": int(n), "mean_dT": float(top["dT"].mean()),
           "prefix_rows_all": int(len(pre)), "prefix_rows_found_in_k2_pct": None if found is None else 100 * found,
           "entries_with_own_prefix_pct": float(100 * len(e_any) / n),
           "of_those_deeper_only_pct": float(100 * (len(e_deep) - nb) / max(len(e_any), 1)),
           "of_those_shallower_only_pct": float(100 * (len(e_shal) - nb) / max(len(e_any), 1)),
           "of_those_both_pct": float(100 * nb / max(len(e_any), 1)),
           "deeper": {"entries": int(len(dd)),
                      "tie_with_T_pct": float(100 * (dd["u_X"] == dd["n_UMI"]).mean()) if len(dd) else None,
                      "uX_over_uT_median": float((dd["u_X"] / dd["n_UMI"]).median()) if len(dd) else None,
                      "T_closed_pct": float(100 * (dd["m_T"] == dd["dT"]).mean()) if len(dd) else None,
                      "depth_gain_median": float((dd["dX"] - dd["dT"]).median()) if len(dd) else None,
                      "transitions_dT_to_dX": {f"{int(a)}->{int(b)}": int(trans.loc[a, b]) for a in trans.index
                                               for b in trans.columns if trans.loc[a, b]}},
           "shallower": {"entries": int(len(e_shal)),
                         "uX_over_uT_median": float((shal["u_X"] / shal["n_UMI"]).median()) if len(shal) else None},
           "delta_bar_edits_per_tape": float((dd["dX"] - dd["dT"]).sum() / n),
           "runtime_s": time.time() - t0}
    json.dump(out, open(os.path.join(RES, f"k2_prefix_{group}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
