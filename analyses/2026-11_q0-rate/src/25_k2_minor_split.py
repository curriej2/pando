"""Q0 Step 1K follow-up (approved by Justin 2026-11-06): what ARE the unflagged minors, and how many genuinely different
histories own their UMIs?  Descriptive check of Step 1K's class definitions (notes/q0_draft.md "Clarification of Step
1K's classes"); no decision rule.

Per evaluable entry (cell, tape) exactly as src/19 build_all / src/21:
 (1) N = highest-UMI clean non-top row (the 'unflagged minor' of K2), classified by its relation to the top row T, over
     the sites filled in BOTH (Hamming distance D_s per site, 7-nt inserts):
       edit-distinct  : some site with D_s >= 2 and both inserts in the 99.95% alphabet (the flag's own rule)
       out-of-alphabet: else some site with D_s >= 2 (difference involves an artefact insert)
       1-nt variant   : else max D_s == 1
       prefix         : all shared sites identical, depths differ (one history is a prefix of the other)
       same inserts, other m : all sites identical, depth equal, monomer_num differs
     crossed with omega bins (< 0.05 / 0.05-0.95 / >= 0.95) from results/k2_struct_<capture>.tsv.gz.
 (2) the honest panel d: entries with ANY edit-distinct alternative A (highest-UMI one), split flagged / unflagged,
     crossed with omega(A).  Own-UMI different histories discarded by winner-take-all = A with omega >= 0.95;
     the old flag missed = the unflagged share of those.
Writes results/k2_minor_<group>.json (aggregates).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/25_k2_minor_split.py Mouse3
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
CATS = ["edit-distinct", "out-of-alphabet", "1-nt variant", "prefix", "same inserts, other m"]


def obins(om):
    om = np.asarray(om, float)
    n = len(om)
    if not n:
        return {"n": 0}
    return {"n": int(n), "lt05_pct": float(100 * (om < 0.05).mean()),
            "mid_pct": float(100 * ((om >= 0.05) & (om < 0.95)).mean()),
            "ge95_pct": float(100 * (om >= 0.95).mean()), "n_ge95": int((om >= 0.95).sum()),
            "omega_median": float(np.median(om))}


def classify(ev, suf, alphabet):
    """Relation of the row with columns Site*_<suf>, m_<suf> to the top row (Site*, m)."""
    n = len(ev)
    ed = np.zeros(n, bool); maxd = np.zeros(n, int); dT = np.zeros(n, int); dX = np.zeros(n, int)
    for s in SITES:
        t, tok = M.to_bytes(ev[s].fillna("")); x, xok = M.to_bytes(ev[s + suf].fillna(""))
        both = tok & xok
        D = np.where(both, (t != x).sum(axis=1), 0)
        maxd = np.maximum(maxd, D)
        inA = ev[s].isin(alphabet).to_numpy() & ev[s + suf].isin(alphabet).to_numpy()
        ed |= both & inA & (D >= 2)
        dT += tok; dX += xok
    m_eq = ev["m"].to_numpy() == ev["m" + suf].to_numpy()
    cat = np.where(ed, CATS[0], np.where(maxd >= 2, CATS[1], np.where(maxd == 1, CATS[2],
                   np.where(dT != dX, CATS[3], np.where(~m_eq, CATS[4], "identical?")))))
    return cat


def main(group):
    t0 = time.time()
    ev, _ = K1.build_all(group)
    ins = pd.concat([ev[s] for s in SITES]); ins = ins[ins.str.len() == 7]
    vc = ins.value_counts(); cum = vc.cumsum() / vc.sum()
    alphabet = set(vc.index[: int(np.searchsorted(cum.to_numpy(), 0.9995) + 1)])   # as build_all
    tabs = [pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str},
                        keep_default_na=False, na_values={"r_owned": [""], "omega": [""]},
                        usecols=["CellID", "TargetBC", "key", "omega"])
            for lab, _, _ in F.GROUPS[group]]
    T = pd.concat(tabs, ignore_index=True)
    k = ["CellID", "TargetBC", "key"]
    out = {"group": group, "entries": int(len(ev)), "flagged": int(ev["flag"].sum())}

    # (1) unflagged minors N by relation to T
    un = ev[(~ev["flag"]) & ev["Site1_N"].notna()].copy()
    un["cat"] = classify(un, "_N", alphabet)
    S = un[[s + "_N" for s in SITES]].fillna("").rename(columns={s + "_N": s for s in SITES})
    un["key"] = K1.keystr(S.assign(m=un["m_N"]), SITES, "m")
    j = un[["CellID", "TargetBC", "key", "cat"]].merge(T, on=k, how="left")
    out["minor_n"] = int(len(j)); out["minor_found"] = int(j["omega"].notna().sum())
    out["minor_by_relation"] = {c: {**obins(j.loc[(j["cat"] == c) & j["omega"].notna(), "omega"]),
                                    "share_of_minors_pct": float(100 * (j["cat"] == c).mean())}
                                for c in CATS + ["identical?"] if (j["cat"] == c).any()}

    # (2) entries with an edit-distinct alternative A
    ha = ev[ev["Site1_A"].notna()].copy()
    S = ha[[s + "_A" for s in SITES]].fillna("").rename(columns={s + "_A": s for s in SITES})
    ha["key"] = K1.keystr(S.assign(m=ha["m_A"]), SITES, "m")
    ja = ha[["CellID", "TargetBC", "key", "flag", "u_A"]].merge(T, on=k, how="left")
    ja = ja[ja["omega"].notna()]
    fl, uf = ja[ja["flag"]], ja[~ja["flag"]]
    out["editdistinct_alt"] = {"entries_with_A": int(len(ha)), "found": int(len(ja)),
                               "flagged": obins(fl["omega"]), "unflagged": obins(uf["omega"]),
                               "unflagged_reason_uA_lt3_pct": float(100 * (uf["u_A"] < M.U0).mean()) if len(uf) else None}
    own_f, own_u = int((fl["omega"] >= 0.95).sum()), int((uf["omega"] >= 0.95).sum())
    out["own_umi_different_histories"] = {
        "total": own_f + own_u, "flagged": own_f, "missed_by_flag": own_u,
        "missed_pct": float(100 * own_u / (own_f + own_u)) if own_f + own_u else None,
        "per_entry_pct": float(100 * (own_f + own_u) / len(ev))}
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k2_minor_{group}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
