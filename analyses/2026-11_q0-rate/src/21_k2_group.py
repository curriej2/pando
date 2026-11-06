"""Q0 Step 1K, part K2, per group: UMI ownership by class (proposal approved 2026-11-06, notes/q0_draft.md).
Classes exactly as K1 (src/19_chimera_k1.py build_all): top T of every evaluable entry (baseline); S of Tier A
entries (Step 1C' pairs, mice); S of other flagged entries; S_N (highest-UMI clean non-top row) of unflagged
entries.  No depth restriction (K2 does not rely on chance identity).  Structures are joined to the per-capture
ownership tables results/k2_struct_<capture>.tsv.gz (src/20_umi_k2.py) on (CellID, TargetBC, key).
Per class: structures, UMIs, omega median, share omega < 0.5, share owning no UMI, median reads per owned UMI.
Reading rule (pre-set): Tier A omega median >= 0.8 => separate molecules; <= 0.2 => PCR derivatives; between =>
mixture.  Abandon: top molecules' median omega < 0.8.
Writes results/k2_<group>.json (aggregates + omega histograms).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/21_k2_group.py Mouse3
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
F, SITES = K1.F, K1.SITES
OB = np.linspace(0, 1, 21)


def main(group):
    t0 = time.time()
    ev, _ = K1.build_all(group)
    ev["cls"] = np.where(ev["flag"], "flagged", "minor")
    pth = os.path.join(RES, f"clade2_pairs_{group}.tsv.gz")
    if os.path.exists(pth):
        pr = pd.read_csv(pth, sep="\t")
        ta = set(zip(pr.loc[pr["tierA"], "clone"], pr.loc[pr["tierA"], "tape"]))
        isA = np.array([(c, z) in ta for c, z in zip(ev["clone"], ev["TargetBC"])]) & ev["flag"].to_numpy()
        ev.loc[isA, "cls"] = "tierA"
    S = pd.DataFrame({s: np.where(ev["cls"] == "minor", ev[s + "_N"], ev[s + "_A"]) for s in SITES})
    S["m"] = np.where(ev["cls"] == "minor", ev["m_N"], ev["m_A"])
    has = S[SITES[0]].notna().to_numpy()
    S = S.fillna({s: "" for s in SITES})
    ev["keyS"] = K1.keystr(S, SITES, "m"); ev["keyT"] = K1.keystr(ev, SITES, "m")
    tabs = [pd.read_csv(os.path.join(RES, f"k2_struct_{lab}.tsv.gz"), sep="\t", dtype={"key": str},
                        keep_default_na=False, na_values={"r_owned": [""], "omega": [""]})
            for lab, _, _ in F.GROUPS[group]]
    T = pd.concat(tabs, ignore_index=True)
    k = ["CellID", "TargetBC", "key"]
    qs = {"top": ev[["CellID", "TargetBC", "keyT"]].rename(columns={"keyT": "key"})}
    for c in ("tierA", "flagged", "minor"):
        sel = has & (ev["cls"] == c).to_numpy()
        qs[c] = ev.loc[sel, ["CellID", "TargetBC", "keyS"]].rename(columns={"keyS": "key"})
    out = {"group": group, "classes": {}}
    for c, q in qs.items():
        j = q.merge(T, on=k, how="left")
        found = j["n_UMI"].notna()
        jj = j[found]
        if not len(jj):
            out["classes"][c] = {"n": int(len(q)), "found": 0}
            continue
        om = jj["omega"].astype(float)
        out["classes"][c] = {
            "n": int(len(q)), "found": int(found.sum()), "umis": int(jj["n_UMI"].sum()),
            "omega_median": float(om.median()), "omega_mean": float(om.mean()),
            "omega_lt_0.5_pct": float(100 * (om < 0.5).mean()), "owns_none_pct": float(100 * (jj["owned"] == 0).mean()),
            "r_owned_median": float(jj["r_owned"].astype(float).median()),
            "r_all_median": float(jj["r_all"].astype(float).median()),
            "omega_hist": np.histogram(om.clip(0, 1), bins=OB)[0].tolist()}
    tA = out["classes"].get("tierA", {}).get("omega_median")
    out["abandon_top_omega_lt_0.8"] = out["classes"]["top"]["omega_median"] < 0.8
    out["tierA_verdict"] = (None if tA is None else "separate molecules" if tA >= 0.8 else
                            "PCR derivatives" if tA <= 0.2 else "mixture")
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k2_{group}.json"), "w"), indent=1)
    print(json.dumps({c: {kk: v for kk, v in d.items() if kk != "omega_hist"} for c, d in out["classes"].items()},
                     indent=1))
    print(out["tierA_verdict"], "abandon:", out["abandon_top_omega_lt_0.8"])


if __name__ == "__main__":
    main(sys.argv[1])
