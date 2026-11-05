"""Q0 Step 1M, per group: closed short tapes, by (monomer_num, depth).  Proposal approved 2026-11-04
(notes/q0_draft.md "PROPOSAL (2026-11-04, approved as written same day): Step 1M").

Entry = Step5 winner row (max n_UMI, CellID key) per (cell, tape), called cells in our EditTable, 166 tapes,
read from Park's TAPE_raw (keep_default_na=False; loader from analyses/2026-11_pipeline-trace/src/04_funnel.py),
unparsed (all "NA") dropped.  Kept for classification: non-read-through (note lacks MONOMER_END) and junk-free
(every non-empty site is 7 nt).  m = monomer_num, d = leading non-empty sites (d <= m).
States: U d=0 | O m=6, 1<=d<6 | F m=6=d | C m=d<6 (closed short) | P 1<=d<m<6 (short, open) | X m>=7.
Capture guard: cell capture = sum of winner n_UMI over the cell's tapes (all parsed winners); rank quintiles
within the group; closed share C/(O+C+P) per quintile.
Writes results/closed_pertape_<group>.tsv.gz (gitignored) and results/closed_<group>.json (aggregates).
Jihye Park's directory is read READ-ONLY.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 16G \
      analyses/2026-11_q0-rate/src/06_closed_tapes.py Mouse3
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
FUNNEL = os.path.join(HERE, "..", "..", "2026-11_pipeline-trace", "src", "04_funnel.py")
spec = importlib.util.spec_from_file_location("funnel", FUNNEL)
F = importlib.util.module_from_spec(spec)
spec.loader.exec_module(F)
SITES = F.SITES
STATES = ["U", "O", "F", "C", "P", "X"]
MMAX = 12


def main(group):
    t0 = time.time()
    tapes = F.tapes_166()
    tset = set(tapes)
    et = pd.read_csv(os.path.join(F.OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0, usecols=[0])
    Fset = set(et.index)
    parts = []
    for label, path, cpath in F.GROUPS[group]:
        d, _ = F.load_member(label, path, cpath)
        parts.append(d[d["called"] & d["TargetBC"].isin(tset) & d["CellID"].isin(Fset)])
    df = pd.concat(parts, ignore_index=True)
    del parts
    w = F.winners(df, "CellID").reset_index(drop=True)
    del df
    S = w[SITES].to_numpy()
    w = w[~(S == "NA").all(axis=1)].reset_index(drop=True)

    cap = w.groupby("CellID")["n_UMI"].sum()
    q = pd.qcut(cap.rank(method="first"), 5, labels=False)          # rank quintiles 0..4
    w["capq"] = w["CellID"].map(q).to_numpy()

    m = w["monomer_num"].astype(int).to_numpy()
    L = np.column_stack([w[s].str.len().to_numpy() for s in SITES]).astype(int)
    ne = L > 0
    junk = (ne & (L != 7)).any(axis=1)
    rt = w["note"].str.contains("MONOMER_END").to_numpy()
    keep = ~rt & ~junk
    d = np.where(ne.all(axis=1), 6, np.argmin(ne, axis=1))
    st = np.full(len(w), "", dtype=object)
    st[(d == 0)] = "U"
    st[(m == 6) & (d >= 1) & (d < 6)] = "O"
    st[(m == 6) & (d == 6)] = "F"
    st[(m == d) & (d >= 1) & (d < 6)] = "C"
    st[(d >= 1) & (d < m) & (m < 6)] = "P"
    st[(m >= 7) & (d >= 1)] = "X"
    st[(m >= 7) & (d == 0)] = "U"
    unclassified = int((keep & (st == "")).sum())

    k = keep
    tz = w["TargetBC"].to_numpy()
    rows = []
    for z in tapes:
        kz = k & (tz == z)
        r = {"tape": z}
        for s in STATES:
            r[s] = int((kz & (st == s)).sum())
        for dd in range(2, 6):
            r[f"C_d{dd}"] = int((kz & (st == "C") & (d == dd)).sum())
        r["U_m_lt6"] = int((kz & (st == "U") & (m < 6)).sum())
        rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(RES, f"closed_pertape_{group}.tsv.gz"), sep="\t", index=False)

    # joint m x d table (aggregate, all tapes)
    joint = pd.crosstab(pd.Series(np.clip(m[k], 0, MMAX), name="m"), pd.Series(d[k], name="d"))
    capq = {}
    for qq in range(5):
        kq = k & (w["capq"].to_numpy() == qq)
        O_, C_, P_ = [int((kq & (st == s)).sum()) for s in ("O", "C", "P")]
        capq[str(qq + 1)] = {"O": O_, "C": C_, "P": P_, "closed_share": C_ / max(O_ + C_ + P_, 1)}
    summ = {
        "group": group, "parsed_entries": int(len(w)), "kept_nonrt_junkfree": int(k.sum()),
        "unclassified_kept": unclassified,
        "state_counts": {s: int((k & (st == s)).sum()) for s in STATES},
        "U_m_lt6": int((k & (st == "U") & (m < 6)).sum()),
        "C_by_depth": {str(dd): int((k & (st == "C") & (d == dd)).sum()) for dd in range(1, 6)},
        "P_by_m_d": {f"m{mm}_d{dd}": int((k & (st == "P") & (m == mm) & (d == dd)).sum())
                     for mm in range(2, 6) for dd in range(1, mm)},
        "joint_m_by_d": {str(i): {str(c): int(joint.loc[i, c]) for c in joint.columns} for i in joint.index},
        "capture_quintiles": capq,
        "seconds": time.time() - t0,
    }
    json.dump(summ, open(os.path.join(RES, f"closed_{group}.json"), "w"), indent=1)
    print(json.dumps({x: summ[x] for x in ("group", "kept_nonrt_junkfree", "unclassified_kept", "state_counts",
                                           "U_m_lt6", "C_by_depth", "capture_quintiles")}, indent=1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
