"""Figure 4 data: the Step5 filter funnel and the decomposition of "None" (proposal of 2026-11-02,
approved 2026-11-03; analysis CLAUDE.md "PROPOSAL (2026-11-02): figure 4").

For one group:
  * load each member's raw TAPE table (Step1a output) from Jihye Park's directory, READ-ONLY;
  * funnel, keyed on CellID:  R raw barcodes -> C Cell Ranger called cells -> stage 1 (166 tapes)
    -> stage 2 (winner per cell x tape on n_UMI) -> S4 (n_z >= T) -> F (our EditTable rows);
    stage-0 removal = |C & S4| - |F & C & S4|, valid iff F is a subset of C & S4 (reported);
  * GATE: rebuild the wide table exactly as Step5 does (bare-read NA semantics, winner on
    (cBC, TargetBC), melt / pivot / fillna("None")) and compare with our EditTable entry by entry;
  * decomposition of every (cell in F) x (tape in 166) entry by its stage-2 winner, read with
    keep_default_na=False:  N no row | U all sites "" | P all sites "NA" (P* = a parsed row lost)
    | E edited;  under the CellID key (primary) and the cBC key (Step5's own).
Writes results/funnel_<group>.json (aggregates only; no barcodes). Run under Park's env
(pandas 2.3.3), e.g.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 16G \
      analyses/2026-11_pipeline-trace/src/04_funnel.py Mouse3
"""
import ast
import json
import math
import os
import resource
import sys
import time

import numpy as np
import pandas as pd
from pandas._libs.parsers import STR_NA_VALUES

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
LAB = "/data1/choij10/jihye/Cancer_Lineage"          # READ-ONLY
STEP5 = "/data1/choij10/justin/tools/lung-xenograft-lineage/Step5_tape_edit_table.py"
OURS = "/data1/choij10/justin/pando/data/cancer_metastasis"
SITES = [f"Site{i}" for i in range(1, 7)]

T_BY_GROUP = {"Initial": 100, "Subclone": 100, "Mouse1": 20, "Mouse2": 20, "Mouse3": 20}
# per-tape mu-hat medians, analyses/2026-10_likelihood-engine/src/37_tape_clock.py (mice pooled)
MU_HAT = {"Initial": 2.848, "Subclone": 4.601, "Mouse1": 5.407, "Mouse2": 5.407, "Mouse3": 5.407}

INI, SUB = "20250225_CL250213_initial", "20250531_CL250515A_Subclones"
M1, M2, M3 = ("20250531_CL250506A1-6_Mouse1", "20250616_CL250506A9-12_Mouse2",
              "20250616_CL250506A13-16_Mouse4")   # published Mouse3 = lab Mouse4 (barcode match)
FX = "TAPE-from-BAM_6th-ins_trimmed_fx-filter_UMI2_PJH.csv"


def raw(run, stem):
    return f"{LAB}/{run}/TAPE-from-BAM/{stem}"


def called(run, count_dir):
    return f"{LAB}/{run}/{count_dir}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz"


# members in Step5's GROUPS order (row order matters for idxmax ties)
GROUPS = {
    "Initial": [
        ("Initial_1", raw(INI, "20250625_output_CL250213A1_initial_" + FX),
         called(INI, "count_CL250213A1_initial")),
        ("Initial_2", raw(INI, "20250413_output_CL250213B1_initial_TAPE-from-BAM_6th-ins_trimmed_UMI2_PJH.csv"),
         called(INI, "count_CL250213B1_initial")),
    ],
    "Subclone": [
        ("Subclone_1", raw(SUB, "20250701_output_CL250515A1_Subclone1_" + FX), called(SUB, "count_CL250515A1")),
        ("Subclone_2", raw(SUB, "20250701_output_CL250515A2_Subclone2_" + FX), called(SUB, "count_CL250515A2")),
    ],
    "Mouse1": [
        (lab, raw(M1, f"20250626_output_CL250506A{i}_Mouse1-{tag}_" + FX), called(M1, f"count_CL250506A{i}"))
        for lab, i, tag in (("M1_LL", 1, "LLU"), ("M1_LLL", 2, "LLL"), ("M1_R", 3, "R1-4"),
                            ("M1_LN", 4, "LN"), ("M1_TH", 5, "TH"), ("M1_IP", 6, "IP"))
    ],
    "Mouse2": [
        (lab, raw(M2, f"20250630_output_CL250506A{i}_Mouse2-{tag}_" + FX), called(M2, f"count_CL250506A{i}"))
        for lab, i, tag in (("M2_LL1", 9, "LL1"), ("M2_LL2", 10, "LL2"), ("M2_LV", 12, "LV"))
    ],
    "Mouse3": [
        (lab, raw(M3, f"20250626_output_CL250506A{i}_Mouse4-{tag}_" + FX), called(M3, f"count_CL250506A{i}"))
        for lab, i, tag in (("M3_LL1", 13, "LL1"), ("M3_LL2", 14, "LL2"), ("M3_LV", 16, "LV"))
    ],
}


def tapes_166():
    """The curated TargetBC list, read out of Step5's source (as Step7a does)."""
    tree = ast.parse(open(STEP5).read())
    for node in tree.body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") == "SELECTED_STATIC_BARCODES":
            vals = ast.literal_eval(node.value)
            assert len(set(vals)) == len(vals), "duplicate TargetBCs in Step5 list"
            return list(vals)
    raise SystemExit("SELECTED_STATIC_BARCODES not found in Step5")


def load_member(label, path, called_path):
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    df["n_UMI"] = df["n_UMI"].astype(np.int64)
    df["CellID"] = df["cBC"].str.split("-").str[0] + "-1_" + label
    df["Sample"] = label
    cells = set(pd.read_csv(called_path, header=None, compression="gzip")[0].astype(str))
    df["called"] = df["cBC"].isin(cells)
    return df, len(cells)


def stage_counts(d):
    return {"rows": int(len(d)), "cells": int(d["CellID"].nunique()),
            "entries": int(d[["CellID", "TargetBC"]].drop_duplicates().shape[0])}


def row_kind(d):
    s = d[SITES].to_numpy()
    all_na = (s == "NA").all(axis=1)
    all_empty = (s == "").all(axis=1)
    return np.where(all_na, "P", np.where(all_empty, "U", "E"))


def winners(d, key):
    idx = d.groupby([key, "TargetBC"], sort=False)["n_UMI"].idxmax()
    return d.loc[idx.to_numpy()]


def step5_pivot(top):
    """Stage 5 exactly as Step5 writes it, from a winner table with Step5's NA semantics."""
    long = top.melt(id_vars=["CellID", "TargetBC"], value_vars=SITES, var_name="Site",
                    value_name="Insert")
    long["Insert"] = long["Insert"].fillna("None")
    long["Feature"] = long["TargetBC"] + "." + long["Site"]
    wide = long.pivot(index="CellID", columns="Feature", values="Insert").fillna("None")
    return wide.reindex(sorted(wide.columns), axis=1)


def quart(x):
    x = np.asarray(x)
    if x.size == 0:
        return None
    q = np.percentile(x, [25, 50, 75])
    return {"q25": float(q[0]), "median": float(q[1]), "q75": float(q[2]), "n": int(x.size)}


def decompose(dF, key, nF, tapes):
    """Classify every (cell in F, tape) entry by its stage-2 winner under `key`."""
    kind = pd.Series(row_kind(dF), index=dF.index)
    w = winners(dF, key)
    wk = kind.loc[w.index]
    has_parsed = (dF.assign(_e=(kind == "E")).groupby([key, "TargetBC"], sort=False)["_e"].any())
    hp = has_parsed.reindex(pd.MultiIndex.from_frame(w[[key, "TargetBC"]])).to_numpy()
    n_entries = nF * len(tapes)
    present = int(w[["CellID", "TargetBC"]].drop_duplicates().shape[0])
    U = int((wk == "U").sum())
    P = int((wk == "P").sum())
    Pstar = int(((wk == "P").to_numpy() & hp).sum())
    E = int((wk == "E").sum())
    N = n_entries - present
    none = N + U + P
    out = {
        "entries": n_entries, "N_not_captured": N, "U_unedited": U, "P_unparsed": P,
        "Pstar_call_erased": Pstar, "E_edited": E, "all_none": none,
        "pi_N": N / none, "pi_U": U / none, "pi_P": P / none, "pi_Pstar": Pstar / none,
        "pi_U_plus_P": (U + P) / none,
        "unedited_share_of_captured": U / (U + E) if U + E else None,
        "n_UMI_P_winners": quart(w.loc[(wk == "P").to_numpy(), "n_UMI"]),
        "n_UMI_E_winners": quart(w.loc[(wk == "E").to_numpy(), "n_UMI"]),
        "n_UMI_U_winners": quart(w.loc[(wk == "U").to_numpy(), "n_UMI"]),
    }
    return out, w, wk


def main(group):
    t0 = time.time()
    tapes = tapes_166()
    T = T_BY_GROUP[group]
    parts, n_called = [], {}
    for label, path, cpath in GROUPS[group]:
        d, nc = load_member(label, path, cpath)
        parts.append(d)
        n_called[label] = nc
        print(f"[load] {label}: {len(d):,} rows, {d['CellID'].nunique():,} barcodes, "
              f"{nc:,} Cell Ranger cells, {int(d['called'].sum()):,} rows on called cells", flush=True)
    df = pd.concat(parts, ignore_index=True)
    del parts

    et = pd.read_csv(os.path.join(OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0)
    F = pd.Index(et.index)
    Fset = set(F)
    print(f"[ours] EditTable: {len(F):,} cells x {et.shape[1]} columns", flush=True)

    # ---------------- funnel (CellID key) ----------------
    in166 = df["TargetBC"].isin(set(tapes))
    funnel = {"R_raw": stage_counts(df)}
    dC = df[df["called"]]
    funnel["C_called"] = stage_counts(dC)
    dC1 = dC[in166.loc[dC.index]]
    funnel["S1_166_tapes"] = stage_counts(dC1)
    w2 = winners(dC1, "CellID")
    funnel["S2_winner"] = stage_counts(w2)
    nz = w2.groupby("CellID").size()
    S4 = set(nz.index[nz >= T])
    Ccells = set(dC["CellID"])
    CS4 = Ccells & S4
    funnel["S4_tape_floor"] = {"cells": len(CS4), "entries": int(nz[nz >= T].sum()), "T": T}
    funnel["F_ours"] = {"cells": len(F)}
    F_not_C = len(Fset - Ccells)
    F_not_S4 = len(Fset - S4)
    nz_F = nz.reindex(F).fillna(0)
    checks = {
        "F_not_in_C": F_not_C, "F_not_in_S4": F_not_S4,
        "min_nz_over_F": int(nz_F.min()), "F_with_nz_below_100": int((nz_F < 100).sum()),
        "stage0_removed_within_C_S4": len(CS4) - len(Fset & CS4),
        "subset_holds": F_not_C == 0 and F_not_S4 == 0,
    }
    # Step5's own key: tape count per cBC pooled over captures
    nz_cbc = winners(dC1, "cBC").groupby("cBC").size()
    keep_cbc = set(nz_cbc.index[nz_cbc >= T])
    checks["F_not_in_S4_cBC_key"] = int((~pd.Series(F.str.split("_", n=1).str[0])
                                         .isin({b.split("-")[0] + "-1" for b in keep_cbc})).sum())
    print(f"[funnel] {json.dumps(funnel)}\n[checks] {json.dumps(checks)}", flush=True)

    # ---------------- gate: round-trip against our EditTable ----------------
    dF = df[df["CellID"].isin(Fset) & in166].copy()
    mimic = dF.copy()
    na_tokens = set(STR_NA_VALUES)
    for s in SITES:                                    # Step5's bare pd.read_csv semantics
        mimic.loc[mimic[s].isin(na_tokens), s] = np.nan
    gate = {}
    for key in ("cBC", "CellID"):
        wide = step5_pivot(winners(mimic, key))
        rows_missing = int(len(F.difference(wide.index)))
        cols_equal = list(wide.columns) == list(et.columns)
        w_al = wide.reindex(index=F, columns=et.columns)
        mism = int((w_al.to_numpy() != et.to_numpy()).sum())
        gate[key] = {"rows_missing_from_rebuild": rows_missing, "extra_rows_in_rebuild":
                     int(len(wide.index.difference(F))), "columns_identical": cols_equal,
                     "mismatched_entries": mism, "total_site_entries": int(et.size),
                     "PASS": rows_missing == 0 and cols_equal and mism == 0}
        print(f"[gate] key={key}: {json.dumps(gate[key])}", flush=True)
        del wide, w_al
    gate_pass = gate["cBC"]["PASS"] or gate["CellID"]["PASS"]

    # ---------------- decomposition ----------------
    arr = et.to_numpy().reshape(len(F), -1, 6)
    blk = [c.rsplit(".", 1) for c in et.columns]       # columns come in TargetBC blocks of 6 sites
    assert all(blk[i][0] == blk[i - i % 6][0] and blk[i][1] == f"Site{i % 6 + 1}"
               for i in range(len(blk))), "EditTable columns are not TargetBC x Site1..6 blocks"
    assert set(b[0] for b in blk) <= set(tapes), "EditTable has a tape outside the 166"
    et_all_none = int((arr == "None").all(axis=2).sum())
    dec = {}
    for key in ("CellID", "cBC"):
        out, w, wk = decompose(dF, key, len(F), tapes)
        dec[key] = out
        print(f"[decomp] key={key}: {json.dumps({k: v for k, v in out.items() if not k.startswith('n_UMI')})}",
              flush=True)
    dec["edit_table_all_none_entries"] = et_all_none
    dec["exp_minus_mu_hat"] = math.exp(-MU_HAT[group])
    dec["mu_hat_used"] = MU_HAT[group]

    # barcode merge size: F cells whose cBC appears under another CellID in the pooled rows
    cbc_of = dF[["cBC", "CellID"]].drop_duplicates()
    shared = cbc_of.groupby("cBC")["CellID"].nunique()
    merged_cells = int(cbc_of[cbc_of["cBC"].isin(shared.index[shared > 1])]["CellID"].nunique())

    out = {
        "group": group, "T": T, "members": [m[0] for m in GROUPS[group]],
        "raw_files": {m[0]: os.path.basename(m[1]) for m in GROUPS[group]},
        "cellranger_called_cells": n_called, "funnel": funnel, "checks": checks,
        "gate": gate, "gate_pass": gate_pass, "decomposition": dec,
        "F_cells_sharing_cBC_across_captures": merged_cells,
        "n_tapes": len(tapes),
        "runtime_s": round(time.time() - t0, 1),
        "maxrss_GB": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
        "pandas": pd.__version__,
    }
    os.makedirs(RES, exist_ok=True)
    path = os.path.join(RES, f"funnel_{group}.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"[done] {path}  gate_pass={gate_pass}  {out['runtime_s']} s  maxrss {out['maxrss_GB']} GB")


if __name__ == "__main__":
    main(sys.argv[1])
