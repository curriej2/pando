"""Q0 Step 1K, part K1, per group: is a second molecule another tape's history on the wrong barcode (PCR chimera)?
Proposal approved 2026-11-06 (notes/q0_draft.md "PROPOSAL (2026-11-05): Step 1K").

Entries and flags exactly as Steps 1D/1C' (src/13_lineage_attrib.py build(), logic copied so the full row table is
kept).  Entry e = (cell c, tape A); T = top (Step5 winner, clean); S = A_e, the highest-UMI clean edit-distinct
alternative.  Classes:
  tierA     : flagged entries inside a Tier A (clone, tape) pair of Step 1C' (mice only; results/clade2_pairs_*.tsv.gz)
  flagged   : other flagged entries
  minor     : unflagged entries; S = their highest-UMI clean non-top row (any n_UMI >= 2 row Park kept)
S tested iff depth(S) >= 3 (chance identity ~ q^3 ~ 5e-6 per tape pair).  key = Site1..6 + monomer_num.
M_cell(S) = 1 iff key(S) equals the key of ANY clean row of the same cell on a tape B != A.
M_mate / M_cap = the same against one random clone-mate (same ClonalBC, any capture of the group) / one random cell
of the same capture.  Baseline = the same indicators for T over the same entries, when depth(T) >= 3.
Excess = P(M_cell | S) - P(M_cell | T), percentage points.  Top-partner share = share of matched S whose partner
tape B is the class's most common partner (pooled), and its median over Tier A pairs.
DISCLOSED ADDITION (not in the proposal, added before the run): the "tops only" variant -- matches only against the
TOP rows of other tapes.  Reason: under the primary definition the baseline T can match a reverse chimera (A's own
molecule written on B's barcode as a minor row), so the primary excess is conservative.  The reading rule is applied
to the primary.  Also descriptive: the same at depth(S) == 2.
Writes results/k1_<group>.json (aggregates only).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 48G \
      analyses/2026-11_q0-rate/src/19_chimera_k1.py Mouse3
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
_spec = importlib.util.spec_from_file_location("m13", os.path.join(HERE, "13_lineage_attrib.py"))
L13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L13)
M, F, SITES = L13.M, L13.F, L13.SITES
SEED = 6112026 + 19
ACOLS = [s + "_A" for s in SITES]


def build_all(group):
    """L13.build, verbatim in logic, also returning the full clean row table and the minor alternatives."""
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
    # minor alternative for every entry: highest-UMI clean non-top row (any structure)
    mn = alt.loc[alt.groupby(key)["n_UMI"].idxmax()][key + SITES + ["m"]]
    mn = mn.rename(columns={"m": "m_N", **{s: s + "_N" for s in SITES}})
    ev = ev.merge(mn, on=key, how="left").reset_index(drop=True)
    rows = df[df["clean"]][["CellID", "TargetBC", "top", "m"] + SITES].copy()
    return ev, rows


def keystr(frame, cols, mcol):
    return frame[cols].fillna("").agg("|".join, axis=1) + "|" + frame[mcol].fillna(-1).astype(int).astype(str)


def depth_cols(frame, cols):
    L = np.column_stack([frame[c].fillna("").str.len().to_numpy() for c in cols]) > 0
    return np.where(L.all(axis=1), 6, np.argmin(L, axis=1))


def draw_partner(cells, groups, rng):
    """For each query (cell, group label), one random OTHER cell with the same label; '' if none."""
    g = pd.DataFrame({"c": cells, "g": groups})
    pool = g.drop_duplicates().groupby("g")["c"].apply(np.array).to_dict()
    out = np.empty(len(cells), dtype=object)
    for i, (c, gl) in enumerate(zip(cells, groups)):
        arr = pool.get(gl)
        if arr is None or len(arr) < 2 or gl == "__none__":
            out[i] = ""; continue
        while True:
            x = arr[rng.integers(len(arr))]
            if x != c:
                break
        out[i] = x
    return out


def match(q, R, cell_col):
    """q: qid, CellID-like column, TargetBC, key.  R: CellID, TargetBC, key.  Returns (hit bool per qid, partner)."""
    mm = q[["qid", cell_col, "TargetBC", "key"]].rename(columns={cell_col: "CellID"}).merge(
        R[["CellID", "key", "TargetBC"]].rename(columns={"TargetBC": "TB"}), on=["CellID", "key"])
    mm = mm[mm["TB"] != mm["TargetBC"]]
    hit = np.zeros(len(q), dtype=bool)
    hit[mm["qid"].unique()] = True
    partner = mm.drop_duplicates("qid").set_index("qid")["TB"]
    return hit, partner


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    ev, rows = build_all(group)
    print(f"[build] {group}: {len(ev):,} entries, {int(ev['flag'].sum()):,} flagged, {len(rows):,} clean rows, "
          f"{time.time() - t0:.0f}s", flush=True)
    # classes
    ev["cls"] = np.where(ev["flag"], "flagged", "minor")
    pth = os.path.join(RES, f"clade2_pairs_{group}.tsv.gz")
    if os.path.exists(pth):
        pr = pd.read_csv(pth, sep="\t")
        ta = set(zip(pr.loc[pr["tierA"], "clone"], pr.loc[pr["tierA"], "tape"]))
        isA = np.array([(c, z) in ta for c, z in zip(ev["clone"], ev["TargetBC"])]) & ev["flag"].to_numpy()
        ev.loc[isA, "cls"] = "tierA"
    # S columns per class
    S = pd.DataFrame({s: np.where(ev["cls"] == "minor", ev[s + "_N"], ev[s + "_A"]) for s in SITES})
    S["m"] = np.where(ev["cls"] == "minor", ev["m_N"], ev["m_A"])
    hasS = S[SITES[0]].notna().to_numpy()
    S = S.fillna({s: "" for s in SITES})
    ev["keyS"] = keystr(S, SITES, "m"); ev["dS"] = depth_cols(S, SITES); ev["hasS"] = hasS
    ev["keyT"] = keystr(ev, SITES, "m"); ev["dT"] = ev["d"]
    rows["key"] = keystr(rows, SITES, "m"); rows["d"] = depth_cols(rows, SITES)
    R2 = rows[rows["d"] >= 2]; R2top = R2[R2["top"]]
    # partners (one draw per entry, shared by S and T so the baseline sees the same cells)
    ev["mate"] = draw_partner(ev["CellID"].to_numpy(), ev["clone"].to_numpy(), rng)
    ev["capc"] = draw_partner(ev["CellID"].to_numpy(), ev["Sample"].to_numpy(), rng)
    print(f"[partners] {time.time() - t0:.0f}s", flush=True)

    out = {"group": group, "seed": SEED, "classes": {}}
    for dmin, dlab in ((3, "d>=3"), (2, "d==2")):
        for which in ("S", "T"):
            dcol, kcol = ("dS", "keyS") if which == "S" else ("dT", "keyT")
            ok = (ev[dcol] >= 3) if dmin == 3 else (ev[dcol] == 2)
            if which == "S":
                ok &= ev["hasS"]
            q = ev[ok][["CellID", "TargetBC", "mate", "capc", "cls", "clone"]].copy()
            q["key"] = ev.loc[ok, kcol].to_numpy()
            q["qid"] = np.arange(len(q))
            res = {}
            for lab, Rr in (("any", R2), ("tops", R2top)):
                h_cell, part = match(q, Rr, "CellID")
                h_mate, _ = match(q[q["mate"] != ""].assign(qid=np.arange((q["mate"] != "").sum())), Rr, "mate")
                h_cap, _ = match(q[q["capc"] != ""].assign(qid=np.arange((q["capc"] != "").sum())), Rr, "capc")
                hm = np.full(len(q), np.nan); hm[(q["mate"] != "").to_numpy()] = h_mate
                hc = np.full(len(q), np.nan); hc[(q["capc"] != "").to_numpy()] = h_cap
                res[lab] = (h_cell, hm, hc, part)
            for cls in ("tierA", "flagged", "minor"):
                sel = (q["cls"] == cls).to_numpy()
                d = out["classes"].setdefault(cls, {}).setdefault(dlab, {}).setdefault(which, {})
                d["n"] = int(sel.sum())
                for lab, (h_cell, hm, hc, part) in res.items():
                    e = {"M_cell_pct": float(100 * h_cell[sel].mean()) if sel.any() else None,
                         "M_mate_pct": float(100 * np.nanmean(hm[sel])) if np.isfinite(hm[sel]).any() else None,
                         "M_cap_pct": float(100 * np.nanmean(hc[sel])) if np.isfinite(hc[sel]).any() else None}
                    if which == "S" and sel.any() and h_cell[sel].any():
                        qi = np.flatnonzero(sel & h_cell)
                        pt = part.reindex(qi)
                        vc = pt.value_counts()
                        e["matched"] = int(len(qi))
                        e["top_partner_share_pct"] = float(100 * vc.iloc[0] / vc.sum())
                        e["distinct_partners"] = int(len(vc))
                        if cls == "tierA":
                            g = pd.DataFrame({"pair": q["clone"].to_numpy()[qi] + "|" + q["TargetBC"].to_numpy()[qi],
                                              "B": pt.to_numpy()})
                            per = g.groupby("pair")["B"].agg(lambda s: s.value_counts().iloc[0] / len(s))
                            e["tierA_pairs_with_match"] = int(len(per))
                            e["tierA_per_pair_top_partner_share_median_pct"] = float(100 * per.median())
                            # per pair: share of the pair's tested carriers whose S matched in-cell
                            allp = q["clone"].to_numpy()[sel] + "|" + q["TargetBC"].to_numpy()[sel]
                            fr = pd.Series(h_cell[sel]).groupby(allp).mean()
                            e["tierA_pairs_tested"] = int(len(fr))
                            e["tierA_pairs_majority_matched"] = int((fr >= 0.5).sum())
                    d[lab] = e
            print(f"[{dlab} {which}] {len(q):,} queries, {time.time() - t0:.0f}s", flush=True)
    # excess (primary = 'any'; disclosed variant = 'tops')
    for cls, dd in out["classes"].items():
        for dlab, w in dd.items():
            for lab in ("any", "tops"):
                s, t = w.get("S", {}).get(lab, {}), w.get("T", {}).get(lab, {})
                if s.get("M_cell_pct") is not None and t.get("M_cell_pct") is not None:
                    w[f"excess_pts_{lab}"] = s["M_cell_pct"] - t["M_cell_pct"]
    out["entries"] = {c: int((ev["cls"] == c).sum()) for c in ("tierA", "flagged", "minor")}
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k1_{group}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
