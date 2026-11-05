"""Q0 Step 1N, per group: array length per tape, and tapes that stop accepting edits.
Proposal approved 2026-11-04 (notes/q0_draft.md "PROPOSAL (2026-11-04): Step 1N").

Unit = an ENTRY (cell c, tape z): the Step5 winner row (max n_UMI, CellID key) among Cell Ranger
called cells that are rows of our EditTable, restricted to the 166 tapes, read from Park's TAPE_raw
with keep_default_na=False (loader reused from analyses/2026-11_pipeline-trace/src/04_funnel.py).
Unparsed winners (all sites "NA", monomer_num = 1) are dropped.

Per entry:  m = monomer_num;  site lengths L_1..L_6;  a site is JUNK iff 0 < L != 7 (designed insert
= 7 nt);  READ-THROUGH (RT) iff Step1a's note contains MONOMER_END (array-end anchor not found; the
last site then carries constant tail sequence) -- RT entries are counted, and excluded from the junk
and array-length statistics;  depth d = leading non-empty sites;  l = index of the last non-empty site.
  junk-free (jf) = non-RT and no junk site  -> array-length counts (m) and depth histograms
  terminal junk  = non-RT, edited, prefix contiguous (d = l + 1), junk at site l
  interior junk  = non-RT, junk at a non-empty site before l   (per-site rate over non-empty sites < l)
  junk after a hole = non-RT, junk at l but d < l + 1 (an empty site before it): construct-type, kept apart
Writes results/array_pertape_<group>.tsv.gz (gitignored: TargetBCs) and results/array_<group>.json
(aggregates only).  Jihye Park's directory is read READ-ONLY.

  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G \
      analyses/2026-11_q0-rate/src/04_array_length.py Mouse3
"""
import gzip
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
INSERT_LEN = 7
MMAX = 12


def length_class(L):
    if L in (6, 8):
        return "pm1"
    if 13 <= L <= 23:
        return "broken_monomer"
    return "other"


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
        d = d[d["called"] & d["TargetBC"].isin(tset) & d["CellID"].isin(Fset)]
        parts.append(d)
        print(f"[load] {label}: {len(d):,} rows kept", flush=True)
    df = pd.concat(parts, ignore_index=True)
    del parts
    w = F.winners(df, "CellID")
    del df
    S = w[SITES].to_numpy()
    allna = (S == "NA").all(axis=1)
    n_P = int(allna.sum())
    w, S = w[~allna], S[~allna]
    n = len(w)
    m = w["monomer_num"].astype(int).to_numpy()
    rt = w["note"].str.contains("MONOMER_END").to_numpy()
    L = np.column_stack([w[s].str.len().to_numpy() for s in SITES]).astype(int)
    ne = L > 0
    junk = ne & (L != INSERT_LEN)
    edited = ne.any(axis=1)
    d = np.where(ne.all(axis=1), 6, np.argmin(ne, axis=1))          # leading non-empty sites
    last = np.where(edited, 5 - np.argmax(ne[:, ::-1], axis=1), -1)
    contiguous = edited & (d == last + 1)
    rows = np.arange(n)
    jl = edited & junk[rows, np.maximum(last, 0)]
    nonrt = ~rt
    jf = nonrt & ~junk.any(axis=1)
    term = nonrt & contiguous & jl
    after_hole = nonrt & edited & ~contiguous & jl
    before_last = (np.arange(6)[None, :] < last[:, None]) & ne
    int_sites = (before_last & nonrt[:, None]).sum(axis=1)
    int_junk = (before_last & junk & nonrt[:, None]).sum(axis=1)

    # junk length classes (terminal and interior), pooled
    cls = {"terminal": {}, "interior": {}}
    for i in np.flatnonzero(term):
        c = length_class(L[i, last[i]])
        cls["terminal"][c] = cls["terminal"].get(c, 0) + 1
    ii, jj = np.nonzero(before_last & junk & nonrt[:, None])
    for i, j in zip(ii, jj):
        c = length_class(L[i, j])
        cls["interior"][c] = cls["interior"].get(c, 0) + 1

    tz = w["TargetBC"].to_numpy()
    out_rows = []
    for z in tapes:
        k = tz == z
        r = {"tape": z, "entries": int(k.sum()), "rt": int((k & rt).sum()),
             "edited_all": int((k & edited).sum()),
             "edited_nonrt": int((k & edited & nonrt).sum()),
             "term_junk": int((k & term).sum()), "after_hole_junk": int((k & after_hole).sum()),
             "contig_edited_nonrt": int((k & edited & nonrt & contiguous).sum()),
             "int_sites": int(int_sites[k].sum()), "int_junk": int(int_junk[k].sum()),
             "jf": int((k & jf).sum()),
             "mean_depth_edited_nonrt": float(d[k & edited & nonrt].mean()) if (k & edited & nonrt).any()
             else float("nan")}
        mc = np.bincount(np.clip(m[k & jf], 0, MMAX), minlength=MMAX + 1)
        for v in range(1, MMAX + 1):
            r[f"m{v}"] = int(mc[v])
        dc = np.bincount(d[k & jf], minlength=7)
        for v in range(7):
            r[f"d{v}"] = int(dc[v])
        out_rows.append(r)
    pt = pd.DataFrame(out_rows)
    os.makedirs(RES, exist_ok=True)
    pt.to_csv(os.path.join(RES, f"array_pertape_{group}.tsv.gz"), sep="\t", index=False)

    summ = {
        "group": group, "entries_parsed": n, "entries_unparsed_dropped": n_P,
        "edited": int(edited.sum()), "edited_nonrt": int((edited & nonrt).sum()),
        "rt": int(rt.sum()), "jf": int(jf.sum()),
        "m_counts_jf": {str(v): int((m[jf] == v).sum()) for v in range(1, MMAX + 1)},
        "m_counts_all": {str(v): int((m == v).sum()) for v in range(1, MMAX + 1)},
        "term_junk": int(term.sum()), "contig_edited_nonrt": int((edited & nonrt & contiguous).sum()),
        "after_hole_junk": int(after_hole.sum()),
        "int_sites": int(int_sites.sum()), "int_junk": int(int_junk.sum()),
        "junk_length_classes": cls,
        "seconds": time.time() - t0,
    }
    json.dump(summ, open(os.path.join(RES, f"array_{group}.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
