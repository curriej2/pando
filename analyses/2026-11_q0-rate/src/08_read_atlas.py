"""Q0 read-level teaching material, stage 1: pick example entries and pull their reads (approved 2026-11-04).

For one group:
  * classify every winner entry (Step5 winner, CellID key, our EditTable cells, 166 tapes) into the Step 1M
    states  U d=0 | O m=6,d<6 | F m=6=d | C m=d<6 | P d<m<6 | X m>=7, plus edge classes:
    RT (note MONOMER_END), JUNK (a non-empty site of length != 7), NA (unparsed, all sites "NA");
  * picks (seeded, random -- NOT top-UMI):
      focal tapes FOCAL: up to 3 entries per state with n_UMI >= 10 (falls back to >= 3, recorded);
      atlas:            up to 25 entries per state across all tapes with n_UMI >= 5;
      edge cases:       up to 3 entries each of RT, JUNK, NA, and U with m < 6, n_UMI >= 5;
  * pull every TAPE read of the picked (cell, tape) pairs from each member's BAM through the unmapped
    region ('*'; all TAPE reads are unmapped -- checked on the Mouse3 LV BAM, 13,813,382 of 13,813,382);
  * re-parse those reads with Park's own Step1a.process_chunk (imported unmodified; pysam/tqdm stubbed)
    and record, per pick, every parsed structure with its UMI count plus the most common raw read of each.
Writes results/read_atlas/picks_<group>.tsv and extract_<group>.json (gitignored: real reads + barcodes).
Jihye Park's directory is read READ-ONLY.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 16G \
      analyses/2026-11_q0-rate/src/08_read_atlas.py Mouse3
"""
import collections
import importlib.util
import json
import os
import subprocess
import sys
import types

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "read_atlas")
FUNNEL = os.path.join(HERE, "..", "..", "2026-11_pipeline-trace", "src", "04_funnel.py")
STEP1A = "/data1/choij10/justin/tools/lung-xenograft-lineage/Step1a_tape_from_BAM_pipeline.py"
SAMTOOLS = "/admin/software/samtools/samtools-1.20/bin/samtools"
FOCAL = ["GTTGCGTGTT", "TTTGGTTCAC"]          # typical tape; outlier (short share rises 0.42 -> 0.65 by day 24)
SEED = 4112026


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_step1a():
    sys.modules.setdefault("pysam", types.ModuleType("pysam"))
    try:
        import tqdm  # noqa: F401
    except ImportError:
        m = types.ModuleType("tqdm")
        m.tqdm = lambda x, **k: x
        sys.modules["tqdm"] = m
    return load(STEP1A, "step1a")


F = load(FUNNEL, "funnel")
S1A = load_step1a()


def classify(w):
    S = w[F.SITES].to_numpy()
    na = (S == "NA").all(axis=1)
    m = w["monomer_num"].astype(int).to_numpy()
    L = np.column_stack([w[s].str.len().to_numpy() for s in F.SITES]).astype(int)
    ne = (L > 0) & ~na[:, None]
    junk = (ne & (L != 7)).any(axis=1)
    rt = w["note"].str.contains("MONOMER_END").to_numpy()
    d = np.where(ne.all(axis=1), 6, np.argmin(ne, axis=1))
    st = np.full(len(w), "?", dtype=object)
    clean = ~na & ~rt & ~junk
    st[clean & (d == 0)] = "U"
    st[clean & (m == 6) & (d >= 1) & (d < 6)] = "O"
    st[clean & (m == 6) & (d == 6)] = "F"
    st[clean & (m == d) & (d >= 1) & (d < 6)] = "C"
    st[clean & (d >= 1) & (d < m) & (m < 6)] = "P"
    st[clean & (m >= 7) & (d >= 1)] = "X"
    st[rt & ~na] = "RT"
    st[junk & ~rt & ~na] = "JUNK"
    st[na] = "NA"
    return st, m, d


def sample(df, n, rng, umin, fallback=None):
    sub = df[df["n_UMI"] >= umin]
    used = umin
    if len(sub) == 0 and fallback is not None:
        sub, used = df[df["n_UMI"] >= fallback], fallback
    if len(sub) == 0:
        return sub, used
    idx = rng.choice(len(sub), size=min(n, len(sub)), replace=False)
    return sub.iloc[np.sort(idx)], used


def main(group):
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    tset = set(F.tapes_166())
    et = pd.read_csv(os.path.join(F.OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0, usecols=[0])
    Fset = set(et.index)
    parts, bams = [], {}
    for label, path, cpath in F.GROUPS[group]:
        d, _ = F.load_member(label, path, cpath)
        parts.append(d[d["called"] & d["TargetBC"].isin(tset) & d["CellID"].isin(Fset)])
        bams[label] = cpath.replace("filtered_feature_bc_matrix/barcodes.tsv.gz", "possorted_genome_bam.bam")
    df = pd.concat(parts, ignore_index=True)
    w = F.winners(df, "CellID").reset_index(drop=True)
    w["state"], w["m"], w["d"] = classify(w)

    picks = []
    for z in FOCAL:
        for s in ["U", "O", "F", "C", "P"]:
            sub, used = sample(w[(w.TargetBC == z) & (w.state == s)], 3, rng, 10, fallback=3)
            picks += [dict(r, purpose=f"focal:{z}", umin=used) for r in sub.to_dict("records")]
    for s in ["U", "O", "F", "C", "P"]:
        sub, used = sample(w[w.state == s], 25, rng, 5)
        picks += [dict(r, purpose="atlas", umin=used) for r in sub.to_dict("records")]
    edge = {"RT": w.state == "RT", "JUNK": w.state == "JUNK", "NA": w.state == "NA",
            "U_short": (w.state == "U") & (w.m < 6)}
    for name, k in edge.items():
        sub, used = sample(w[k], 3, rng, 5)
        picks += [dict(r, purpose=f"edge:{name}", umin=used) for r in sub.to_dict("records")]
    P = pd.DataFrame(picks)
    keep = ["purpose", "state", "Sample", "CellID", "cBC", "TargetBC", "n_UMI", "n_reads", "m", "d", "note",
            "umin"] + F.SITES
    P = P[keep]
    P.to_csv(os.path.join(OUT, f"picks_{group}.tsv"), sep="\t", index=False)
    print(P.groupby(["purpose", "state"]).size().to_string(), flush=True)

    # ---- pull reads ----
    want = collections.defaultdict(set)                       # sample -> {(cBC, TargetBC)}
    for r in P.itertuples():
        want[r.Sample].add((r.cBC, r.TargetBC))
    reads = collections.defaultdict(list)                     # (sample, cBC, tbc) -> [(seq, umi)]
    for label, pairs in want.items():
        cells = {c for c, _ in pairs}
        proc = subprocess.Popen([SAMTOOLS, "view", bams[label], "*"], stdout=subprocess.PIPE, text=True,
                                bufsize=1 << 20)
        n = 0
        for line in proc.stdout:
            if "fx:Z:TAPE_TargetBC" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            tags = {t[:2]: t[5:] for t in f[11:]}
            cb = tags.get("CB")
            if cb not in cells:
                continue
            seq = f[9].upper()
            try:
                cas = seq.split(S1A.TARGET_FEND)[1].split(S1A.TARGET_REND)[0]
            except IndexError:
                continue
            tbc = cas.split(S1A.B4_TARGETBC)[1] if S1A.B4_TARGETBC in cas else ""
            if (cb, tbc) in pairs:
                reads[(label, cb, tbc)].append((f[9], tags.get("UB")))
                n += 1
        proc.wait()
        print(f"[bam] {label}: {n:,} reads kept for {len(pairs)} picks", flush=True)

    # ---- Park's own parse of those reads ----
    out = []
    for r in P.itertuples():
        rr = reads.get((r.Sample, r.cBC, r.TargetBC), [])
        chunk = [{"seq": s, "cell": r.cBC, "umi": u} for s, u in rr]
        parsed = S1A.process_chunk(chunk).get(r.cBC, {}) if chunk else {}
        rep = collections.defaultdict(collections.Counter)
        for s, u in rr:                                        # most common raw read per structure
            one = S1A.process_chunk([{"seq": s, "cell": r.cBC, "umi": u}]).get(r.cBC, {})
            for key in one:
                rep[key][s.upper()] += 1
        structs = sorted(((len(v["umi_counter"]), k, v["note"]) for k, v in parsed.items()), reverse=True)
        winner_key = (r.TargetBC, tuple(getattr(r, s) for s in F.SITES), int(r.m))
        out.append({
            "purpose": r.purpose, "state": r.state, "sample": r.Sample, "cBC": r.cBC, "TargetBC": r.TargetBC,
            "n_UMI_table": int(r.n_UMI), "m": int(r.m), "d": int(r.d), "sites": [getattr(r, s) for s in F.SITES],
            "note": r.note, "umin": int(r.umin), "n_reads_pulled": len(rr),
            "winner_reproduced": any(k == winner_key for _, k, _ in structs),
            "structures": [{"n_UMI": n, "TargetBC": k[0], "sites": list(k[1]), "monomer_num": k[2], "note": nt,
                            "read": rep[k].most_common(1)[0][0] if rep[k] else None}
                           for n, k, nt in structs[:6]],
        })
    json.dump(out, open(os.path.join(OUT, f"extract_{group}.json"), "w"), indent=1)
    ok = sum(o["winner_reproduced"] for o in out)
    print(f"[check] winner row reproduced by Park's parser on the pulled reads: {ok}/{len(out)}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
