"""Q0 Step 1K, part K2, per CAPTURE: UMI ownership of every parsed structure.
Proposal approved 2026-11-06 (notes/q0_draft.md "PROPOSAL (2026-11-05): Step 1K").

Streams the unmapped TAPE reads of one capture's Cell Ranger BAM (samtools view '*', fx:Z:TAPE_TargetBC; READ-ONLY),
keeps reads whose CB is a row of our EditTable, re-parses them with Park's Step1a.process_chunk (imported unmodified,
as in src/08_read_atlas.py; pysam/tqdm stubbed) in a process pool, and merges exactly as Step1a does
(structure key = (TargetBC, sites, monomer_num); umi_counter = reads per UMI).
Ownership, within (cell, TargetBC): a UMI is OWNED by the structure holding strictly the most of its reads (ties: no
owner).  For structure s: U_s = UMIs with >= 1 read on s; O_s = owned UMIs; omega_s = |O_s| / |U_s|;
r_s = median reads per owned UMI.  Structures with n_UMI >= 2 (Park's filter) on the 166 tapes are written.
Writes results/k2_struct_<capture>.tsv.gz (GITIGNORED: cell + tape barcodes) and results/k2_run_<capture>.json
(aggregates: reads, runtime, reproduction of Park's n_UMI against the raw table).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --cpus 8 --mem 48G --time 10:00:00 \
      analyses/2026-11_q0-rate/src/20_umi_k2.py Mouse3_LV
"""
import collections
import importlib.util
import json
import multiprocessing as mp
import os
import subprocess
import sys
import time
import types

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FUNNEL = os.path.join(HERE, "..", "..", "2026-11_pipeline-trace", "src", "04_funnel.py")
STEP1A = "/data1/choij10/justin/tools/lung-xenograft-lineage/Step1a_tape_from_BAM_pipeline.py"
SAMTOOLS = "/admin/software/samtools/samtools-1.20/bin/samtools"
CHUNK = 100_000


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod                     # so pool workers can unpickle process_chunk by reference
    spec.loader.exec_module(mod)
    return mod


sys.modules.setdefault("pysam", types.ModuleType("pysam"))
try:
    import tqdm  # noqa: F401
except ImportError:
    _m = types.ModuleType("tqdm"); _m.tqdm = lambda x, **k: x; sys.modules["tqdm"] = _m
F = load(FUNNEL, "funnel")
S1A = load(STEP1A, "step1a")


def main(capture):
    t0 = time.time()
    hit = [(g, lab, p, c) for g, mem in F.GROUPS.items() for lab, p, c in mem if lab == capture]
    assert len(hit) == 1, capture
    group, label, rawpath, cpath = hit[0]
    bam = cpath.replace("filtered_feature_bc_matrix/barcodes.tsv.gz", "possorted_genome_bam.bam")
    tset = set(F.tapes_166())
    et = pd.read_csv(os.path.join(F.OURS, f"{group}_EditTable_filtered.csv"), dtype=str,
                     keep_default_na=False, index_col=0, usecols=[0])
    suf = "_" + label
    cbs = {c[: -len(suf)] for c in et.index if c.endswith(suf)}        # 'ACGT...-1'
    print(f"[start] {capture} ({group}): {len(cbs):,} cells, bam {bam}", flush=True)

    proc = subprocess.Popen([SAMTOOLS, "view", "-@", "2", bam, "*"], stdout=subprocess.PIPE, text=True,
                            bufsize=1 << 20)
    merged = {}
    nread = nkept = 0

    def absorb(part):
        for cell, d in part.items():
            md = merged.setdefault(cell, {})
            for k, info in d.items():
                if k[0] not in tset:
                    continue
                if k in md:
                    md[k]["umi_counter"].update(info["umi_counter"])
                else:
                    md[k] = {"umi_counter": info["umi_counter"], "note": info["note"]}

    with mp.Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
        pending, chunk = [], []
        for line in proc.stdout:
            nread += 1
            if "fx:Z:TAPE_TargetBC" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            tags = {t[:2]: t[5:] for t in f[11:]}
            cb = tags.get("CB")
            if cb not in cbs:
                continue
            chunk.append({"seq": f[9], "cell": cb, "umi": tags.get("UB"), "feature": tags.get("fx")})
            nkept += 1
            if len(chunk) >= CHUNK:
                pending.append(pool.apply_async(S1A.process_chunk, (chunk,))); chunk = []
                while len(pending) > 2 * (os.cpu_count() or 2):
                    absorb(pending.pop(0).get())
        if chunk:
            pending.append(pool.apply_async(S1A.process_chunk, (chunk,)))
        for p in pending:
            absorb(p.get())
    proc.wait()
    print(f"[parsed] {nread:,} reads streamed, {nkept:,} kept, {len(merged):,} cells, {time.time() - t0:.0f}s",
          flush=True)

    # ownership within (cell, TargetBC)
    out = []
    for cell, d in merged.items():
        by_t = collections.defaultdict(list)
        for k, info in d.items():
            by_t[k[0]].append((k, info["umi_counter"], info["note"]))
        for tbc, structs in by_t.items():
            best = {}
            if len(structs) > 1:
                allu = collections.defaultdict(list)
                for i, (_, uc, _) in enumerate(structs):
                    for u, r in uc.items():
                        allu[u].append((r, i))
                for u, lst in allu.items():
                    if len(lst) == 1:
                        best[u] = lst[0][1]
                    else:
                        lst.sort(reverse=True)
                        best[u] = lst[0][1] if lst[0][0] > lst[1][0] else -1
            for i, (k, uc, note) in enumerate(structs):
                nU = len(uc)
                if nU < 2:
                    continue
                if len(structs) == 1:
                    own = list(uc.values())
                else:
                    own = [r for u, r in uc.items() if best[u] == i]
                out.append((cell.split("-")[0] + "-1" + suf, tbc, "|".join(k[1]) + "|" + str(k[2]), nU,
                            int(sum(uc.values())), len(own), float(np.median(own)) if own else np.nan,
                            float(np.median(list(uc.values()))), note))
    T = pd.DataFrame(out, columns=["CellID", "TargetBC", "key", "n_UMI", "n_reads", "owned", "r_owned",
                                   "r_all", "note"])
    T["omega"] = T["owned"] / T["n_UMI"]
    T.to_csv(os.path.join(RES, f"k2_struct_{capture}.tsv.gz"), sep="\t", index=False)

    # reproduction check against Park's raw table (same cells, 166 tapes)
    raw, _ = F.load_member(label, rawpath, cpath)
    raw = raw[raw["called"] & raw["TargetBC"].isin(tset) & raw["CellID"].isin(set(et.index))].copy()
    raw["key"] = raw[F.SITES].agg("|".join, axis=1) + "|" + raw["monomer_num"].astype(str)
    j = raw.merge(T[["CellID", "TargetBC", "key", "n_UMI"]], on=["CellID", "TargetBC", "key"], how="outer",
                  suffixes=("_park", "_ours"), indicator=True)
    both = j[j["_merge"] == "both"]
    run = {"capture": capture, "group": group, "reads_streamed": nread, "reads_kept": nkept,
           "structures_written": int(len(T)), "raw_rows": int(len(raw)),
           "rows_in_both": int(len(both)), "rows_park_only": int((j["_merge"] == "left_only").sum()),
           "rows_ours_only": int((j["_merge"] == "right_only").sum()),
           "n_UMI_equal_share": float((both["n_UMI_park"] == both["n_UMI_ours"]).mean()) if len(both) else None,
           "omega_median_all": float(T["omega"].median()), "runtime_s": time.time() - t0}
    json.dump(run, open(os.path.join(RES, f"k2_run_{capture}.json"), "w"), indent=1)
    print(json.dumps(run, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
