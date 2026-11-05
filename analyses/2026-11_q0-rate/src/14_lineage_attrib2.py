"""Q0 Step 1D'', per group: Step 1D' with an analytic stranger threshold (re-proposal approved 2026-11-05;
notes/q0_draft.md, Step 1D' RESULT + re-proposal).  Flags, deep entries, match sets, kappa, classes, entry null and the
partner-clone test are exactly as in src/13_lineage_attrib.py (whose build() is imported); ONLY the threshold changes.

Stranger threshold.  p2 = mean over tapes of sum_x w_x^2, where w_x is the frequency of 2-insert prefix x among cells
with >= 2 inserts on that tape, each cell weighted 1/(its clone size) so every lineage counts once (cells without a
ClonalBC weigh 1).  Implementation choice made at build time and disclosed: an unweighted (cell-level) p2 is inflated
by big clones; it is reported alongside but not used.  A pair with n co-observed tapes and m shared 2-prefixes is
RELATED iff P(Binomial(n, p2) >= m) <= 1e-3.
Abandon (pre-set): in any arm, clone-mate sensitivity < 50%, or > 5% of random pairs have 0.05 <= kappa < 0.5.
Writes results/lineage2_<group>.json.  Jihye Park's directory is read READ-ONLY.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G \
      analyses/2026-11_q0-rate/src/14_lineage_attrib2.py Mouse3
"""
import collections
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("m13", os.path.join(HERE, "13_lineage_attrib.py"))
L13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L13)
M, F, SITES = L13.M, L13.F, L13.SITES
NPAIR, CAP, NPERM, MINT, SEED, ALPHA = 100_000, 50, 20, 10, 7112026, 1e-3
KBINS = np.linspace(0, 1, 41)


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    ev = L13.build(group)
    tapes = F.tapes_166()
    tix = {z: i for i, z in enumerate(tapes)}
    cell_codes, cells = pd.factorize(ev["CellID"])
    ev["ci"] = cell_codes
    ev["ti"] = ev["TargetBC"].map(tix).to_numpy()
    ncell = len(cells)
    cell_sample = ev.groupby("ci")["Sample"].first().reindex(range(ncell)).to_numpy()
    cell_clone = ev.groupby("ci")["clone"].first().reindex(range(ncell)).to_numpy()
    csize = pd.Series(cell_clone).value_counts()
    wcell = np.where(cell_clone == "__none__", 1.0, 1.0 / pd.Series(cell_clone).map(csize).to_numpy())

    P = np.full((ncell, len(tapes)), -1, dtype=np.int64)
    d2 = ev["d"].to_numpy() >= 2
    codes, _ = pd.factorize(ev["Site1"] + "|" + ev["Site2"])
    P[ev["ci"].to_numpy()[d2], ev["ti"].to_numpy()[d2]] = codes[d2]

    # p2: clone-weighted (used) and cell-weighted (reported)
    p2w, p2c = [], []
    for t in range(len(tapes)):
        col = P[:, t]; ok = col >= 0
        if ok.sum() < 20:
            continue
        s = pd.Series(wcell[ok]).groupby(col[ok]).sum(); f = s / s.sum(); p2w.append(float((f ** 2).sum()))
        c = pd.Series(col[ok]).value_counts(normalize=True); p2c.append(float((c ** 2).sum()))
    p2 = float(np.mean(p2w)); p2_cell = float(np.mean(p2c))
    nmax = len(tapes)
    mstar = np.full(nmax + 1, nmax + 1)
    for n in range(MINT, nmax + 1):
        sf = binom.sf(np.arange(n + 1) - 1, n, p2)            # P(X >= m)
        ok = np.flatnonzero(sf <= ALPHA)
        mstar[n] = ok[0] if len(ok) else n + 1
    print(f"[p2] {group}: clone-weighted {p2:.5f} (cell-weighted {p2_cell:.5f}); kappa threshold at n=50/100/150: "
          f"{mstar[50] / 50:.3f}/{mstar[100] / 100:.3f}/{mstar[min(150, nmax)] / min(150, nmax):.3f}", flush=True)

    def kappa(i, j, zx):
        kap = np.full(len(i), np.nan); nn = np.zeros(len(i), int); mm = np.zeros(len(i), int)
        for s in range(0, len(i), 50_000):
            a, b = P[i[s:s + 50_000]], P[j[s:s + 50_000]]
            valid = (a >= 0) & (b >= 0)
            z = zx[s:s + 50_000]; has = z >= 0
            valid[np.flatnonzero(has), z[has]] = False
            n = valid.sum(axis=1); mt = ((a == b) & valid).sum(axis=1)
            kap[s:s + 50_000] = np.where(n >= MINT, mt / np.maximum(n, 1), np.nan)
            nn[s:s + 50_000] = n; mm[s:s + 50_000] = mt
        rel = np.isfinite(kap) & (mm >= mstar[np.minimum(nn, nmax)])
        return kap, nn, rel

    cal = {}
    abandon = []
    for samp in pd.unique(cell_sample):
        idx = np.flatnonzero(cell_sample == samp)
        i = rng.choice(idx, NPAIR); j = rng.choice(idx, NPAIR); ok = i != j
        kr, nr, relr = kappa(i[ok], j[ok], rng.integers(0, len(tapes), ok.sum()))
        fin = np.isfinite(kr)
        gap = float(np.mean((kr[fin] >= 0.05) & (kr[fin] < 0.5)))
        sim = binom.rvs(nr[fin], p2, random_state=rng) / nr[fin]
        cdf = pd.DataFrame({"c": idx, "k": cell_clone[idx]}); cdf = cdf[cdf["k"] != "__none__"]
        grp = cdf.groupby("k")["c"].apply(np.array); grp = grp[grp.apply(len) >= 2]
        sens, km_hist = None, []
        if len(grp):
            sizes = grp.apply(len).to_numpy()
            flat = np.concatenate(grp.to_numpy()); off = np.concatenate([[0], np.cumsum(sizes)[:-1]])
            pr = sizes.astype(float) * (sizes - 1); pick = rng.choice(len(grp), NPAIR, p=pr / pr.sum())
            sz = sizes[pick]
            i1 = (rng.random(NPAIR) * sz).astype(np.int64); i2 = (rng.random(NPAIR) * (sz - 1)).astype(np.int64)
            i2 += (i2 >= i1)
            km, _, relm = kappa(flat[off[pick] + i1], flat[off[pick] + i2], rng.integers(0, len(tapes), NPAIR))
            sens = float(relm[np.isfinite(km)].mean())
            km_hist = np.histogram(km[np.isfinite(km)], KBINS)[0].tolist()
        cal[samp] = {"cells": int(len(idx)), "random_pairs_defined": float(fin.mean()),
                     "random_pairs_related": float(relr[fin].mean()), "gap_share": gap,
                     "clone_mate_sensitivity": sens,
                     "hist_random": np.histogram(kr[fin], KBINS)[0].tolist(),
                     "hist_stranger_binomial": np.histogram(sim, KBINS)[0].tolist(), "hist_clonemate": km_hist}
        if (sens is not None and sens < 0.5) or gap > 0.05:
            abandon.append(samp)
        print(f"[cal] {samp}: sens={sens} gap={gap:.4f} random-related={cal[samp]['random_pairs_related']:.3f}",
              flush=True)

    # classes
    tkey = (ev["Sample"] + "|" + ev["TargetBC"] + "|" + ev[SITES].agg("|".join, axis=1) + "|" +
            ev["m"].astype(str)).to_numpy()
    members = collections.defaultdict(list)
    for k, c in zip(tkey, ev["ci"].to_numpy()):
        members[k].append(c)
    fl = ev[ev["flag"]].copy()
    Acols = [s + "_A" for s in SITES]
    LA = np.column_stack([fl[s].str.len().to_numpy() for s in Acols]) > 0
    fl["dA"] = np.where(LA.all(axis=1), 6, np.argmin(LA, axis=1))
    deep = fl[fl["dA"] >= 3].copy().reset_index(drop=True)
    akey = (deep["Sample"] + "|" + deep["TargetBC"] + "|" + deep[Acols].agg("|".join, axis=1) + "|" +
            deep["m_A"].astype(int).astype(str)).to_numpy()
    pools = {s_: np.flatnonzero(cell_sample == s_) for s_ in pd.unique(cell_sample)}

    def draw(arr, n):
        if len(arr) <= n:
            return arr
        return arr[np.unique(rng.integers(0, len(arr), 3 * n))[:n]]
    cls, nullrel, diffclone, absz, kmatch, clone_sets = [], [], [], [], [], []
    for k, c, z, samp in zip(akey, deep["ci"].to_numpy(), deep["ti"].to_numpy(), deep["Sample"].to_numpy()):
        mem = np.array(members.get(k, []), dtype=np.int64); mem = mem[mem != c]
        absz.append(len(mem))
        cs = set(cell_clone[mem].tolist()) if len(mem) else set(); cs.discard("__none__")
        clone_sets.append(frozenset(cs))
        if len(mem) == 0:
            cls.append("private"); nullrel.append(0.0); diffclone.append(False); continue
        sm = draw(mem, CAP)
        kk, _, rel = kappa(np.full(len(sm), c), sm, np.full(len(sm), z))
        kmatch.extend(kk[np.isfinite(kk)].tolist())
        if rel.any():
            cls.append("related")
            diffclone.append(bool(np.any(cell_clone[sm[rel]] != cell_clone[c])) or cell_clone[c] == "__none__")
        else:
            cls.append("unrelated"); diffclone.append(False)
        rnd = draw(pools[samp], len(sm) + 1); rnd = rnd[rnd != c][: len(sm)]
        _, _, rn = kappa(np.full(len(rnd), c), rnd, np.full(len(rnd), z))
        nullrel.append(float(rn.any()))
    cls = np.array(cls); rel_mask = cls == "related"
    share = {k: float(np.mean(cls == k)) for k in ("related", "unrelated", "private")}
    null_rel = float(np.mean(nullrel))
    lin = {"flagged": int(len(fl)), "deep_flagged": int(len(deep)), "classes": share, "null_related": null_rel,
           "lineage_excess_pts": 100 * (share["related"] - null_rel),
           "related_with_different_clonalbc": float(np.mean(np.array(diffclone)[rel_mask])) if rel_mask.any() else None,
           "median_abundance_unrelated": float(np.median(np.array(absz)[cls == "unrelated"]))
           if (cls == "unrelated").any() else None,
           "median_abundance_related": float(np.median(np.array(absz)[rel_mask])) if rel_mask.any() else None,
           "hist_matched_kappa": np.histogram(np.array(kmatch), KBINS)[0].tolist()}

    # partner-clone test (unchanged from 13)
    multi = json.load(open(os.path.join(RES, f"multi_{group}.json")))
    q99 = multi["testD"]["null_q99"]
    g = ev.groupby("ci")["flag"].mean(); ndeep = deep.groupby("ci").size()
    high = set(g.index[g > q99]) & set(ndeep.index[ndeep >= 5])
    sets = np.array(clone_sets, dtype=object)
    strata = pd.factorize(deep["Sample"] + "|" + deep["TargetBC"])[0]
    hi_mask = deep["ci"].isin(high).to_numpy(); hi_ci = deep["ci"].to_numpy()[hi_mask]

    def omega(set_arr):
        num = collections.defaultdict(collections.Counter)
        for c, s in zip(hi_ci, set_arr):
            for kk_ in s:
                num[c][kk_] += 1
        den = pd.Series(hi_ci).value_counts(); om, own = {}, {}
        for c in den.index:
            if num[c]:
                kk_, n = num[c].most_common(1)[0]; om[c] = n / den[c]; own[c] = (kk_ == cell_clone[c])
            else:
                om[c] = 0.0; own[c] = False
        return om, own
    partner = {"high_g_cells": 0}
    if hi_mask.any():
        om_obs, own = omega(sets[hi_mask])
        base = np.arange(len(deep)); nv = []
        for _ in range(NPERM):
            nv.extend(omega(sets[M.within_shuffle(base, strata, rng)][hi_mask])[0].values())
        nv = np.array(nv); thr = float(np.quantile(nv, 0.99)); ov = np.array(list(om_obs.values()))
        partner = {"high_g_cells": len(om_obs), "null_q99": thr, "obs_share_above": float(np.mean(ov > thr)),
                   "null_share_above": float(np.mean(nv > thr)),
                   "excess_pts": 100 * (float(np.mean(ov > thr)) - float(np.mean(nv > thr))),
                   "top_partner_is_own_clone": float(np.mean(list(own.values()))),
                   "hist_obs": np.histogram(ov, KBINS)[0].tolist(),
                   "hist_null_per_perm": (np.histogram(nv, KBINS)[0] / NPERM).tolist()}
    summ = {"group": group, "p2_clone_weighted": p2, "p2_cell_weighted": p2_cell,
            "kappa_threshold_at_n": {str(n): float(mstar[n] / n) for n in (20, 50, 100, 150) if n <= nmax},
            "abandon_captures": abandon, "calibration": cal, "lineage": lin, "partner": partner,
            "seconds": time.time() - t0}
    json.dump(summ, open(os.path.join(RES, f"lineage2_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("calibration", "lineage", "partner")}, indent=1))
    print(json.dumps({"lineage": {k: v for k, v in lin.items() if not k.startswith("hist")},
                      "partner": {k: v for k, v in partner.items() if not k.startswith("hist")}}, indent=1),
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
