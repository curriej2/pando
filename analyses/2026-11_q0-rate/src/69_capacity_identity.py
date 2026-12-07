"""Q0 Step 1B' (approved by Justin 2026-12-04; notes/q0_draft.md "PROPOSAL (2026-12-04): Step 1B'"): is array capacity a fixed
property of each TargetBC, and when was it set?

m = sites physically present on one molecule = min(monomer_num, 6)   [bulk]  /  min(r_m, 6)  [single cell].   d = filled sites.
GATE A (circularity): over tapes, regress the change in mean length on the change in mean depth, d17 -> d45 (bulk) and d10 -> d45
  (single cell).  beta = 0 <=> length independent of depth (capacity real); beta = 1 <=> m is just d.  STOP if beta >= 0.50 in bulk.
GATE B: bulk vs single-cell per-tape mean capacity over the shared tapes; proceed to P2 only if Pearson r >= 0.5.
P1 (bulk): R2_tape = share of Var(m) explained by tape identity, with its reliability ceiling (split-half, Spearman-Brown) and a
  label-shuffle null; reported with and without the tapes K6 most often edits.
P2 (single cell): nested variance shares of m over tape > clone|tape > cell|clone, with within-tape clone-label shuffle nulls.
P3: per-tape bimodality of m (two modes >= 2 apart) against the per-tape rate at which K6 removed entries (r_src == 'k6_missing'),
  the single-cell signature of a TargetBC carrying more than one physical array.
Writes results/capacity_identity.json, results/capacity_pertape.tsv.gz (GITIGNORED: TargetBC).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G --time 1:00:00 analyses/2026-11_q0-rate/src/69_capacity_identity.py
"""
import gzip
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BULK = os.path.join(ROOT, "data", "in_vitro_bulk")
RES = os.path.join(HERE, "..", "results")
NSITE = 6
WEEK_DAY = {1: 17, 2: 24, 3: 31, 4: 38, 5: 45}
GOOD_DAYS = [17, 38, 45]                       # days 24/31 are ~8 reads per tape
ARMS = ["Initial", "Subclone", "Mouse1", "Mouse2", "Mouse3"]
SC_DAY = {"Initial": 10, "Subclone": 24, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45}
MINREADS, NBOOT, NSPLIT, NSHUF, SEED = 30, 2000, 200, 20, 4122026 + 69
STOP_BETA, GATEB_R = 0.50, 0.50
rng = np.random.default_rng(SEED)


def shared_tapes():
    h = open(os.path.join(ROOT, "data", "cancer_metastasis", "Mouse3_EditTable_filtered.csv")).readline().strip().split(",")
    return sorted({c.split(".")[0] for c in h[1:]})


def bulk_hist(tapes):
    """per day -> DataFrame indexed by TargetBC: counts n1..n6 of m, n, mean_m, mean_d."""
    keep = set(tapes)
    out = {}
    for w, day in WEEK_DAY.items():
        t = pd.read_csv(os.path.join(BULK, "InVitroParallel_Week%d_TAPE_counts.csv" % w), dtype=str, keep_default_na=False)
        t["n_reads"] = t["n_reads"].astype(int)
        m = np.minimum(t["monomer_num"].astype(int).to_numpy(), NSITE)
        sites = np.array([t["Site%d" % (i + 1)].to_numpy(dtype=object) for i in range(NSITE)])
        parsed = sites[0] != "NA"
        exists = np.arange(NSITE)[:, None] < np.where(parsed, m, 0)[None, :]
        d = (exists & (sites != "") & (sites != "NA")).sum(axis=0)
        ok = parsed & (m >= 1) & t["TargetBC"].isin(keep).to_numpy()
        tb = t["TargetBC"].to_numpy()[ok]; w_ = t["n_reads"].to_numpy()[ok]; mm = m[ok]; dd = d[ok]
        idx = pd.Index(sorted(set(tb)), name="TargetBC")
        pos = {z: i for i, z in enumerate(idx)}
        H = np.zeros((len(idx), NSITE + 1))
        np.add.at(H, (np.array([pos[z] for z in tb]), mm), w_)
        S = np.zeros(len(idx)); np.add.at(S, np.array([pos[z] for z in tb]), w_ * dd)
        df = pd.DataFrame(H[:, 1:], index=idx, columns=["n%d" % j for j in range(1, NSITE + 1)])
        df["n"] = df.sum(axis=1)
        df["mean_m"] = (df[["n%d" % j for j in range(1, NSITE + 1)]].to_numpy() * np.arange(1, NSITE + 1)).sum(axis=1) / df["n"]
        df["mean_d"] = S / df["n"]
        out[day] = df
    return out


def load_sc(arm, tapes):
    f = os.path.join(RES, "refined_%s.tsv.gz" % arm)
    t = pd.read_csv(f, sep="\t", usecols=["TargetBC", "clone", "r_src", "r_state", "r_d", "r_m", "r_cen"],
                    dtype={"TargetBC": "category", "clone": "category", "r_src": "category",
                           "r_state": "category", "r_cen": "category"}, keep_default_na=False)
    t = t[t["TargetBC"].isin(tapes)]
    miss = t.groupby("TargetBC", observed=True)["r_src"].apply(lambda s: float((s == "k6_missing").mean()))
    ok = (t["r_cen"] == "") & t["r_state"].isin(["U", "O", "F", "C", "P", "X"])
    t = t[ok].copy()
    t["m"] = np.minimum(pd.to_numeric(t["r_m"], errors="coerce").fillna(0).astype(int), NSITE).astype(np.int8)
    t["d"] = pd.to_numeric(t["r_d"], errors="coerce").fillna(0).astype(np.int8)
    t = t[t["m"] >= 1]
    return t[["TargetBC", "clone", "m", "d"]], miss


def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    A = np.vstack([np.ones_like(x), x]).T
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(b[1]), float(b[0])


def boot_slope(x, y, n=NBOOT):
    x = np.asarray(x, float); y = np.asarray(y, float); k = len(x)
    s = [ols(x[i], y[i]) [0] for i in (rng.integers(0, k, k) for _ in range(n))]
    return [float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))]


def r2_tape(df):
    """read-weighted share of Var(m) explained by tape identity, from the per-tape m histograms."""
    C = df[["n%d" % j for j in range(1, NSITE + 1)]].to_numpy()
    n = C.sum(axis=1); N = n.sum()
    j = np.arange(1, NSITE + 1)
    gm = float((C * j).sum() / N)
    tot = float((C * (j - gm) ** 2).sum() / N)
    btw = float((n * (df["mean_m"].to_numpy() - gm) ** 2).sum() / N)
    return tot, btw / tot if tot > 0 else np.nan, gm


def split_half(df, reps=NSPLIT):
    C = df[["n%d" % j for j in range(1, NSITE + 1)]].to_numpy().astype(int)
    j = np.arange(1, NSITE + 1)
    rs = []
    for _ in range(reps):
        A = rng.binomial(C, 0.5); B = C - A
        na, nb = A.sum(axis=1), B.sum(axis=1)
        g = (na > 0) & (nb > 0)
        ma = (A[g] * j).sum(axis=1) / na[g]; mb = (B[g] * j).sum(axis=1) / nb[g]
        if ma.std() > 0 and mb.std() > 0:
            rs.append(float(np.corrcoef(ma, mb)[0, 1]))
    r = float(np.mean(rs))
    return r, float(2 * r / (1 + r))


def r2_null(df, reps=NSHUF):
    """shuffle reads across tapes keeping each tape's read count: the chance level of R2_tape."""
    C = df[["n%d" % j for j in range(1, NSITE + 1)]].to_numpy().astype(int)
    n = C.sum(axis=1); tot_counts = C.sum(axis=0)
    pool = np.repeat(np.arange(1, NSITE + 1), tot_counts)
    j = np.arange(1, NSITE + 1); out = []
    for _ in range(reps):
        p = rng.permutation(pool); cuts = np.cumsum(n)[:-1]
        parts = np.split(p, cuts)
        H = np.array([np.bincount(q, minlength=NSITE + 1)[1:] for q in parts])
        N = H.sum(); gm = (H * j).sum() / N
        mb = (H * j).sum(axis=1) / H.sum(axis=1)
        tot = (H * (j - gm) ** 2).sum() / N
        out.append(float((H.sum(axis=1) * (mb - gm) ** 2).sum() / N / tot))
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def _codes(t):
    zc = t["TargetBC"].cat.codes.to_numpy().astype(np.int64)
    cc = t["clone"].cat.codes.to_numpy().astype(np.int64)
    return zc, cc, t["m"].to_numpy(float)


def _shares(zc, cc, m, ncl):
    """variance shares of m over tape > clone|tape > cell|clone (one row per cell x tape => cell level is the residual)."""
    N = len(m); gm = m.mean(); sst = float(((m - gm) ** 2).sum())
    nz = np.bincount(zc); sz = np.bincount(zc, weights=m)
    mz = np.divide(sz, nz, out=np.zeros_like(sz), where=nz > 0)
    ss_z = float((nz * (mz - gm) ** 2)[nz > 0].sum())
    key = zc * ncl + cc
    nk = np.bincount(key); sk = np.bincount(key, weights=m)
    nzk = nk > 0
    mk = np.divide(sk, nk, out=np.zeros_like(sk), where=nzk)
    mzk = mz[(np.nonzero(nzk)[0] // ncl)]
    ss_c = float((nk[nzk] * (mk[nzk] - mzk) ** 2).sum())
    return {"total_SS": sst, "share_tape": ss_z / sst, "share_clone_in_tape": ss_c / sst,
            "share_cell_in_clone": (sst - ss_z - ss_c) / sst, "n_entries": int(N)}


def nested(t):
    zc, cc, m = _codes(t)
    return _shares(zc, cc, m, int(cc.max()) + 1)


def nested_null(t, reps=NSHUF):
    """shuffle clone labels WITHIN tape: the chance level of share_clone_in_tape."""
    zc, cc, m = _codes(t)
    ncl = int(cc.max()) + 1
    o = np.argsort(zc, kind="stable")
    zs, cs, ms = zc[o], cc[o], m[o]
    bounds = np.flatnonzero(np.diff(zs)) + 1
    starts = np.concatenate([[0], bounds]); ends = np.concatenate([bounds, [len(zs)]])
    out = []
    for _ in range(reps):
        cp = cs.copy()
        for a, b in zip(starts, ends):
            cp[a:b] = rng.permutation(cp[a:b])
        out.append(_shares(zs, cp, ms, ncl)["share_clone_in_tape"])
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def main():
    tapes = shared_tapes()
    out = {"meta": {"n_tapes_edittable": len(tapes), "min_reads": MINREADS, "good_days": GOOD_DAYS,
                    "stop_beta": STOP_BETA, "gateB_r": GATEB_R, "seed": SEED}}
    B = bulk_hist(tapes)
    shared = sorted(set(B[17].index) & set(B[45].index))
    out["meta"]["n_tapes_bulk_shared"] = len(shared)

    # ---------------- GATE A (bulk)
    a, b = B[17].loc[shared], B[45].loc[shared]
    g = (a["n"] >= MINREADS) & (b["n"] >= MINREADS)
    dm = (b["mean_m"] - a["mean_m"])[g].to_numpy(); dd = (b["mean_d"] - a["mean_d"])[g].to_numpy()
    beta, icpt = ols(dd, dm)
    gA = {"n_tapes": int(g.sum()), "beta": beta, "intercept": icpt, "beta_ci": boot_slope(dd, dm),
          "mean_delta_d": float(dd.mean()), "mean_delta_m": float(dm.mean()),
          "corr": float(np.corrcoef(dd, dm)[0, 1])}
    gA["PASS"] = bool(gA["beta"] < STOP_BETA and gA["beta_ci"][1] < STOP_BETA)
    out["gateA_bulk"] = gA
    print("GATE A (bulk d17->d45): beta = %.4f [%.4f, %.4f]  (0 = capacity real, 1 = m is just d)  n = %d  PASS=%s"
          % (gA["beta"], gA["beta_ci"][0], gA["beta_ci"][1], gA["n_tapes"], gA["PASS"]))
    print("   mean per-tape change: depth %+.3f sites, length %+.3f sites" % (gA["mean_delta_d"], gA["mean_delta_m"]))

    # ---------------- single cell
    SC, MISS = {}, {}
    for arm in ARMS:
        SC[arm], MISS[arm] = load_sc(arm, tapes)
    def pertape(t):
        gb = t.groupby("TargetBC", observed=True)
        return pd.DataFrame({"n": gb.size(), "mean_m": gb["m"].mean(), "mean_d": gb["d"].mean()})
    sc_pt = {arm: pertape(SC[arm]) for arm in ARMS}
    mice = pd.concat([SC[a] for a in ["Mouse1", "Mouse2", "Mouse3"]])
    sc_pt["Mice"] = pertape(mice)

    sA = sc_pt["Initial"]; sB = sc_pt["Mice"]
    com = sorted(set(sA.index) & set(sB.index))
    dm2 = (sB.loc[com, "mean_m"] - sA.loc[com, "mean_m"]).to_numpy()
    dd2 = (sB.loc[com, "mean_d"] - sA.loc[com, "mean_d"]).to_numpy()
    bb, ii = ols(dd2, dm2)
    out["gateA_singlecell"] = {"n_tapes": len(com), "beta": bb, "intercept": ii, "beta_ci": boot_slope(dd2, dm2),
                               "mean_delta_d": float(dd2.mean()), "mean_delta_m": float(dm2.mean()),
                               "note": "DIAGNOSTIC ONLY (Initial d10 -> mice d45); no stop rule attached"}
    print("GATE A' (single cell d10->d45): beta = %.4f [%.4f, %.4f]   n = %d   [diagnostic]"
          % (bb, out["gateA_singlecell"]["beta_ci"][0], out["gateA_singlecell"]["beta_ci"][1], len(com)))

    if not gA["PASS"]:
        json.dump(out, open(os.path.join(RES, "capacity_identity.json"), "w"), indent=1)
        raise SystemExit("GATE A FAILED (beta >= %.2f) -- m is largely a readout of depth. Step 1B's static-capacity "
                         "conclusion is circular and must be WITHDRAWN. Stopping by the pre-set abandon criterion." % STOP_BETA)

    # ---------------- GATE B
    bulk_pool = sum(B[d].loc[shared, ["n%d" % j for j in range(1, NSITE + 1)]].to_numpy() for d in GOOD_DAYS)
    jj = np.arange(1, NSITE + 1)
    bulk_mean = (bulk_pool * jj).sum(axis=1) / bulk_pool.sum(axis=1)
    gB = {"per_arm": {}}
    allsc = pd.concat([SC[a] for a in ARMS]); sc_all = pertape(allsc)
    com2 = [z for z in shared if z in sc_all.index]
    x = bulk_mean[[shared.index(z) for z in com2]]; y = sc_all.loc[com2, "mean_m"].to_numpy()
    gB["pooled"] = {"n_tapes": len(com2), "pearson_r": float(np.corrcoef(x, y)[0, 1]),
                    "slope": ols(x, y)[0], "bulk_mean_cap": float(x.mean()), "sc_mean_cap": float(y.mean())}
    for arm in ARMS:
        c = [z for z in shared if z in sc_pt[arm].index]
        xx = bulk_mean[[shared.index(z) for z in c]]; yy = sc_pt[arm].loc[c, "mean_m"].to_numpy()
        gB["per_arm"][arm] = {"n_tapes": len(c), "pearson_r": float(np.corrcoef(xx, yy)[0, 1]), "slope": ols(xx, yy)[0]}
    gB["PASS"] = bool(gB["pooled"]["pearson_r"] >= GATEB_R)
    out["gateB"] = gB
    print("GATE B (bulk vs single-cell per-tape capacity): r = %.4f  slope %.3f  n = %d  PASS=%s"
          % (gB["pooled"]["pearson_r"], gB["pooled"]["slope"], gB["pooled"]["n_tapes"], gB["PASS"]))
    for arm in ARMS:
        print("     %-9s r = %.4f" % (arm, gB["per_arm"][arm]["pearson_r"]))

    # ---------------- P1 bulk decomposition
    missrate = pd.concat([MISS[a].rename(a) for a in ARMS], axis=1).mean(axis=1)
    hi = set(missrate.sort_values(ascending=False).head(max(1, len(missrate) // 10)).index)   # top decile K6-edited
    p1 = {}
    for d in GOOD_DAYS:
        df = B[d].loc[[z for z in shared if B[d].loc[z, "n"] >= MINREADS]]
        tot, r2, gm = r2_tape(df)
        sh, sb = split_half(df)
        dfx = df.loc[[z for z in df.index if z not in hi]]
        p1["day%d" % d] = {"n_tapes": int(len(df)), "mean_m": gm, "total_var": tot, "R2_tape": r2,
                           "split_half_r": sh, "reliability_ceiling_SB": sb, "R2_null_ci": r2_null(df),
                           "R2_excl_top_decile_k6_edited": r2_tape(dfx)[1]}
    bd = {}
    for i, d1 in enumerate(GOOD_DAYS):
        for d2 in GOOD_DAYS[i + 1:]:
            c = [z for z in shared if B[d1].loc[z, "n"] >= MINREADS and B[d2].loc[z, "n"] >= MINREADS]
            bd["%d_vs_%d" % (d1, d2)] = float(np.corrcoef(B[d1].loc[c, "mean_m"], B[d2].loc[c, "mean_m"])[0, 1])
    p1["between_day_corr_of_mean_m"] = bd
    out["P1_bulk"] = p1
    print("\n--- P1 bulk: share of Var(m) explained by tape identity ---")
    print("day   n_tapes  mean_m  total Var   R2_tape   null R2 [2.5,97.5]   split-half r  ceiling(SB)  R2 excl top-decile")
    for d in GOOD_DAYS:
        q = p1["day%d" % d]
        print("%3d   %6d   %5.3f   %8.4f   %6.4f   [%.4f, %.4f]        %6.4f      %6.4f     %6.4f"
              % (d, q["n_tapes"], q["mean_m"], q["total_var"], q["R2_tape"], q["R2_null_ci"][0], q["R2_null_ci"][1],
                 q["split_half_r"], q["reliability_ceiling_SB"], q["R2_excl_top_decile_k6_edited"]))
    print("between-day correlation of per-tape mean capacity:", {k: round(v, 4) for k, v in bd.items()})

    # ---------------- P2 single-cell nested
    p2 = {}
    for arm in ARMS:
        t = SC[arm]
        r = nested(t); r["clone_share_null_ci"] = nested_null(t)
        r["day"] = SC_DAY[arm]; p2[arm] = r
    out["P2_singlecell"] = p2
    print("\n--- P2 single cell: variance shares of m ---")
    print("arm        day   n_entries     tape   clone|tape  (null CI)            cell|clone")
    for arm in ARMS:
        q = p2[arm]
        print("%-9s  %3d  %10d   %6.4f    %6.4f    [%.4f, %.4f]     %6.4f"
              % (arm, q["day"], q["n_entries"], q["share_tape"], q["share_clone_in_tape"],
                 q["clone_share_null_ci"][0], q["clone_share_null_ci"][1], q["share_cell_in_clone"]))

    # ---------------- P3 bimodality vs K6
    rows = []
    for z in shared:
        h = sum(B[d].loc[z, ["n%d" % j for j in range(1, NSITE + 1)]].to_numpy() for d in GOOD_DAYS)
        n = h.sum()
        if n < MINREADS:
            continue
        mode = int(np.argmax(h)) + 1
        far = [(j, h[j - 1]) for j in range(1, NSITE + 1) if abs(j - mode) >= 2]
        j2, c2 = max(far, key=lambda p: p[1]) if far else (np.nan, 0.0)
        rows.append((z, int(n), mode, float(h[mode - 1] / n), int(j2) if far else -1, float(c2 / n),
                     float(missrate.get(z, np.nan))))
    P = pd.DataFrame(rows, columns=["TargetBC", "n", "mode_m", "p_mode", "second_m", "p_second", "k6_missrate"])
    P["bimodal"] = (P["p_second"] >= 0.15) & (P["p_second"] * P["n"] >= 20)
    ok = P["k6_missrate"].notna()
    r_sp = stats.spearmanr(P.loc[ok, "p_second"], P.loc[ok, "k6_missrate"])
    tab = [[int(((P["bimodal"]) & (P["k6_missrate"] > P["k6_missrate"].median())).sum()),
            int(((P["bimodal"]) & (P["k6_missrate"] <= P["k6_missrate"].median())).sum())],
           [int(((~P["bimodal"]) & (P["k6_missrate"] > P["k6_missrate"].median())).sum()),
            int(((~P["bimodal"]) & (P["k6_missrate"] <= P["k6_missrate"].median())).sum())]]
    orat, pv = stats.fisher_exact(tab)
    out["P3_bimodality"] = {"n_tapes": int(len(P)), "n_bimodal": int(P["bimodal"].sum()),
                            "spearman_p_second_vs_k6_missrate": float(r_sp.statistic), "spearman_p": float(r_sp.pvalue),
                            "fisher_table_[bimodal,hi/lo][uni,hi/lo]": tab, "odds_ratio": float(orat), "fisher_p": float(pv),
                            "rule": "bimodal = a second mode >= 2 sites from the mode holding >= 15% of reads and >= 20 reads"}
    print("\n--- P3: bimodal tapes vs the rate K6 removes their entries ---")
    print("tapes %d, bimodal %d; Spearman(p_second, k6_missrate) = %.3f (p = %.2g); Fisher OR = %.2f (p = %.2g)"
          % (len(P), int(P["bimodal"].sum()), r_sp.statistic, r_sp.pvalue, orat, pv))

    # per-tape columns the approved figure needs (panels a, b, d): day-wise bulk means,
    # the pooled bulk length histogram, and the single-cell per-tape mean capacity.
    P = P.set_index("TargetBC")
    for d in GOOD_DAYS:
        P["bulk_mean_m_d%d" % d] = B[d]["mean_m"].reindex(P.index)
        P["bulk_mean_d_d%d" % d] = B[d]["mean_d"].reindex(P.index)
        P["bulk_n_d%d" % d] = B[d]["n"].reindex(P.index)
    hp = sum(B[d][["n%d" % j for j in range(1, NSITE + 1)]].reindex(P.index).fillna(0) for d in GOOD_DAYS)
    hp = hp.div(hp.sum(axis=1), axis=0)
    for j in range(1, NSITE + 1):
        P["frac_m%d" % j] = hp["n%d" % j]
    P["sc_mean_m"] = sc_all["mean_m"].reindex(P.index)
    P["sc_n"] = sc_all["n"].reindex(P.index)
    P = P.reset_index()

    json.dump(out, open(os.path.join(RES, "capacity_identity.json"), "w"), indent=1)
    cols = ["TargetBC", "n", "mode_m", "p_mode", "second_m", "p_second", "k6_missrate", "bimodal"] \
        + ["bulk_mean_m_d%d" % d for d in GOOD_DAYS] + ["bulk_mean_d_d%d" % d for d in GOOD_DAYS] \
        + ["bulk_n_d%d" % d for d in GOOD_DAYS] + ["frac_m%d" % j for j in range(1, NSITE + 1)] \
        + ["sc_mean_m", "sc_n"]
    P[cols].to_csv(os.path.join(RES, "capacity_pertape.tsv.gz"), sep="\t", index=False, compression="gzip")
    print("\nwrote", os.path.abspath(os.path.join(RES, "capacity_identity.json")))


if __name__ == "__main__":
    main()
