"""Q0 Step 1B (approved by Justin 2026-12-04; notes/q0_draft.md "PROPOSAL (2026-12-04)" + its REVISION): re-score the bulk in-vitro
amplicon series at each tape's own capacity and refit Park's clock constants A (edits/tape) and tau (days).

Data: data/in_vitro_bulk/InVitroParallel_Week{1..5}_TAPE_counts.csv (= days 17/24/31/38/45), the per-read records Park's notebook
emits (TargetBC, Site1..6, n_reads, monomer_num, note).  One read = one tape molecule (gDNA amplicon).  m = monomer_num = the array's
observed unit count; site i EXISTS on that read iff i < min(m, 6) and the row parsed at all; d = number of existing sites filled.

THE DEFECT.  Park's parser emits sites past monomer_num as '' (= reached, unwritten) rather than 'NA' (= absent), so a tape that ran
out of units is counted as a tape that had room and did not use it.  Four series are built per timepoint:
  P    E   = sum_i ins_i / core_seq_count          Park's own (GATE: must reproduce TAPE_Amplicon_Global_Summary.csv)
  L1   Ecap= sum_i ins_i / #{reads with site i}    HEADLINE: the denominator fix, inside Park's framework, no writing model
  L2a  mu-hat, censored-Poisson MLE, capacity 6    the estimator change alone
  L2b  mu-hat, censored-Poisson MLE, capacity min(m,6)   our full model
MLE: D = min(X, c), X ~ Poisson(mu); Pr(D=d) = pmf(d) for d < c, sf(c-1) for d = c.  NOT zero-truncated (bulk sees d = 0).

CLOCK.  Park (demo/tree_input/clock/clock_params.json): E(t) = A(1 - exp(-t/tau)) fitted by unweighted scipy least_squares TRF to
SEVEN points -- the 5 bulk days x phi (free third parameter) + 2 single-cell anchors (day 10 Initial 3.028, day 24 Subclone 4.416),
both per-EDITED-tape.  The day-45 MICE are held out as validation.  GATE G2: the P series must return A 4.9553 / tau 10.7089 /
phi 1.0839 within Park's own tolerance (A 0.01, tau 0.01, phi 0.005).

Reading quantities: the resolution budget (share of the day 0-45 record in days 0-3 / 3-10 / 10-21 / 21-34 / 34-45) and the inferred
day at matched depth.  Batch leverage (drop the day-38/45 run) is a bound, NOT a correction -- batch is perfectly confounded with time.
Writes results/bulk_clock_summary.json, results/bulk_pertape.tsv.gz (GITIGNORED: TargetBC), and the inputs for src/68.
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 24G analyses/2026-11_q0-rate/src/67_bulk_capacity.py
"""
import gzip
import json
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import least_squares, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BULK = os.path.join(ROOT, "data", "in_vitro_bulk")
RES = os.path.join(HERE, "..", "results")
NSITE = 6
WEEK_DAY = {1: 17, 2: 24, 3: 31, 4: 38, 5: 45}
WEEK_SAMPLE = {1: "Day17_20250209-24_40_S40_L001", 2: "Day24_20250304-23_35_S35_L001", 3: "Day31_20250304-24_36_S36_L001",
               4: "Day38_20250318-21_59_S59_L001", 5: "Day45_20250318-22_60_S60_L001"}
BATCH = {17: "MiSeq run30", 24: "MiSeq run35", 31: "MiSeq run35", 38: "SH00316", 45: "SH00316"}
LATE_BATCH = [38, 45]
ANCHORS = [(10.0, 3.028, "Initial"), (24.0, 4.416, "Subclone")]     # Park config.example.yaml params.clock.sc_anchors
PARK = {"A": 4.9553, "tau": 10.7089, "phi": 1.0839}
TOL = {"A": 0.01, "tau": 0.01, "phi": 0.005}                        # Park's own config tolerance
WINDOWS = [(0, 3), (3, 10), (10, 21), (21, 34), (34, 45)]
SENS_DEPTHS = [3.0, 3.5, 4.0, 4.5]                                  # Park config sensitivity_depths
RHO = [0.6, 0.7, 0.8, 0.9, 1.0]
NBOOT, SEED = 500, 4122026


# ------------------------------------------------------------------ loading
def load_week(w):
    f = os.path.join(BULK, "InVitroParallel_Week%d_TAPE_counts.csv" % w)
    t = pd.read_csv(f, dtype=str, keep_default_na=False)
    t["n_reads"] = t["n_reads"].astype(int)
    t["m"] = t["monomer_num"].astype(int)
    sites = np.array([t["Site%d" % (i + 1)].to_numpy(dtype=object) for i in range(NSITE)])   # (6, nrow)
    parsed = sites[0] != "NA"                                        # 'NA' x6 <=> wholly unparsed (monomer_num = 1)
    cap = np.minimum(t["m"].to_numpy(), NSITE)                       # sites physically present (0 if unparsed)
    cap = np.where(parsed, cap, 0)
    exists = np.arange(NSITE)[:, None] < cap[None, :]                # (6, nrow) does site i exist on this read
    filled = exists & (sites != "") & (sites != "NA")
    d = filled.sum(axis=0)
    t["cap"], t["d"], t["parsed"] = cap, d, parsed
    return t, exists, filled


# ------------------------------------------------------------------ series
def series_P(t, filled):
    """Park: sum_i ins_i / core_seq_count.  Returns (E, per-site %), and core_seq_count."""
    w = t["n_reads"].to_numpy()
    core = w.sum()
    ins = (filled * w[None, :]).sum(axis=1)
    return ins / core, core


def series_L1(t, exists, filled):
    """L1: sum_i ins_i / #{reads where site i exists}."""
    w = t["n_reads"].to_numpy()
    ins = (filled * w[None, :]).sum(axis=1)
    cov = (exists * w[None, :]).sum(axis=1)
    frac = np.where(cov > 0, ins / np.maximum(cov, 1), 0.0)
    return frac, cov


def depth_table(t, model):
    """counts[d, c] weighted by n_reads, over PARSED reads.  model 'L2a': c = 6; 'L2b': c = min(m, 6)."""
    w = t["n_reads"].to_numpy()
    d = t["d"].to_numpy()
    c = np.full(len(t), NSITE) if model == "L2a" else t["cap"].to_numpy()
    keep = t["parsed"].to_numpy() & (c >= 1) & (d <= c)
    tab = np.zeros((NSITE + 1, NSITE + 1))
    np.add.at(tab, (d[keep], c[keep]), w[keep])
    return tab, int(w[keep].sum()), int(w[~keep].sum())


def mle_mu(tab):
    """MLE of mu for D = min(X, c), X ~ Poisson(mu).  tab[d, c] = weight."""
    ds, cs = np.nonzero(tab)
    wts = tab[ds, cs]
    if wts.sum() == 0:
        return np.nan

    def nll(lm):
        mu = np.exp(lm)
        lp = np.where(ds < cs, stats.poisson.logpmf(ds, mu), stats.poisson.logsf(np.maximum(cs - 1, 0), mu))
        return -float(np.dot(wts, np.where(np.isfinite(lp), lp, -700.0)))

    r = minimize_scalar(nll, bounds=(np.log(1e-3), np.log(60.0)), method="bounded",
                        options={"xatol": 1e-10})
    return float(np.exp(r.x))


# ------------------------------------------------------------------ clock
def clock_fit(bulk_days, bulk_y, anchors=ANCHORS, x0=(5.0, 11.0, 1.08)):
    bd, by = np.asarray(bulk_days, float), np.asarray(bulk_y, float)
    at = np.array([a[0] for a in anchors]); ay = np.array([a[1] for a in anchors])

    def resid(x):
        A, tau, phi = x
        return np.concatenate([A * (1 - np.exp(-bd / tau)) - phi * by,
                               A * (1 - np.exp(-at / tau)) - ay])

    r = least_squares(resid, x0=np.array(x0, float), method="trf",
                      bounds=([0.1, 0.5, 0.05], [60.0, 400.0, 20.0]), xtol=1e-14, ftol=1e-14, gtol=1e-14)
    A, tau, phi = r.x
    res = r.fun
    return {"A": float(A), "tau": float(tau), "phi": float(phi),
            "rmse": float(np.sqrt(np.mean(res ** 2))), "n_points": int(len(res)), "residuals": res.tolist()}


def E_of(fit, t):
    return fit["A"] * (1 - np.exp(-np.asarray(t, float) / fit["tau"]))


def day_of(fit, d):
    A, tau = fit["A"], fit["tau"]
    d = np.asarray(d, float)
    out = np.where(d < A, -tau * np.log(np.clip(1 - d / A, 1e-12, None)), np.nan)
    return out


def budget(fit):
    tot = float(E_of(fit, 45.0))
    return [float((E_of(fit, hi) - E_of(fit, lo)) / tot * 100) for lo, hi in WINDOWS]


# ------------------------------------------------------------------ single-cell helper (held-out mice; our own anchors)
def sc_series(d, m, edited_only=True):
    """Park convention E (per-edited-tape, censored at 6) and the L1 analogue, from single-cell depths."""
    d = np.asarray(d); m = np.minimum(np.asarray(m), NSITE)
    keep = (d >= 1) if edited_only else np.ones(len(d), bool)
    d, m = d[keep], m[keep]
    n = len(d)
    if n == 0:
        return np.nan, np.nan, 0
    E_P = float(np.mean(np.minimum(d, NSITE)))
    tot = 0.0
    for i in range(1, NSITE + 1):
        cov = int((m >= i).sum())
        ins = int((d >= i).sum())
        if cov:
            tot += ins / cov
    return E_P, float(tot), int(n)


def main():
    os.makedirs(RES, exist_ok=True)
    rng = np.random.default_rng(SEED)
    out = {"inputs": {}, "gates": {}, "series": {}, "fits": {}, "diagnostics": {}}

    # ---------- load + per-week series
    weeks, pct_P, pct_L1, E_P, E_L1, mu_a, mu_b, cores, boot_rows = {}, {}, {}, {}, {}, {}, {}, {}, {}
    pertape = []
    for w in range(1, 6):
        day = WEEK_DAY[w]
        t, exists, filled = load_week(w)
        fp, core = series_P(t, filled)
        fl, cov = series_L1(t, exists, filled)
        ta, na, drop_a = depth_table(t, "L2a")
        tb, nb, drop_b = depth_table(t, "L2b")
        weeks[day] = t
        pct_P[day], pct_L1[day], cores[day] = fp * 100, fl * 100, int(core)
        E_P[day], E_L1[day] = float(fp.sum()), float(fl.sum())
        mu_a[day], mu_b[day] = mle_mu(ta), mle_mu(tb)
        w_reads = t["n_reads"].to_numpy()
        keepL2 = t["parsed"].to_numpy() & (t["cap"].to_numpy() >= 1) & (t["d"].to_numpy() <= t["cap"].to_numpy())
        dd, cc = t["d"].to_numpy(), t["cap"].to_numpy()
        boot_rows[day] = {"w": w_reads, "ex": exists.astype(np.float64), "fi": filled.astype(np.float64),
                          "ia": (dd * (NSITE + 1) + NSITE)[keepL2], "ib": (dd * (NSITE + 1) + cc)[keepL2],
                          "keep": keepL2}
        # diagnostics
        shortshare = float(w_reads[(t["cap"].to_numpy() < NSITE) & t["parsed"].to_numpy()].sum() / core * 100)
        topshare = float(np.sort(w_reads)[::-1][:max(1, len(w_reads) // 100)].sum() / core * 100)
        out["inputs"]["day%d" % day] = {
            "sample": WEEK_SAMPLE[w], "batch": BATCH[day], "rows": int(len(t)), "core_seq_count": int(core),
            "reads_malformed_targetbc_pct": float(w_reads[t["note"].str.contains("TARGETBC_LEN")].sum() / core * 100),
            "reads_m_ge_7_pct": float(w_reads[t["m"].to_numpy() > NSITE].sum() / core * 100),
            "reads_unparsed_pct": float(w_reads[~t["parsed"].to_numpy()].sum() / core * 100),
            "reads_truncated_m_lt_6_pct": shortshare,
            "reads_in_top_1pct_of_patterns": topshare,
            "L2a_reads_used": na, "L2b_reads_used": nb}
        # per-tape (gitignored)
        for tb_, g in t.groupby("TargetBC"):
            if len(tb_) != 10:
                continue
            gw = g["n_reads"].to_numpy()
            pertape.append((day, tb_, int(gw.sum()), float(np.average(g["d"], weights=gw)),
                            float(np.average(np.minimum(g["m"], NSITE), weights=gw))))

    # ---------- G1: reproduce the Global Summary
    gs = pd.read_csv(os.path.join(BULK, "TAPE_Amplicon_Global_Summary.csv"))
    g1 = {"max_abs_pct_diff": 0.0, "core_match": True, "rows": []}
    for w in range(1, 6):
        day = WEEK_DAY[w]
        row = gs[gs["Sample"] == WEEK_SAMPLE[w]].iloc[0]
        ours = np.round(pct_P[day], 4)
        theirs = np.array([float(row["Site%d_insertion(%%)" % (i + 1)]) for i in range(NSITE)])
        dmax = float(np.max(np.abs(ours - theirs)))
        g1["max_abs_pct_diff"] = max(g1["max_abs_pct_diff"], dmax)
        g1["core_match"] &= bool(int(row["core_seq_count"]) == cores[day])
        g1["rows"].append({"day": day, "core_theirs": int(row["core_seq_count"]), "core_ours": cores[day],
                           "max_abs_pct_diff": dmax, "E_theirs": float(theirs.sum() / 100), "E_ours": E_P[day]})
    g1["PASS"] = bool(g1["core_match"] and g1["max_abs_pct_diff"] <= 1e-4)
    out["gates"]["G1"] = g1
    print("G1 reproduce Global Summary: PASS=%s  max|dpct|=%.2e  core_match=%s" % (g1["PASS"], g1["max_abs_pct_diff"], g1["core_match"]))
    if not g1["PASS"]:
        json.dump(out, open(os.path.join(RES, "bulk_clock_summary.json"), "w"), indent=1)
        raise SystemExit("G1 FAILED -- our reading of Park's accumulator is wrong. Stopping by the pre-set abandon criterion.")

    days = sorted(WEEK_DAY.values())
    out["series"] = {"days": days,
                     "P_E": [E_P[d] for d in days], "L1_Ecap": [E_L1[d] for d in days],
                     "L2a_mu": [mu_a[d] for d in days], "L2b_mu": [mu_b[d] for d in days],
                     "core_seq_count": [cores[d] for d in days],
                     "P_site_pct": {str(d): pct_P[d].tolist() for d in days},
                     "L1_site_pct": {str(d): pct_L1[d].tolist() for d in days}}

    # ---------- G2 + the fit ladder
    fits = {}
    fits["P"] = clock_fit(days, [E_P[d] for d in days])
    g2 = {"A": fits["P"]["A"], "tau": fits["P"]["tau"], "phi": fits["P"]["phi"],
          "dA": abs(fits["P"]["A"] - PARK["A"]), "dtau": abs(fits["P"]["tau"] - PARK["tau"]),
          "dphi": abs(fits["P"]["phi"] - PARK["phi"])}
    g2["PASS"] = bool(g2["dA"] <= TOL["A"] and g2["dtau"] <= TOL["tau"] and g2["dphi"] <= TOL["phi"])
    out["gates"]["G2"] = g2
    print("G2 reproduce Park's fit: PASS=%s  A %.4f (d %.4f)  tau %.4f (d %.4f)  phi %.4f (d %.4f)"
          % (g2["PASS"], g2["A"], g2["dA"], g2["tau"], g2["dtau"], g2["phi"], g2["dphi"]))
    if not g2["PASS"]:
        json.dump(out, open(os.path.join(RES, "bulk_clock_summary.json"), "w"), indent=1)
        raise SystemExit("G2 FAILED -- we do not know Park's fitting procedure. Stopping by the pre-set abandon criterion.")

    fits["L1"] = clock_fit(days, [E_L1[d] for d in days])
    fits["L2a"] = clock_fit(days, [mu_a[d] for d in days])
    fits["L2b"] = clock_fit(days, [mu_b[d] for d in days])

    # ---------- held-out day-45 mice + our own anchors, under both conventions
    sc = {}
    for grp in ["Mouse1", "Mouse2", "Mouse3", "Initial", "Subclone"]:
        f = os.path.join(RES, "refined_%s.tsv.gz" % grp)
        if not os.path.exists(f):
            continue
        t = pd.read_csv(f, sep="\t", usecols=["r_state", "r_d", "r_m", "r_cen"], dtype=str, keep_default_na=False)
        ok = (t["r_cen"] == "") & t["r_state"].isin(["U", "O", "F", "C", "P", "X"])
        d = t.loc[ok, "r_d"].astype(int).to_numpy(); m = t.loc[ok, "r_m"].astype(int).to_numpy()
        eP, eL1, n = sc_series(d, m, edited_only=True)
        sc[grp] = {"E_Park_conv": eP, "E_L1_conv": eL1, "n_edited_entries": n}
    mice = [sc[g] for g in ["Mouse1", "Mouse2", "Mouse3"] if g in sc]
    if mice:
        sc["Mice_pooled_d45"] = {"E_Park_conv": float(np.mean([x["E_Park_conv"] for x in mice])),
                                 "E_L1_conv": float(np.mean([x["E_L1_conv"] for x in mice])),
                                 "note": "unweighted mean of the three mice"}
    out["single_cell"] = sc

    # ---------- secondary fit: our own anchors (same convention as the series it joins)
    if "Initial" in sc and "Subclone" in sc:
        own_P = [(10.0, sc["Initial"]["E_Park_conv"], "Initial"), (24.0, sc["Subclone"]["E_Park_conv"], "Subclone")]
        own_L1 = [(10.0, sc["Initial"]["E_L1_conv"], "Initial"), (24.0, sc["Subclone"]["E_L1_conv"], "Subclone")]
        fits["L1_own_anchors"] = clock_fit(days, [E_L1[d] for d in days], anchors=own_L1)
        fits["P_own_anchors"] = clock_fit(days, [E_P[d] for d in days], anchors=own_P)

    # ---------- batch leverage (a BOUND, not a correction)
    keep = [d for d in days if d not in LATE_BATCH]
    fits["L1_drop_late_batch"] = clock_fit(keep, [E_L1[d] for d in keep])
    fits["P_drop_late_batch"] = clock_fit(keep, [E_P[d] for d in keep])

    # ---------- inclusion sensitivities on L1
    sens = {}
    for name, mask_fn in [("exclude_malformed_targetbc", lambda t: ~t["note"].str.contains("TARGETBC_LEN")),
                          ("exclude_m_ge_7", lambda t: t["m"].to_numpy() <= NSITE),
                          ("exclude_unparsed", lambda t: t["parsed"].to_numpy()),
                          ("clean_rows_only", lambda t: (t["note"] == "") & (t["m"].to_numpy() <= NSITE) & t["parsed"].to_numpy())]:
        ys = []
        for w in range(1, 6):
            day = WEEK_DAY[w]
            t = weeks[day]
            keepm = np.asarray(mask_fn(t), bool)
            tt = t[keepm]
            sites = np.array([tt["Site%d" % (i + 1)].to_numpy(dtype=object) for i in range(NSITE)])
            cap = tt["cap"].to_numpy()
            ex = np.arange(NSITE)[:, None] < cap[None, :]
            fi = ex & (sites != "") & (sites != "NA")
            fl, _ = series_L1(tt, ex, fi)
            ys.append(float(fl.sum()))
        f = clock_fit(days, ys)
        sens[name] = {"series": ys, "A": f["A"], "tau": f["tau"], "phi": f["phi"], "budget": budget(f)}
    out["sensitivities_L1"] = sens

    # ---------- read-level bootstrap (captures day-31 thinness); Park-style residual bootstrap for comparability
    probs = {d: boot_rows[d]["w"] / boot_rows[d]["w"].sum() for d in days}
    ntot = {d: int(boot_rows[d]["w"].sum()) for d in days}
    nsq = (NSITE + 1) * (NSITE + 1)

    def boot_once():
        yP, yL1, ya, yb = [], [], [], []
        for d in days:
            B = boot_rows[d]
            nw = rng.multinomial(ntot[d], probs[d]).astype(np.float64)
            ins = B["fi"] @ nw                                   # (6,) gemv, no temporary
            cov = B["ex"] @ nw
            yP.append(float((ins / ntot[d]).sum()))
            yL1.append(float(np.where(cov > 0, ins / np.maximum(cov, 1.0), 0.0).sum()))
            nwk = nw[B["keep"]]
            ta = np.bincount(B["ia"], weights=nwk, minlength=nsq).reshape(NSITE + 1, NSITE + 1)
            tb = np.bincount(B["ib"], weights=nwk, minlength=nsq).reshape(NSITE + 1, NSITE + 1)
            ya.append(mle_mu(ta)); yb.append(mle_mu(tb))
        return yP, yL1, ya, yb

    bootA = {k: [] for k in ["P", "L1", "L2a", "L2b"]}
    bootT = {k: [] for k in bootA}
    bootB = {k: [] for k in bootA}
    bootE45 = {k: [] for k in bootA}
    for _ in range(NBOOT):
        yP, yL1, ya, yb = boot_once()
        for k, y in [("P", yP), ("L1", yL1), ("L2a", ya), ("L2b", yb)]:
            f = clock_fit(days, y, x0=(fits[k]["A"], fits[k]["tau"], fits[k]["phi"]))
            bootA[k].append(f["A"]); bootT[k].append(f["tau"]); bootB[k].append(budget(f)); bootE45[k].append(float(E_of(f, 45.0)))

    def ci(v):
        v = np.asarray(v, float); v = v[np.isfinite(v)]
        return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]

    # ---------- assemble
    for k in ["P", "L1", "L2a", "L2b", "L1_own_anchors", "P_own_anchors", "L1_drop_late_batch", "P_drop_late_batch"]:
        if k not in fits:
            continue
        f = fits[k]
        rec = {"A": f["A"], "tau": f["tau"], "phi": f["phi"], "rmse": f["rmse"], "n_points": f["n_points"],
               "budget_pct": budget(f), "E45": float(E_of(f, 45.0)),
               "day_at_fixed_depth": {str(x): float(day_of(f, x)) for x in SENS_DEPTHS},
               "day_at_rho_of_own_E45": {str(r): float(day_of(f, r * float(E_of(f, 45.0)))) for r in RHO}}
        if k in bootA:
            bb = np.asarray(bootB[k], float)
            rec["boot"] = {"n": NBOOT, "A_ci": ci(bootA[k]), "tau_ci": ci(bootT[k]), "E45_ci": ci(bootE45[k]),
                           "budget_ci": [ci(bb[:, j]) for j in range(len(WINDOWS))],
                           "method": "read-level multinomial resample of each timepoint at its own depth, refit"}
        fits[k] = rec
    out["fits"] = fits
    out["meta"] = {"windows": WINDOWS, "sens_depths": SENS_DEPTHS, "rho": RHO, "anchors_park": ANCHORS,
                   "park_published": PARK, "tolerance": TOL, "nboot": NBOOT, "seed": SEED,
                   "batch": BATCH, "late_batch_dropped": LATE_BATCH}

    json.dump(out, open(os.path.join(RES, "bulk_clock_summary.json"), "w"), indent=1)
    with gzip.open(os.path.join(RES, "bulk_pertape.tsv.gz"), "wt") as fh:
        fh.write("day\tTargetBC\tn_reads\tmean_d\tmean_cap\n")
        for r in pertape:
            fh.write("%d\t%s\t%d\t%.6f\t%.6f\n" % r)

    # ---------- console report
    print("\n--- series (per tape) ---")
    print("day   core_reads   P: E      L1: Ecap   L2a: mu(c=6)  L2b: mu(c=m)   %reads m<6")
    for d in days:
        print("%3d  %10d   %6.3f    %6.3f     %6.3f        %6.3f        %5.1f"
              % (d, cores[d], E_P[d], E_L1[d], mu_a[d], mu_b[d], out["inputs"]["day%d" % d]["reads_truncated_m_lt_6_pct"]))
    print("\n--- fits ---")
    print("fit                      A        tau      phi     E(45)   budget %% d0-3/3-10/10-21/21-34/34-45")
    for k in ["P", "L1", "L2a", "L2b", "P_own_anchors", "L1_own_anchors", "P_drop_late_batch", "L1_drop_late_batch"]:
        if k not in fits:
            continue
        f = fits[k]
        print("%-22s %7.4f %8.4f %7.4f %7.3f   %s" % (k, f["A"], f["tau"], f["phi"], f["E45"],
              " / ".join("%.1f" % b for b in f["budget_pct"])))
    print("\n--- day at rho x own E(45) ---")
    print("fit                   " + "  ".join("rho=%.1f" % r for r in RHO))
    for k in ["P", "L1", "L2a", "L2b"]:
        f = fits[k]
        print("%-20s  " % k + "  ".join("%7.2f" % f["day_at_rho_of_own_E45"][str(r)] for r in RHO))
    print("\nwrote", os.path.abspath(os.path.join(RES, "bulk_clock_summary.json")))


if __name__ == "__main__":
    main()
