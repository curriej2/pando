"""Q0 K5c (D1; approved by Justin 2026-11-09; notes/q0_draft.md "PROPOSAL (2026-11-09): K5c"): call a sibling pair a COPY by an
exact test against an explicit contamination null.  No psi cut.

Input as K5a (src/35): src/28 build_entries kept molecules, doublets removed (f' >= 0.3), clones >= 20 evaluable cells on the tape.
Sibling pair at level k under parent p: L = branch carried by more cells, S = the other.  C_L = cells of C with >= 1 molecule on L;
Y_c = 1 if c also carries S; T = sum Y_c.  All cells (no U cut).
Null per cell: eps0_c = eps_amb,S(cap_c, u_c) + h_C(cap_c) * s_S
  eps_amb,S(cap, u) = (cells of OTHER clones in cap, U tertile u, holding S as a NON-TOP molecule while their top is not on S) /
                      (cells of other clones in cap, tertile u, evaluable on the tape); smoothed (x + 0.5) / (n + 1) (disclosed).
  h_C(cap) = d_cap * w_C,cap;  d_cap = H_cap / (1 - sum_j w_j^2);  H_cap = share of the capture's cells removed as doublets;
  w = clone shares of the capture's remaining cells (unassigned cells excluded from the sum);  s_S = n_S / n_C.
p = P(T' >= T), T' ~ Poisson-binomial(eps0_c) (exact: convolution of per-(capture, tertile) binomials; p floored at 1e-14).
Call iff p <= 1/N (N = pairs tested in the arm).  Best achievable p = prod eps0_c (as if T = n_L): undetermined iff > 1/N.
Copy-model fit (descriptive; called pairs, K4 forks, Initial pairs with psi_large in [0.2, 0.5)):
  P(Y_c) = 1 - (1 - eps0_c)(1 - theta * pi_c(phi)), pi_c = P(X >= 2 | U_c - X >= 2), X ~ Bin(U_c, phi); grid MLE; LR vs theta = 0 (nats).
Controls: K4 high-band forks called (>= 80%); the whole procedure on the shuffled reference <= 3 calls; sensitivity h x 2.
K5c' (re-proposal approved 2026-11-09): the shuffled reference reassigns each non-top molecule to a cell drawn uniformly from ALL
cells of its capture evaluable on the tape (K5c permuted among original carriers only -- an invalid null; see notes).
Writes results/k5c_<group>.json (aggregates) and results/k5c_pairs_<group>.tsv.gz (GITIGNORED).
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.signal import fftconvolve
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k3d", os.path.join(HERE, "28_k3_describe.py"))
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)
SITES, MINC, EK = D.SITES, D.MINC, D.EK
CUT, SEED, PFLOOR = 0.3, 9112026 + 37, 1e-14
TH = np.linspace(0, 1, 51)
PH = np.linspace(0.05, 0.95, 19)
UMAX = 300


def extend(parent, child):
    return np.where(parent == "", child, parent + "." + child)


def pi_table():
    t = np.zeros((UMAX + 1, len(PH)))
    for u in range(2, UMAX + 1):
        x = np.arange(u + 1)
        for j, ph in enumerate(PH):
            pm = binom.pmf(x, u, ph)
            den = pm[u - x >= 2].sum()
            t[u, j] = pm[(x >= 2) & (u - x >= 2)].sum() / den if den > 0 else 0.0
    return t


PI = pi_table()


def tail_p(groups):
    """groups: list of (n, eps) -> P(T' >= T) needs T; returns pmf of T'."""
    pmf = np.array([1.0])
    for n, e in groups:
        b = binom.pmf(np.arange(n + 1), n, e)
        pmf = fftconvolve(pmf, b) if len(pmf) * len(b) > 4e6 else np.convolve(pmf, b)
        pmf = np.clip(pmf, 0, None)
    return pmf


def fit_copy(g):
    """g: DataFrame with U, eps, n, y (cells of C_L grouped).  Returns theta_hat, phi_hat, LR (nats)."""
    U = np.clip(g["U"].to_numpy(int), 0, UMAX); e = g["eps"].to_numpy(); n = g["n"].to_numpy(); y = g["y"].to_numpy()
    pi = PI[U][:, None, :]                               # G x 1 x P
    P = 1 - (1 - e)[:, None, None] * (1 - TH[None, :, None] * pi)
    P = np.clip(P, 1e-12, 1 - 1e-12)
    ll = (y[:, None, None] * np.log(P) + (n - y)[:, None, None] * np.log(1 - P)).sum(axis=0)
    i, j = np.unravel_index(np.argmax(ll), ll.shape)
    return float(TH[i]), float(PH[j]), float(ll[i, j] - ll[0, 0]), (i, j)


def pair_tables(km, ent):
    """Descent over eligible molecules; per pair: L/S branches, T, per-(cap, U) counts of C_L cells and of co-occurring cells."""
    cell_attr = ent.drop_duplicates(EK).set_index(EK)[["U", "cap", "u"]]
    pairs_all, Lcnt_all, Ycnt_all = [], [], []
    parent = np.full(len(km), "", dtype=object)
    S = [km[f"S{i}"].to_numpy(dtype=object) for i in range(6)]
    d = km["d"].to_numpy()
    for k in range(1, 7):
        sel = d >= k
        if not sel.any():
            break
        B = pd.DataFrame({"clone": km["clone"].to_numpy()[sel], "TargetBC": km["TargetBC"].to_numpy()[sel],
                          "parent": parent[sel], "child": S[k - 1][sel], "CellID": km["CellID"].to_numpy()[sel]})
        B = B.drop_duplicates()
        key = ["clone", "TargetBC", "parent"]
        B["nch"] = B.groupby(key + ["CellID"])["child"].transform("size")
        cov = B.groupby(key + ["child"]).size().rename("n").reset_index()
        mm = B[B["nch"] >= 2][key + ["CellID", "child"]]
        pr = mm.merge(mm, on=key + ["CellID"], suffixes=("_x", "_y"))
        pr = pr[pr["child_x"] < pr["child_y"]]
        if len(pr):
            T = pr.groupby(key + ["child_x", "child_y"]).size().rename("T").reset_index()
            for s_ in ("x", "y"):
                T = T.merge(cov.rename(columns={"child": f"child_{s_}", "n": f"n_{s_}"}), on=key + [f"child_{s_}"])
            T["L"] = np.where(T["n_x"] >= T["n_y"], T["child_x"], T["child_y"])
            T["S"] = np.where(T["n_x"] >= T["n_y"], T["child_y"], T["child_x"])
            T["nL"] = T[["n_x", "n_y"]].max(axis=1); T["nS"] = T[["n_x", "n_y"]].min(axis=1)
            T["k"] = k
            pairs_all.append(T[key + ["k", "L", "S", "nL", "nS", "T"]])
            # co-occurring cells per pair at (cap, U)
            pr = pr.join(cell_attr, on=EK)
            Y = pr.groupby(key + ["child_x", "child_y", "cap", "U"]).size().rename("y").reset_index()
            Y["k"] = k
            Ycnt_all.append(Y)
            # branch (cap, U) counts for the L branches that appear in pairs
            Ls = T[key + ["L"]].drop_duplicates().rename(columns={"L": "child"})
            BL = B.merge(Ls, on=key + ["child"]).join(cell_attr, on=EK)
            Lc = BL.groupby(key + ["child", "cap", "U"]).size().rename("n").reset_index()
            Lc["k"] = k
            Lcnt_all.append(Lc)
        parent = np.where(sel, extend(parent, S[k - 1]), parent)
    P = pd.concat(pairs_all, ignore_index=True)
    Lc = pd.concat(Lcnt_all, ignore_index=True)
    Yc = pd.concat(Ycnt_all, ignore_index=True)
    return P, Lc, Yc


def eps_amb(P, kall, ent, tert):
    """eps_amb,S per pair x (cap, tertile): other clones' cells holding S as a non-top molecule with top not on S."""
    P = P.copy()
    P["full"] = extend(P["parent"].to_numpy(dtype=object), P["S"].to_numpy(dtype=object))
    need = P[["TargetBC", "k", "full"]].drop_duplicates()
    Sa = np.stack([kall[f"S{i}"].to_numpy(dtype=object) for i in range(6)], axis=1)
    top_pref = {}
    par = np.full(len(kall), "", dtype=object)
    hits = []
    for k in range(1, 7):
        sel = kall["d"].to_numpy() >= k
        par = np.where(sel, extend(par, Sa[:, k - 1]), par)
        nk = need[need["k"] == k]
        if not len(nk):
            continue
        df = kall.loc[sel, EK + ["rank", "clone", "cap", "u"]].assign(full=par[sel], k=k)
        tops = df[df["rank"] == 0][EK + ["full"]].rename(columns={"full": "topfull"})
        h = df[df["rank"] >= 1].merge(nk, on=["TargetBC", "k", "full"]).merge(tops, on=EK, how="left")
        h = h[h["topfull"] != h["full"]]
        hits.append(h.drop_duplicates(EK + ["k", "full"]))
    hits = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame(columns=EK + ["k", "full", "clone", "cap", "u"])
    hc = hits.groupby(["TargetBC", "k", "full", "cap", "u", "clone"]).size().rename("h").reset_index()
    den = ent.groupby(["TargetBC", "cap", "u", "clone"]).size().rename("e").reset_index()
    hidx = {kk: g for kk, g in hc.groupby(["TargetBC", "k", "full"])}
    didx = {kk: g for kk, g in den.groupby("TargetBC")}
    return P, hidx, didx


def run(km, kall, ent, info, N_override=None, hmult=1.0, fit_mask_fn=None):
    """Returns per-pair table with p, best p, call status, (optionally) fit."""
    P, Lc, Yc = pair_tables(km, ent)
    P, hidx, didx = eps_amb(P, kall, ent, info["tert"])
    key = ["clone", "TargetBC", "parent"]
    Lg = {kk: g for kk, g in Lc.groupby(key + ["k", "child"])}
    Yc["L"] = None
    Yg = {kk: g for kk, g in Yc.groupby(key + ["k", "child_x", "child_y"])}
    nC = ent.groupby(["clone", "TargetBC"]).size()
    hC = info["h"]                                    # dict (cap, clone) -> h
    rows, grp_store = [], {}
    for r in P.itertuples(index=False):
        Lt = Lg[(r.clone, r.TargetBC, r.parent, r.k, r.L)]
        cx, cy = sorted((r.L, r.S))
        Yt = Yg.get((r.clone, r.TargetBC, r.parent, r.k, cx, cy))
        g = Lt[["cap", "U", "n"]].copy()
        g = g.merge(Yt[["cap", "U", "y"]], on=["cap", "U"], how="left") if Yt is not None else g.assign(y=0)
        g["y"] = g["y"].fillna(0).astype(int)
        g["u"] = np.digitize(g["U"], info["tert"])
        hg = hidx.get((r.TargetBC, r.k, r.full)); dg = didx.get(r.TargetBC)
        sS = r.nS / nC.get((r.clone, r.TargetBC), r.nS)
        eps = []
        for cap, u in zip(g["cap"], g["u"]):
            hh = 0 if hg is None else hg.loc[(hg["cap"] == cap) & (hg["u"] == u) & (hg["clone"] != r.clone), "h"].sum()
            dd = 0 if dg is None else dg.loc[(dg["cap"] == cap) & (dg["u"] == u) & (dg["clone"] != r.clone), "e"].sum()
            eps.append((hh + 0.5) / (dd + 1) + hmult * hC.get((cap, r.clone), 0.0) * sS)
        g["eps"] = np.clip(eps, 1e-9, 1 - 1e-9)
        gg = g.groupby(["cap", "u"]).agg(n=("n", "sum"), eps=("eps", "first"))
        pmf = tail_p(list(zip(gg["n"].astype(int), gg["eps"])))
        Tobs = int(g["y"].sum())
        p = float(max(pmf[Tobs:].sum(), PFLOOR)) if Tobs < len(pmf) else PFLOOR
        lbest = float((gg["n"] * np.log10(gg["eps"])).sum())
        wc = g["U"] >= 10
        nwcL = int(g.loc[wc, "n"].sum()); ywc = int(g.loc[wc, "y"].sum())
        rows.append({"clone": r.clone, "TargetBC": r.TargetBC, "parent": r.parent, "k": r.k, "L": r.L, "S": r.S,
                     "nL": r.nL, "nS": r.nS, "T": Tobs, "p": p, "log10_best_p": lbest,
                     "psi_large": ywc / nwcL if nwcL else np.nan, "eps_median": float(np.median(g["eps"]))})
        grp_store[len(rows) - 1] = g
    R = pd.DataFrame(rows)
    N = len(R) if N_override is None else N_override
    R["called"] = R["p"] <= 1.0 / N
    R["status"] = np.where(R["called"], "called", np.where(R["log10_best_p"] <= np.log10(1.0 / N), "not_copy", "undetermined"))
    if fit_mask_fn is not None:
        R["theta"] = np.nan; R["phi"] = np.nan; R["LR"] = np.nan
        fitrows = np.where(fit_mask_fn(R))[0]
        for i in fitrows:
            th, ph, lr, _ = fit_copy(grp_store[i])
            R.loc[i, ["theta", "phi", "LR"]] = [th, ph, lr]
        R.attrs["groups"] = {i: grp_store[i] for i in fitrows}
    return R, N


def uniform_recipients(mols, ent, rng):
    """K5c' / K5a' corrected reference: each molecule is reassigned to a cell drawn uniformly (with replacement) from ALL cells
    of its capture evaluable on that tape (rows of ent), not only from cells that already held a second molecule."""
    pool = {k: g["CellID"].to_numpy() for k, g in ent.groupby(["cap", "TargetBC"])}
    new = mols["CellID"].to_numpy().copy()
    for (cap, z), idx in mols.groupby(["cap", "TargetBC"]).indices.items():
        cells = pool.get((cap, z))
        if cells is not None and len(cells):
            new[idx] = cells[rng.integers(len(cells), size=len(idx))]
    return new


def main(group):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    E = D.build_entries(group, t0)
    ent0, kept, Smol, clone = E["ent"], E["kept"], E["Smol"], E["clone"]
    # doublets (f' >= CUT), as src/31
    e0 = ent0.copy()
    e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    e0.loc[e0["clone"] == "__none__", "n_C"] = 0
    car = e0[(e0["n_C"] >= MINC) & e0["fork"].notna()]
    mode = (car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index()
            .sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"]))
    mode = mode[mode["k"] >= 3].rename(columns={"fork": "F0"})
    e0 = e0.merge(mode[["clone", "TargetBC", "F0"]], on=["clone", "TargetBC"], how="left")
    e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F0"])
    pc = e0.groupby("CellID").agg(n=("Y", "size"), yf=("foreign", "sum"))
    dbl = set(pc.index[(pc["yf"] / pc["n"]) >= CUT])
    cellcap = pd.Series(pc.index.str.split("-1_", n=1).str[1], index=pc.index)
    Hcap = cellcap[cellcap.index.isin(dbl)].value_counts() / cellcap.value_counts()
    ent = ent0[~ent0["CellID"].isin(dbl)].reset_index(drop=True)
    tert = np.quantile(ent["U"], [1 / 3, 2 / 3])
    ent["u"] = np.digitize(ent["U"], tert)
    ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size")
    ent.loc[ent["clone"] == "__none__", "n_C"] = 0
    # clone shares per capture and homotypic doublet rate h
    cells = ent.drop_duplicates("CellID")[["CellID", "clone", "cap"]]
    w = cells.groupby(["cap", "clone"]).size() / cells.groupby("cap").size()
    h = {}
    for cap, wc in w.groupby(level=0):
        wv = wc.droplevel(0)
        s2 = float((wv[wv.index != "__none__"] ** 2).sum())
        dcap = float(Hcap.get(cap, 0.0)) / max(1 - s2, 1e-6)
        for cl, ww in wv.items():
            h[(cap, cl)] = dcap * float(ww)
    info = {"tert": tert, "h": h}
    # molecules
    kall = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "d", "rank"]].merge(ent[EK + ["clone", "cap", "u", "U", "n_C"]], on=EK)
    Sk = Smol[kall["mid"].to_numpy()]
    for i in range(6):
        kall[f"S{i}"] = Sk[:, i]
    km = kall[(kall["n_C"] >= MINC) & (kall["clone"] != "__none__")].reset_index(drop=True)
    print(f"[input] {group}: {len(dbl):,} doublets; {len(km):,} eligible molecules; {time.time() - t0:.0f}s", flush=True)
    # K4 forks
    k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{group}.tsv.gz"), sep="\t", usecols=["clone", "TargetBC", "band", "F"],
                     keep_default_na=False)
    k4 = k4[k4["band"] == "high"].copy()
    f3 = k4["F"].str.split("|", expand=True)
    k4["k"] = f3[0].astype(int) + 1; k4["parent"] = f3[1]
    ab = f3[2].str.split("/", expand=True); k4["a"] = ab[0]; k4["b"] = ab[1]
    k4set = set(zip(k4["clone"], k4["TargetBC"], k4["k"], k4["parent"], k4["a"], k4["b"]))

    def fitmask(R):
        isk = np.array([(c, z, kk, p, *sorted((l, s))) in k4set for c, z, kk, p, l, s in
                        zip(R["clone"], R["TargetBC"], R["k"], R["parent"], R["L"], R["S"])])
        R["isK4"] = isk
        cont = (group == "Initial") & (R["psi_large"] >= 0.2) & (R["psi_large"] < 0.5)
        return (R["called"] | isk | cont).to_numpy()
    R, N = run(km, kall, ent, info, fit_mask_fn=fitmask)
    print(f"[observed] {len(R):,} pairs tested, {int(R['called'].sum()):,} called, {time.time() - t0:.0f}s", flush=True)
    # fit check (called pairs): observed vs predicted carriers by U bin
    ub = [2, 6, 10, 20, 10 ** 6]
    obs = np.zeros(4); pred = np.zeros(4)
    for i, g in R.attrs.get("groups", {}).items():
        if not R.loc[i, "called"] or np.isnan(R.loc[i, "theta"]):
            continue
        th = R.loc[i, "theta"]; j = int(np.argmin(np.abs(PH - R.loc[i, "phi"])))
        U = np.clip(g["U"].to_numpy(int), 0, UMAX)
        Pc = 1 - (1 - g["eps"].to_numpy()) * (1 - th * PI[U, j])
        b = np.clip(np.digitize(g["U"], ub) - 1, 0, 3)
        np.add.at(obs, b, g["y"].to_numpy()); np.add.at(pred, b, g["n"].to_numpy() * Pc)
    # h x 2 sensitivity (p only)
    R2, _ = run(km, kall, ent, info, N_override=N, hmult=2.0)
    lost = int((R["called"].to_numpy() & ~R2["called"].to_numpy()).sum()) if len(R2) == len(R) else None
    # shuffled negative control
    sh = kall.copy()
    nt = (sh["rank"] >= 1).to_numpy()
    sh.loc[nt, "CellID"] = uniform_recipients(sh[nt], ent, rng)          # K5c': uniform over all cells (re-proposal)
    attr = ent.drop_duplicates(EK).set_index(EK)
    sh = sh.drop(columns=["clone", "cap", "u", "U", "n_C"]).join(attr[["clone", "cap", "u", "U", "n_C"]], on=EK).dropna(subset=["clone"])
    shm = sh[(sh["n_C"] >= MINC) & (sh["clone"] != "__none__")].reset_index(drop=True)
    Rs, Ns = run(shm, sh, ent, info)
    print(f"[shuffled] {len(Rs):,} pairs, {int(Rs['called'].sum())} called, {time.time() - t0:.0f}s", flush=True)
    called = R[R["called"]]
    k4r = R[R["isK4"]]
    out = {"group": group, "pairs_tested": int(len(R)), "N": int(N),
           "status": R["status"].value_counts().to_dict(),
           "K4_high_forks": int(len(k4)), "K4_found": int(len(k4r)), "K4_called": int(k4r["called"].sum()),
           "K4_called_pct": float(100 * k4r["called"].sum() / max(len(k4), 1)),
           "shuffled_pairs": int(len(Rs)), "shuffled_called": int(Rs["called"].sum()),
           "calls_lost_h_x2": lost,
           "abandon": bool((k4r["called"].sum() < 0.8 * len(k4)) or (Rs["called"].sum() > 3)),
           "called": {"n": int(len(called)), "theta_median": float(called["theta"].median()) if len(called) else None,
                      "theta_iqr": [float(called["theta"].quantile(q)) for q in (0.25, 0.75)] if len(called) else None,
                      "phi_median": float(called["phi"].median()) if len(called) else None,
                      "theta_ge_0.8_pct": float(100 * (called["theta"] >= 0.8).mean()) if len(called) else None,
                      "by_level": called["k"].value_counts().sort_index().to_dict(),
                      "psi_large_median": float(called["psi_large"].median()) if len(called) else None},
           "not_called_psi_large_median": float(R.loc[~R["called"], "psi_large"].median()),
           "fit_check": {"U_bins": ["2-5", "6-9", "10-19", "20+"], "observed": obs.tolist(), "predicted": pred.round(2).tolist(),
                         "obs_over_pred": [float(o / p) if p > 0 else None for o, p in zip(obs, pred)]}}
    if group == "Initial":
        cont = R[(R["psi_large"] >= 0.2) & (R["psi_large"] < 0.5)]
        out["initial_continuum"] = {"pairs": int(len(cont)), "status": cont["status"].value_counts().to_dict(),
                                    "theta_median_called": float(cont.loc[cont["called"], "theta"].median()) if cont["called"].any() else None,
                                    "theta_median_all": float(cont["theta"].median())}
    lp = -np.log10(R["p"].clip(lower=PFLOOR))
    out["per_pair"] = {"neglog10p": lp.round(3).tolist(), "psi_large": R["psi_large"].round(4).replace({np.nan: None}).tolist(),
                       "isK4": R["isK4"].astype(bool).tolist(), "called": R["called"].astype(bool).tolist(),
                       "k": R["k"].tolist(), "theta": R["theta"].round(3).replace({np.nan: None}).tolist()}
    out["shuffled_neglog10p"] = (-np.log10(Rs["p"].clip(lower=PFLOOR))).round(3).tolist()
    out["runtime_s"] = time.time() - t0
    R.to_csv(os.path.join(RES, f"k5c_pairs_{group}.tsv.gz"), sep="\t", index=False)
    json.dump(out, open(os.path.join(RES, f"k5c_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("per_pair", "shuffled_neglog10p")}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
