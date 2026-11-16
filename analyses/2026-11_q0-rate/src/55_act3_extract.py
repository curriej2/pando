"""Q0 copies figure set, ACT III extraction (approved by Justin 2026-11-16; notes/q0_draft.md "PROPOSAL (2026-11-16): Copies figure set, ACT III").
Setting: ties 1/2, tau 0.05, w_min 2 (src/45 M_BASE).  Units are REBUILT from results/k6s_units_<arm>.tsv.gz (unit index, clone / tapes) with the
src/45 recipe and run through src/45 run_batch unchanged; nothing is re-sampled.

  python 55_act3_extract.py <arm>  -> results/act3_detail_<arm>.json (GITIGNORED: per-unit realism values + per-cell detail of the picked units)
                                      results/act3_gate_<arm>.json   (aggregate gate)
Realism (III-1c), K4-shaped scored transplants (host >= 20 cells, both recoveries >= 0.5): UMI share re-oriented to the MINORITY source (present in
fewer cells; ties -> host, as src/45's flip r) so it is defined like K4's phi_hat (copy B = present in fewer cells).  The recorded donor share is
recomputed and must equal the table (gate).
Example rules (fixed in the proposal; top 3 per arm stored, src/56 ranks across arms):
  C0 (added 2026-11-16, Justin): rule C restricted to units with no flips left after K6 (recorded fl1 = 0).
  C (mouse arms): K4-shaped, caught at base (exactly one dominant symbol kept), 30-80 cells in the unit; rank by |r - arm's K4 high-band median r|.
  G1 (mouse arms): no false conflict at base, 30-80 cells, >= 1 cell holding molecules through BOTH clones' symbols; rank by that count (desc),
     ties -> fewer cells.
  G2 (Subclone): false conflict at base; rank by unit cells (asc).
Gate (stop on failure): every rebuilt unit reproduces its table row exactly -- C: codet, umi_share, flip_r, e0, fl0, fl1, mc_all; G: L, e0, fg0, fg1,
lostc, conf -- at the base setting.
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
_spec = importlib.util.spec_from_file_location("k6s", os.path.join(HERE, "45_k6_synth.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
M = S.M
BASE = S.M_BASE
JB = S.ALL.index(BASE)
KEEP = ["CellID", "TargetBC", "clone", "d", "n_UMI", "key", "tup"] + S.SCOLS
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def labname(i):
    return LETTERS[i] if i < len(LETTERS) else f"{LETTERS[i // len(LETTERS) - 1]}{LETTERS[i % len(LETTERS)]}"


def close(a, b):
    if a is None or b is None or (isinstance(a, float) and np.isnan(a)) or (isinstance(b, float) and np.isnan(b)):
        return (a is None or np.isnan(a)) and (b is None or np.isnan(b))
    return bool(np.isclose(float(a), float(b), rtol=1e-9, atol=1e-12))


def main(group):
    t0 = time.time()
    km, elig, ndbl = M.load(group, t0)
    km["tup"] = [tuple(r[:d]) for r, d in zip(km[S.SCOLS].to_numpy(dtype=object), km["d"].to_numpy())]
    tops = km.loc[S.top_rows(km)]
    tgrp = tops.groupby(["clone", "TargetBC"]).indices
    grp = km.groupby(["clone", "TargetBC"]).indices
    clone_caps = km.drop_duplicates(["clone", "cap", "CellID"]).groupby("clone")["cap"].apply(set).to_dict()

    def tops_of(c, z, Sx=None):
        ix = tgrp.get((c, z))
        if ix is None:
            return []
        t = tops.iloc[ix]
        if Sx is not None:
            t = t[t["cap"].isin(Sx)]
        return list(t["tup"])

    U = pd.read_csv(os.path.join(RES, f"k6s_units_{group}.tsv.gz"), sep="\t", low_memory=False)
    U["scored"] = U["scored"].astype(str).eq("True")
    for c in (f"k1_{JB}", f"k2_{JB}", f"conf_{JB}"):
        U[c] = U[c].astype(str).eq("True")
    k4 = pd.read_csv(os.path.join(RES, f"k4_pairs_{group}.tsv.gz"), sep="\t")
    k4h = k4[k4["band"] == "high"]
    med_r = float(k4h["r"].median()) if len(k4h) else np.nan
    print(f"[load] {len(U):,} units; K4 high band {len(k4h)} pairs, median r {med_r:.3f}; {time.time() - t0:.0f}s", flush=True)

    def c_frame(u, r):
        h = km.iloc[grp[(r["clone"], r["z"])]][KEEP].assign(src=0)
        dn = km.iloc[grp[(r["clone"], r["zp"])]][KEEP].assign(src=1, TargetBC=r["z"])
        f_ = pd.concat([h, dn], ignore_index=True)
        f_["clone"] = f"C{u}"; f_["CellID"] = f"{u}|" + f_["CellID"]
        return f_, S.dominant(tops_of(r["clone"], r["z"])), S.dominant(tops_of(r["clone"], r["zp"]))

    def g_frame(u, r):
        Sx = clone_caps[r["A"]] & clone_caps[r["B"]]
        A_ = km.iloc[grp[(r["A"], r["z"])]]; B_ = km.iloc[grp[(r["B"], r["z"])]]
        A_ = A_[A_["cap"].isin(Sx)]; B_ = B_[B_["cap"].isin(Sx)]
        f_ = pd.concat([A_[KEEP].assign(truth=0), B_[KEEP].assign(truth=1)], ignore_index=True)
        f_["clone"] = f"G{u}"; f_["CellID"] = f"{u}|" + f_["CellID"]
        return f_, S.dominant(tops_of(r["A"], r["z"], Sx)), S.dominant(tops_of(r["B"], r["z"], Sx))

    def c_realism(f_):
        pc = f_.assign(hh=f_["src"] == 0, hd=f_["src"] == 1).groupby("CellID")[["hh", "hd"]].any()
        co = pc.index[pc["hh"] & pc["hd"]]
        either = int((pc["hh"] | pc["hd"]).sum())
        fc = f_[f_["CellID"].isin(co)]
        ushare = float(fc.loc[fc["src"] == 1, "n_UMI"].sum() / fc["n_UMI"].sum()) if len(fc) else np.nan
        nh, nd_ = int(pc["hh"].sum()), int(pc["hd"].sum())
        minor = 1 if nd_ < nh else 0
        tp = f_.loc[S.top_rows(f_)]
        r = float((tp["src"] == minor).mean()) if len(tp) else np.nan
        mshare = ushare if minor == 1 else (1 - ushare if not np.isnan(ushare) else np.nan)
        return {"codet": len(co) / max(either, 1), "umi_share": ushare, "flip_r": r, "minor_share": mshare, "cells": either}

    out = {"group": group, "k4_high_median_r": med_r}
    gates = []
    # ---------------- realism + C candidates (K4-shaped scored transplants)
    C = U[(U["test"] == "C") & U["scored"]]
    Ck = C[(C["host_n"] >= 20) & (C["host_rec"] >= 0.5) & (C["donor_rec"] >= 0.5)]
    real, ccand, c0cand = [], [], []
    for _, r in Ck.iterrows():
        u = int(r["unit"])
        f_, _, _ = c_frame(u, r)
        q = c_realism(f_)
        ok = close(q["codet"], r["codet"]) and close(q["umi_share"], r["umi_share"]) and close(q["flip_r"], r["flip_r"])
        if not ok:
            gates.append({"what": "realism", "unit": u, "PASS": False, "mine": q, "table": [r["codet"], r["umi_share"], r["flip_r"]]})
        real.append({"minor_share": q["minor_share"], "donor_share": q["umi_share"], "flip_r": q["flip_r"], "codet": q["codet"]})
        if group.startswith("Mouse") and r[f"k1_{JB}"] != r[f"k2_{JB}"] and 30 <= q["cells"] <= 80:
            ccand.append((abs(r["flip_r"] - med_r), u, q["cells"]))
            if int(r[f"fl1_{JB}"]) == 0:                    # C0 (Justin 2026-11-16): same rule, no flips left after K6
                c0cand.append((abs(r["flip_r"] - med_r), u, q["cells"]))
    nfail = sum(not g["PASS"] for g in gates)
    gates.append({"what": "realism_all", "units": len(Ck), "failures": nfail, "PASS": nfail == 0})
    out["realism"] = real
    out["realism_recorded_median_donor_share"] = float(Ck["umi_share"].median()) if len(Ck) else None
    out["realism_recorded_median_flip_r"] = float(Ck["flip_r"].median()) if len(Ck) else None
    print(f"[realism] {len(Ck)} K4-shaped transplants rebuilt, {nfail} gate failures; C candidates {len(ccand)}; {time.time() - t0:.0f}s", flush=True)
    picks = [("C", u, rank + 1, {"dist_r": d, "cells": n}) for rank, (d, u, n) in enumerate(sorted(ccand)[:3])]
    picks += [("C0", u, rank + 1, {"dist_r": d, "cells": n}) for rank, (d, u, n) in enumerate(sorted(c0cand)[:3])]

    # ---------------- G candidates
    G = U[(U["test"] == "G") & U["scored"]].copy()
    G["cells"] = G["nA"] + G["nB"]
    if group.startswith("Mouse"):
        g1 = []
        for _, r in G[(~G[f"conf_{JB}"]) & G["cells"].between(30, 80)].iterrows():
            u = int(r["unit"])
            f_, Ha, Hb = g_frame(u, r)
            L = int(r["L"])
            ta = np.array([t[:L] == Ha[:L] for t in f_["tup"]]); tb = np.array([t[:L] == Hb[:L] for t in f_["tup"]])
            cross = len(set(f_["CellID"][ta]) & set(f_["CellID"][tb]))
            if cross >= 1:
                g1.append((-cross, int(r["cells"]), u, cross))
        picks += [("G1", u, rank + 1, {"cross_cells": cr, "cells": n}) for rank, (_, n, u, cr) in enumerate(sorted(g1)[:3])]
        print(f"[G1] {len(g1)} candidates; {time.time() - t0:.0f}s", flush=True)
    if group == "Subclone":
        g2 = G[G[f"conf_{JB}"]].sort_values(["cells", "unit"]).head(3)
        picks += [("G2", int(r["unit"]), rank + 1, {"cells": int(r["cells"])}) for rank, (_, r) in enumerate(g2.iterrows())]

    # ---------------- run the picked units through production K6 and score them exactly as src/45
    details = []
    if picks:
        frames, meta = {}, {}
        for kind, u, rank, info in picks:
            r = U[U["unit"] == u].iloc[0]
            f_, H1, H2 = (c_frame if kind in ("C", "C0") else g_frame)(u, r)
            frames[u] = f_; meta[u] = (kind, rank, info, r, H1, H2)
        B = pd.concat([frames[u].assign(unit=u) for u in frames], ignore_index=True)
        R = S.run_batch(B, sets=[BASE])
        N, Bt, P, _ = M.build_tree(B)
        assert len(Bt) == len(R["bn"]) and (Bt["n"].to_numpy() == R["bn"]).all() and (Bt["node"].to_numpy() == R["bnode"]).all()
        conf, selb, rep, surv = R["res"][BASE]
        eid, base, Bm = R["eid"], R["base"], R["Bm"]
        eu = B["unit"].to_numpy()[R["ent_first"]]
        ent_idx = pd.Series(np.arange(R["n_ent"])).groupby(eu).indices
        tupc = B["tup"].to_numpy()
        src = B["src"].to_numpy() if "src" in B else None
        truth = B["truth"].to_numpy() if "truth" in B else None
        cellv = B["CellID"].to_numpy()
        for u in frames:
            kind, rank, info, r, H1, H2 = meta[u]
            L = S.first_diff(H1, H2)
            isC = kind in ("C", "C0")
            loc = S.locate(R, f"{'C' if isC else 'G'}{u}", r["z"], H1, H2, L)
            b1, b2, pi = loc
            ents = ent_idx[u]
            base_r, rr = base[ents], rep[ents]
            has0, has1 = base_r >= 0, rr >= 0
            rows_u = np.flatnonzero(B["unit"].to_numpy() == u)
            f1r = np.zeros(len(B), bool); f2r = np.zeros(len(B), bool)
            f1r[rows_u] = [t[:L] == H1[:L] for t in tupc[rows_u]]; f2r[rows_u] = [t[:L] == H2[:L] for t in tupc[rows_u]]
            b0s, r0s = np.where(has0, base_r, 0), np.where(has1, rr, 0)
            cf = bool(conf[pi]) if pi is not None else False
            k1, k2 = bool(selb[b1]), bool(selb[b2])
            sc = {"L": L, "e0": int(has0.sum()), "conf": cf, "k1": k1, "k2": k2}
            status0, status1 = np.array(["correct"] * len(ents), dtype=object), np.array(["correct"] * len(ents), dtype=object)
            if isC:
                bsrc = np.where(has0, src[b0s], -1); asrc = np.where(has1, src[r0s], -1)
                n_h, n_d = int((bsrc == 0).sum()), int((bsrc == 1).sum())
                a0, a1 = int((asrc == 0).sum()), int((asrc == 1).sum())
                min0 = 0 if n_h < n_d else 1; min1 = 0 if a0 < a1 else 1
                sc.update({"fl0": min(n_h, n_d), "fl1": min(a0, a1), "mc_all": int((has0 & ~has1).sum())})
                status0[bsrc == min0] = "flipped"; status1[(asrc == min1) & has1] = "flipped"
                own0, own1 = bsrc, asrc
                tab = {"fl0": r["fl0"], "fl1": r[f"fl1_{JB}"], "mc_all": r[f"mc_all_{JB}"], "e0": r["e0"]}
            else:
                tr_e = truth[R["ent_first"][ents]]
                thruA, thruB = has0 & f1r[b0s], has0 & f2r[b0s]
                tA, tB = has1 & f1r[r0s], has1 & f2r[r0s]
                fl0m = (thruA & (tr_e == 1)) | (thruB & (tr_e == 0)); fl1m = (tA & (tr_e == 1)) | (tB & (tr_e == 0))
                lostm = np.zeros(len(ents), bool)
                for keep_, thr, owner in ((k1, thruA, 0), (k2, thruB, 1)):
                    if not keep_:
                        lostm |= (tr_e == owner) & thr & (rr != base_r)
                if not cf:
                    lostm[:] = False
                sc.update({"fg0": int(fl0m.sum()), "fg1": int(fl1m.sum()), "lostc": int(lostm.sum())})
                status0[fl0m] = "flipped"; status1[fl1m] = "flipped"; status1[lostm & ~fl1m] = "lost"
                own0 = np.where(thruA, 0, np.where(thruB, 1, -1)); own1 = np.where(tA, 0, np.where(tB, 1, -1))
                tab = {"L": r["L"], "fg0": r["fg0"], "fg1": r[f"fg1_{JB}"], "lostc": r[f"lostc_{JB}"], "e0": r["e0"], "conf": r[f"conf_{JB}"]}
            status1[has0 & ~has1] = "missing"
            ok = all(close(float(sc[k]), float(v)) for k, v in tab.items())
            gates.append({"what": kind, "rank": rank, "PASS": bool(ok), "mine": {k: sc[k] for k in tab}, "table": {k: (bool(v) if k == "conf" else float(v)) for k, v in tab.items()}})
            # node detail at the divergence node
            nd = int(R["bnode"][b1])
            br = Bt[Bt["node"] == nd].sort_values(["n", "U"], ascending=False)
            lab = {b: labname(i) for i, b in enumerate(br["bid"])}
            comp = {}
            lab_src = src if isC else truth
            for b in br["bid"]:
                mk = Bm[:, L - 1] == b
                comp[lab[b]] = float(np.mean(lab_src[mk])) if mk.any() else np.nan     # share of the branch's molecules from source / clone 1
            rows_n = np.flatnonzero(np.isin(Bm[:, L - 1], br["bid"].to_numpy()))
            Ut = pd.DataFrame({"cell": cellv[rows_n], "b": Bm[rows_n, L - 1], "u": B["n_UMI"].to_numpy()[rows_n]}).groupby(["cell", "b"])["u"].sum()
            Ud = {}
            for (c, b), v in Ut.items():
                Ud.setdefault(c, {})[lab[b]] = float(v)

            def br_of(row):
                if row < 0:
                    return "missing"
                b = Bm[row, L - 1]
                return lab.get(b, "elsewhere") if b >= 0 else "elsewhere"
            cells = []
            for i, e in enumerate(ents):
                c = cellv[R["ent_first"][e]]
                cells.append({"U": Ud.get(c, {}), "before": br_of(base_r[i]), "after": br_of(rr[i]), "own0": int(own0[i]), "own1": int(own1[i]),
                              "status0": status0[i], "status1": status1[i],
                              "truth": int(truth[R["ent_first"][e]]) if not isC else -1})
            pairs = []
            for i in np.flatnonzero(P["node"].to_numpy() == nd):
                x, y = int(P["bid_x"].iloc[i]), int(P["bid_y"].iloc[i])
                nx, ny = int(P["n_x"].iloc[i]), int(P["n_y"].iloc[i])
                gx, gy, t = float(P["gx"].iloc[i]), float(P["gy"].iloc[i]), float(P["t"].iloc[i])
                pairs.append({"x": lab[x], "y": lab[y], "m": int(P["m"].iloc[i]), "w_y_over_x": gy + 0.5 * t, "p_y_over_x": (gy + 0.5 * t) / nx,
                              "w_x_over_y": gx + 0.5 * t, "p_x_over_y": (gx + 0.5 * t) / ny, "conf": bool(conf[i])})
            details.append({"kind": kind, "rank": rank, "arm": group, "info": info, "score": sc, "L": L, "sym1": lab[b1], "sym2": lab[b2],
                            "branches": [{"lab": lab[b], "n": int(n), "U": int(uu), "kept": bool(selb[b]), "share1": comp[lab[b]]}
                                         for b, n, uu in zip(br["bid"], br["n"], br["U"])],
                            "pairs": pairs, "cells": cells,
                            "unit_stats": {k: (float(r[k]) if k in r and not pd.isna(r[k]) else None)
                                           for k in ("codet", "umi_share", "flip_r", "host_n", "host_rec", "donor_rec", "nA", "nB", "agree", "abA", "abB")}})
    out["examples"] = details
    json.dump(out, open(os.path.join(RES, f"act3_detail_{group}.json"), "w"), indent=1, default=float)
    g = {"group": group, "gates": gates, "ALL_PASS": all(x["PASS"] for x in gates), "n_examples": len(details), "runtime_s": time.time() - t0}
    json.dump(g, open(os.path.join(RES, f"act3_gate_{group}.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in g.items() if k != "gates"}), json.dumps([x for x in gates if x["what"] != "realism"], default=float))
    if not g["ALL_PASS"]:
        raise SystemExit("GATE FAILED: rebuilt units differ from k6s_units -- stop")


if __name__ == "__main__":
    main(sys.argv[1])
