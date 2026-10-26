#!/usr/bin/env python3
r"""
11_split_information.py -- where does a split's order information come from? (Justin's go 2026-10-26, both splits + a search.)

For a split (node v of the TRUE tree; groups X, Y = v's children, Z = v's sister) build the three trees that differ only in which
pair joins at v, with both internal nodes at their TRUE times, and evaluate the engine's exact per-tape log-likelihood l_z (nats)
for all k tapes at the simulation's TRUE parameters: r_z, Lam_T, clock shape, xi, Gamma_T and silencing shape, and the true
technical dropout pi_cz = sigma(alpha_c + beta_z) regenerated from the simulator's seeds (checked identical to the stored data).
    dl_z(alt) = l_z(true order) - l_z(alt order)           (> 0 favours the truth; 0 = no information)
Tapes are classed by what the data show, so the sums say where the information lives:
    edit     a visible shared defining edit on any pairing (09's S > 0, observed group readings)
    missing  not 'edit', and some group has NO read cell on the tape (a whole group missing: silencing, or dropout by chance)
    other    the rest (depth / timing: what each group wrote on its own branch, partial missingness)
Ground truth from the regenerated simulation: tapes silenced ON the inner branch (silenced at v, not at its parent) -- missing
in every cell of X and Y while Z can be read: the dropout analogue of a shared edit.
Branch-length what-if (tape with the visible edit, if any): dl_z with v moved so the inner branch is 0.5 / 1 / 2 / 5 / 10 x its
true length (parent fixed; capped below the parent's other constraints) -- Justin's short-branch interpretation.

  decompose CLONE NODE       one split
  search                     the dropout/silencing example: converged n <= 210 clones; groups >= 3 cells; < 20% "other";
                             NO visible defining edit on any pairing; >= 1 tape silenced on the inner branch (truth); most
                             such tapes, ties by posterior on the true order. Then `decompose` on it.
Writes results/split_information.json (merged by key).
⚠ 2026-10-26: `decompose` at FIXED true node heights is biased toward the true order (the heights fit the true tree by
construction; the low split gets +1.0/+1.6 nats from timing tapes while its posterior is ~1/3 each). Its numbers are not to be
quoted as "where the posterior's information comes from"; a per-order height refit is re-proposed. The branch-length what-if
(tape 30 only, same tree heights in both orders) is unaffected in direction.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUTF = ROOT / "results" / "split_information.json"


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


O = load("ours", HERE / "04_ours.py")
SH = load("showcase", HERE / "09_showcase.py")
T, eng, jnp, SIMMOD = O.T, O.eng, O.jnp, O.SIMMOD


def regenerate(clone):
    """Re-run the simulator for `clone`; capture true technical dropout (alpha_c, beta_z) and silencing at every node."""
    rows = SIMMOD.grid()
    idx = int(clone[1:])
    row = dict(rows[idx], clone=clone)
    cap = {}
    tm, si = SIMMOD.dl.technical_mask, SIMMOD.sl.silence

    def spy_tm(md, beta, s_alpha):
        cap.update(a=np.array(md["a"]), beta=np.array(beta), s_alpha=float(s_alpha))
        res = tm(md, beta, s_alpha)
        cap["X"] = np.array(res[0])
        return res

    def spy_si(*a, **k):
        so = si(*a, **k)
        cap["H"] = np.array(so["H"])
        return so
    SIMMOD.dl.technical_mask, SIMMOD.sl.silence = spy_tm, spy_si
    try:
        arr, meta = SIMMOD.simulate(row, idx)
    finally:
        SIMMOD.dl.technical_mask, SIMMOD.sl.silence = tm, si
    stored = dict(np.load(ROOT / "results" / "sims" / f"{clone}.npz"))
    ok = all(np.array_equal(arr[k], stored[k]) for k in ("parent", "detected", "sym", "D", "Y"))
    return dict(alpha=cap["s_alpha"] * cap["a"], beta=cap["beta"], H=cap["H"], X=cap["X"], identical=bool(ok),
                filtered=int(meta["cells_filtered"]))


class Setup:
    def __init__(self, clone):
        self.clone = clone
        self.meta = json.loads((ROOT / "results" / "sims" / f"{clone}.json").read_text())
        model, arr, _ = O.build(clone)
        self.B, self.arr, self.n = model.B, arr, self.meta["n"]
        self.truth = regenerate(clone)
        assert self.truth["identical"] and self.truth["filtered"] == 0, f"{clone}: regeneration differs or cells were filtered"
        k = arr["D"].shape[1]
        m = self.meta
        self.prm = dict(Lam_T=jnp.asarray(m["Lam_T"]), r=jnp.asarray(m["tape_r"], float),
                        rate_levels=jnp.asarray(m["rate_levels"], float), logxi=self.B["fixed"]["logxi"],
                        Gam_T=jnp.asarray(-np.log(1 - m["Hbar"])), sil_levels=self.B["fixed"]["sil_levels"],
                        alpha=jnp.asarray(self.truth["alpha"]), beta=jnp.asarray(self.truth["beta"]), m=jnp.ones(2 * self.n - 1))
        self.P0 = arr["parent"].astype(np.int64)
        self.h0 = 1 - arr["t"]
        self.kids = T.children_of(self.P0)
        self.D, self.sym, self.Y = arr["D"].astype(int), arr["sym"].astype(int), arr["Y"].astype(bool)
        self.k = k

    def ll(self, parent, h):
        data = T.prepare_ordered(parent, self.n, self.D, self.sym, self.Y, 6, h)
        return np.asarray(self.B["ll_const"](jnp.asarray(1 - h), self.prm, data))

    def orders(self, v):
        """parent arrays of the true tree and the two alternatives (same node ids and heights)"""
        p = self.P0
        pv = p[v]
        x, y = self.kids[v]
        zs = next(c for c in self.kids[pv] if c != v)
        out = {"XY": p.copy()}
        a = p.copy()
        a[y], a[zs] = pv, v                                     # (X, Z) join at v, Y joins at pv
        out["XZ"] = a
        b = p.copy()
        b[x], b[zs] = pv, v                                     # (Y, Z) join at v, X joins at pv
        out["YZ"] = b
        return out, (x, y, zs)


def decompose(clone, node, tag):
    st = Setup(clone)
    n, k = st.n, st.k
    trees, (x, y, zs) = st.orders(node)
    lz = {key: st.ll(p_, st.h0) for key, p_ in trees.items()}
    # tape classes from the observed group readings
    Ro, _ = SH.node_readings(st.P0, n, st.sym, st.D, st.Y)
    m0 = SH.masks(st.P0, st.h0, n)
    edit_tapes = set()
    for a, b, c in ((x, y, zs), (x, zs, y), (y, zs, x)):
        edit_tapes |= set(SH.shared(Ro[a], Ro[b], Ro[c])[1])
    reads = {}
    for name, g in (("1", x), ("2", y), ("3", zs)):
        cells = [c for c in range(n) if m0[g] >> c & 1]
        reads[name] = st.Y[cells].sum(0), len(cells)
    whole_missing = {z for z in range(k) if any(reads[g][0][z] == 0 for g in reads)}
    cls = np.array(["edit" if z in edit_tapes else "missing" if z in whole_missing else "other" for z in range(k)])
    H = st.truth["H"]
    pv = st.P0[node]
    sil_inner = [int(z) for z in range(k) if H[node, z] and not H[pv, z]]
    out = dict(clone=clone, node=int(node), groups=[reads[g][1] for g in ("1", "2", "3")],
               inner_hours=float(45 * 24 * (st.h0[pv] - st.h0[node])), tapes_silenced_on_inner_branch=[z + 1 for z in sil_inner],
               regenerated_identical=st.truth["identical"], alts={})
    for alt in ("XZ", "YZ"):
        d = lz["XY"] - lz[alt]
        out["alts"][alt] = dict(total=float(d.sum()), by_class={c: float(d[cls == c].sum()) for c in ("edit", "missing", "other")},
                                on_silenced_inner=float(d[sil_inner].sum()) if sil_inner else 0.0,
                                top=[dict(tape=int(z + 1), dl=float(d[z]), cls=str(cls[z]),
                                          read=[f"{int(reads[g][0][z])}/{reads[g][1]}" for g in ("1", "2", "3")],
                                          silenced_inner=bool(z in sil_inner))
                                     for z in np.argsort(-np.abs(d))[:8]])
    out["class_counts"] = {c: int((cls == c).sum()) for c in ("edit", "missing", "other")}
    # branch-length what-if on the visible-edit tape(s)
    if edit_tapes:
        whatif = {}
        hp = st.h0[pv]
        kids_v = st.kids[node]
        floor = max(st.h0[c] for c in kids_v)
        for mult in (0.5, 1, 2, 5, 10):
            L0 = hp - st.h0[node]
            hv = hp - mult * L0
            if hv <= floor:
                continue
            h = st.h0.copy()
            h[node] = hv
            res = {}
            for alt in ("XZ", "YZ"):
                ta = trees[alt]
                va = node                                        # in the alternative, node `node` joins the other pair
                h2 = h.copy()
                hv2 = max(hv, max(st.h0[c] for c in range(len(ta)) if ta[c] == va) + 1e-9)
                h2[va] = hv2
                d = st.ll(trees["XY"], h) - st.ll(ta, h2)
                res[alt] = {f"tape{z + 1}": float(d[z]) for z in sorted(edit_tapes)}
            whatif[f"x{mult:g}"] = dict(inner_hours=float(45 * 24 * mult * L0), dl=res)
        out["branch_whatif"] = whatif
    allr = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    allr[tag] = out
    OUTF.write_text(json.dumps(allr, indent=1))
    print(json.dumps(out, indent=1))
    return out


def search():
    rows_all = []
    for c in SH.MID_SEARCH:
        try:
            st_truth = regenerate(c)
        except Exception as e:                                   # noqa: BLE001
            print(c, "regeneration failed:", e, flush=True)
            continue
        if not st_truth["identical"] or st_truth["filtered"]:
            print(c, "skipped (regeneration differs or cells filtered)", flush=True)
            continue
        tab = SH.split_table(c)
        meta, arr = SH.truth(c)
        P0 = arr["parent"].astype(np.int64)
        H = st_truth["H"]
        for r in tab["rows"]:
            v = r["node"]
            if min(r["sizes"]) < 3 or r["orders"].get("other", 0) >= 0.2:
                continue
            if any(r["S"][kk][0] for kk in ("o_XY", "o_XZ", "o_YZ")):
                continue
            nsil = int(np.sum(H[v] & ~H[P0[v]]))
            if nsil:
                rows_all.append(dict(clone=c, node=v, sizes=r["sizes"], silenced_inner=nsil, p_true=r["orders"].get("XY", 0),
                                     orders=r["orders"], inner_hours=24 * r["branch_days"]))
        print(c, "candidates so far", len(rows_all), flush=True)
    rows_all.sort(key=lambda r: (-r["silenced_inner"], -r["p_true"]))
    allr = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    allr["search"] = dict(rule="groups >= 3; other < 0.2; no visible defining edit on any pairing; >= 1 tape silenced on the "
                               "inner branch (truth); most such tapes, ties by posterior on the true order",
                          candidates=rows_all)
    OUTF.write_text(json.dumps(allr, indent=1))
    for r in rows_all[:15]:
        print(r)
    return rows_all


# ---------------------------------------------------------------------------------------------------------------
# Proposal 3 (Justin's go 2026-10-26): silencing in action, measured by removing it
# ---------------------------------------------------------------------------------------------------------------
SIL_DIR = ROOT / "results" / "silencing"


def silencing(clone, per_chain=500):
    """Candidates: groups >= 3, other < 0.2, >= 2 tapes silenced on the inner branch (truth), posterior on the true order in
    [0.40, 0.98]. For each: P(true order) on the actual data, and re-weighted to (cf_missing) those tapes missing in every cell of
    the three groups, and (cf_restored) the silenced cells' reads restored from their true tapes (technical dropout as it was)."""
    st = Setup(clone)
    n, H, Xtech = st.n, st.truth["H"], st.truth["X"]
    tab = SH.split_table(clone)
    m0 = SH.masks(st.P0, st.h0, n)
    cands = []
    for r in tab["rows"]:
        v = r["node"]
        pv = st.P0[v]
        sil = [int(z) for z in np.nonzero(H[v] & ~H[pv])[0]]
        if min(r["sizes"]) >= 3 and r["orders"].get("other", 0) < 0.2 and len(sil) >= 2 and 0.40 <= r["orders"].get("XY", 0) <= 0.98:
            x, y, zs = r["groups"]
            cands.append(dict(node=v, groups=[x, y, zs], sizes=r["sizes"], tapes=sil, p_table=r["orders"].get("XY", 0),
                              visible_shared=[r["S"][k][0] for k in ("o_XY", "o_XZ", "o_YZ")], inner_hours=24 * r["branch_days"]))
    out = dict(clone=clone, candidates=[])
    if not cands:
        SIL_DIR.mkdir(parents=True, exist_ok=True)
        (SIL_DIR / f"{clone}.json").write_text(json.dumps(out, indent=1))
        print(clone, "no candidates")
        return
    # stacked columns: (candidate, tape, version) with version 0 actual, 1 cf_missing, 2 cf_restored
    cols = []
    for ci, c in enumerate(cands):
        X, Y, Z = (m0[g] for g in c["groups"])
        cells3 = [i for i in range(n) if (X | Y | Z) >> i & 1]
        for z in c["tapes"]:
            for ver in range(3):
                cols.append((ci, z, ver, cells3))
    L = len(cols)
    Dv = np.stack([st.D[:, z] for _, z, _, _ in cols], 1)
    Sv = np.stack([st.sym[:, z, :] for _, z, _, _ in cols], 1)
    Yv = np.stack([st.Y[:, z] for _, z, _, _ in cols], 1).copy()
    for j, (_, z, ver, cells3) in enumerate(cols):
        if ver == 1:
            Yv[cells3, j] = False
        elif ver == 2:
            for i in cells3:
                if H[i, z]:
                    Yv[i, j] = (not Xtech[i, z]) and st.D[i, z] >= 1
    prm = dict(st.prm)
    zs_ = np.array([z for _, z, _, _ in cols])
    prm["r"] = jnp.asarray(np.asarray(st.meta["tape_r"])[zs_])
    prm["beta"] = jnp.asarray(st.truth["beta"][zs_])
    lab = [[] for _ in cands]
    lls = []
    for f in sorted((ROOT / "results" / "ours").glob(f"{clone}_ch[0-3].npz")):
        with np.load(f) as zf:
            Pz, Hz = zf["parent"], zf["h"]
        idx = np.arange(len(Pz) // 2, len(Pz))
        idx = idx[np.linspace(0, len(idx) - 1, min(per_chain, len(idx))).round().astype(int)]
        for i in idx:
            p = Pz[i].astype(np.int64)
            h = SH.full_h(Hz[i], n)
            stt = set(SH.masks(p, h, n))
            for ci, c in enumerate(cands):
                X, Y, Z = (m0[g] for g in c["groups"])
                if X in stt and Y in stt and Z in stt:
                    lab[ci].append("XY" if X | Y in stt else "XZ" if X | Z in stt else "YZ" if Y | Z in stt else "other")
                else:
                    lab[ci].append("other")
            data = T.prepare_ordered(p, n, Dv, Sv, Yv, 6, h)
            lls.append(np.asarray(st.B["ll_const"](jnp.asarray(1 - h), prm, data)))
    lls = np.array(lls)                                          # (draws, L)
    for ci, c in enumerate(cands):
        o = np.array(lab[ci])
        res = {}
        for ver, name in ((0, "actual"), (1, "cf_missing"), (2, "cf_restored")):
            js0 = [j for j, (cj, _, vv, _) in enumerate(cols) if cj == ci and vv == 0]
            js = [j for j, (cj, _, vv, _) in enumerate(cols) if cj == ci and vv == ver]
            lw = lls[:, js].sum(1) - lls[:, js0].sum(1)
            w = np.exp(lw - lw.max())
            res[name] = dict(P={k: float(w[o == k].sum() / w.sum()) for k in ("XY", "XZ", "YZ", "other")},
                             ess=float(w.sum() ** 2 / (w ** 2).sum()))
        c.update(draws=int(len(o)), result=res, tapes=[z + 1 for z in c["tapes"]],
                 drop_missing=res["actual"]["P"]["XY"] - res["cf_missing"]["P"]["XY"],
                 drop_restored=res["actual"]["P"]["XY"] - res["cf_restored"]["P"]["XY"])
        print(clone, c["node"], c["sizes"], "tapes", c["tapes"], "P true", round(res["actual"]["P"]["XY"], 3), "cf_missing",
              round(res["cf_missing"]["P"]["XY"], 3), "cf_restored", round(res["cf_restored"]["P"]["XY"], 3),
              "ESS", round(res["cf_missing"]["ess"]), round(res["cf_restored"]["ess"]), "visible shared", c["visible_shared"], flush=True)
    out["candidates"] = cands
    SIL_DIR.mkdir(parents=True, exist_ok=True)
    (SIL_DIR / f"{clone}.json").write_text(json.dumps(out, indent=1, default=float))


# ---------------------------------------------------------------------------------------------------------------
# Proposal 4 (Justin's go 2026-10-26): ADD shared silencing to the low split, where no edits decide the order
# ---------------------------------------------------------------------------------------------------------------
ADD_J, ADD_REPS = (1, 2, 3, 5), 20


def addsil(clone="S0603", node=301, per_chain=1000):
    """Per draw, per candidate tape z (read in >= 1 cell of each group): l_z on the actual data and with z missing in EVERY cell
    of groups 1 and 2 (what a silencing event on the inner branch leaves; group 3 untouched). Tapes are independent given the
    tree, so any set of j tapes is a sum. Saves the (draws, tapes, 2) array and the draws' order labels."""
    st = Setup(clone)
    n = st.n
    m0 = SH.masks(st.P0, st.h0, n)
    kids = st.kids
    x, y = kids[node]
    zs = next(c for c in kids[st.P0[node]] if c != node)
    X, Y, Z = m0[x], m0[y], m0[zs]
    g = [[i for i in range(n) if M >> i & 1] for M in (X, Y, Z)]
    cand = [z for z in range(st.k) if all(st.Y[cells, z].any() for cells in g)]
    L = 2 * len(cand)
    Dv = np.concatenate([st.D[:, cand]] * 2, 1)
    Sv = np.concatenate([st.sym[:, cand, :]] * 2, 1)
    Yv = np.concatenate([st.Y[:, cand]] * 2, 1).copy()
    Yv[np.ix_(g[0] + g[1], np.arange(len(cand), L))] = False
    prm = dict(st.prm)
    zz = np.array(cand * 2)
    prm["r"] = jnp.asarray(np.asarray(st.meta["tape_r"])[zz])
    prm["beta"] = jnp.asarray(st.truth["beta"][zz])
    lab, lls = [], []
    for f in sorted((ROOT / "results" / "ours").glob(f"{clone}_ch[0-3].npz")):
        with np.load(f) as zf:
            Pz, Hz = zf["parent"], zf["h"]
        idx = np.arange(len(Pz) // 2, len(Pz))
        idx = idx[np.linspace(0, len(idx) - 1, min(per_chain, len(idx))).round().astype(int)]
        for i in idx:
            p = Pz[i].astype(np.int64)
            h = SH.full_h(Hz[i], n)
            stt = set(SH.masks(p, h, n))
            lab.append("XY" if X | Y in stt else "XZ" if X | Z in stt else "YZ" if Y | Z in stt else "other")
            data = T.prepare_ordered(p, n, Dv, Sv, Yv, 6, h)
            lls.append(np.asarray(st.B["ll_const"](jnp.asarray(1 - h), prm, data)))
    ll = np.array(lls).reshape(len(lls), 2, len(cand)).transpose(0, 2, 1)
    np.savez_compressed(ROOT / "results" / f"addsil_{clone}_{node}.npz", ll=ll.astype(np.float64), lab=np.array(lab),
                        tapes=np.array(cand) + 1, sizes=np.array([len(c) for c in g]))
    print(clone, node, "draws", len(lab), "candidate tapes", len(cand), flush=True)


def addsil_report(clone="S0603", node=301):
    z = np.load(ROOT / "results" / f"addsil_{clone}_{node}.npz")
    ll, lab, tapes, sizes = z["ll"], z["lab"], z["tapes"], z["sizes"]
    d = ll[:, :, 1] - ll[:, :, 0]                                # per draw, per tape: log weight of silencing that tape
    rng = np.random.default_rng(2610)
    res = {"0": [dict(P={k: float(np.mean(lab == k)) for k in ("XY", "XZ", "YZ", "other")}, ess=float(len(lab)), tapes=[])]}
    for j in ADD_J:
        res[str(j)] = []
        for _ in range(ADD_REPS):
            pick = rng.choice(len(tapes), j, replace=False)
            lw = d[:, pick].sum(1)
            w = np.exp(lw - lw.max())
            res[str(j)].append(dict(P={k: float(w[lab == k].sum() / w.sum()) for k in ("XY", "XZ", "YZ", "other")},
                                    ess=float(w.sum() ** 2 / (w ** 2).sum()), tapes=[int(t) for t in tapes[pick]]))
    out = dict(clone=clone, node=node, group_sizes=[int(s_) for s_ in sizes], draws=int(len(lab)),
               candidate_tapes=int(len(tapes)), reps=ADD_REPS, by_j=res,
               per_tape_single=dict(P_true_quantiles=[float(q) for q in np.quantile(
                   [r["P"]["XY"] for r in res["1"]], [0, 0.5, 1])]))
    allr = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    allr["addsil"] = out
    OUTF.write_text(json.dumps(allr, indent=1))
    for j, rs in res.items():
        pt = np.array([r["P"]["XY"] for r in rs])
        es = np.array([r["ess"] for r in rs])
        print(f"j={j}: P(true order) median {np.median(pt):.3f} range {pt.min():.3f}-{pt.max():.3f}; ESS min {es.min():.0f}; "
              f"P(wrong orders) median {np.median([r['P']['XZ'] + r['P']['YZ'] for r in rs]):.3f}")
    return out


def addsil_fig():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    o = json.loads(OUTF.read_text())["addsil"]
    fig = plt.figure(figsize=(10.5, 5.0))
    ax = fig.add_axes([0.08, 0.27, 0.52, 0.6])
    js = [int(j) for j in o["by_j"] if int(j) <= 2]           # slide: j = 3 and 5 not shown (Justin 2026-10-26)
    meds = {}
    for j in js:
        rs = o["by_j"][str(j)]
        ok = [r for r in rs if r["ess"] >= 200]
        pts = [r["P"]["XY"] for r in ok]
        if not pts:
            ax.text(j, 0.08, "not\nestimable", ha="center", fontsize=8.5, color="#6b7280")
            continue
        frag = len(ok) < len(rs) / 2
        ax.scatter([j] * len(pts), pts, s=18, color=SH.POST_C, alpha=0.35 if not frag else 0.2, lw=0)
        meds[j] = (float(np.median(pts)), frag, len(ok), len(rs))
    xs = [j for j in sorted(meds) if not meds[j][1]]
    ax.plot(xs, [meds[j][0] for j in xs], "-o", color=SH.POST_C, lw=2.2, ms=7)
    for j, (m, frag, k, nrep) in meds.items():
        if frag:
            ax.plot(j, m, "o", ms=8, mfc="white", mec=SH.POST_C, mew=1.6)
            ax.text(j + 0.12, m - 0.06, f"only {k} of {nrep}\nchoices estimable", fontsize=8.5, color="#6b7280")
    ax.set_xticks(js)
    ax.set_xlim(-0.4, 2.6)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("tapes silenced on the branch the two groups share (what-if)")
    ax.set_ylabel("posterior probability of the true order")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("The low-confidence split, with silencing added", fontsize=12, loc="left")
    # cartoons: one silencing event on the shared branch vs two independent ones
    ax2 = fig.add_axes([0.64, 0.2, 0.34, 0.6])
    ax2.axis("off")
    ax2.set_xlim(0, 2)
    ax2.set_ylim(-0.95, 1.15)
    for j_, (cx, lab_) in enumerate(((0.5, "true order:\none silencing event\non the shared branch"),
                                     (1.5, "other orders:\ntwo independent\nsilencing events"))):
        inner, top = (cx - 0.15, 0.35), (cx + 0.075, 0.65)
        ax2.plot([cx - 0.3, inner[0], cx], [0, inner[1], 0], color="#374151", lw=2)
        ax2.plot([inner[0], top[0], cx + 0.3], [inner[1], top[1], 0], color="#374151", lw=2)
        ax2.plot([top[0], top[0]], [top[1], 0.8], color="#374151", lw=2)
        cols = SH.GROUP_C if j_ == 0 else (SH.GROUP_C[0], SH.GROUP_C[2], SH.GROUP_C[1])
        gidx = (0, 1, 2) if j_ == 0 else (0, 2, 1)
        for g, gx in zip(range(3), (cx - 0.3, cx, cx + 0.3)):
            ax2.add_patch(plt.Polygon([(gx, 0), (gx - 0.11, -0.2), (gx + 0.11, -0.2)], color=cols[g], lw=0))
            ax2.text(gx, -0.24, f"{gidx[g] + 1}\n({o['group_sizes'][gidx[g]]})", ha="center", va="top", fontsize=8.5)
        if j_ == 0:
            m_ = ((top[0] + inner[0]) / 2, (top[1] + inner[1]) / 2)
            ax2.text(*m_, "⊘", fontsize=15, color="#b91c1c", ha="center", va="center")
        else:
            for gx in (cx - 0.3, cx + 0.3):
                p_ = inner if gx < cx else top
                ax2.text((p_[0] + gx) / 2, (p_[1]) / 2, "⊘", fontsize=15, color="#b91c1c", ha="center", va="center")
        ax2.text(cx, -0.55, lab_, ha="center", va="top", fontsize=9)
    fig.suptitle("Tapes that fall silent together are evidence that two groups are relatives", fontsize=13)
    fig.text(0.01, 0.01, f"Simulated clone {o['clone']}, the low-confidence split: no edits written or visible on the shared "
             f"branch (groups of {o['group_sizes'][0]}, {o['group_sizes'][1]} and {o['group_sizes'][2]} cells; inner branch 4.5 h).\nWhat-if: j tapes made missing in every cell of groups 1 and 2, "
             f"group 3 untouched;\nposterior re-weighted by the exact likelihood ({o['draws']:,} posterior trees, true parameters;\n"
             f"dots = {o['reps']} random tape choices, kept only where the re-weighting is reliable, effective sample size ≥ 200).",
             fontsize=8, color="#4b5563")
    fig.savefig(ROOT / "figures" / "fig_show_A5_silencing.png", dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["decompose", "search", "silencing", "addsil", "addsil_report", "addsil_fig"])
    ap.add_argument("clone", nargs="?")
    ap.add_argument("node", nargs="?", type=int)
    ap.add_argument("--tag", default=None)
    a = ap.parse_args()
    if a.mode == "addsil":
        addsil()
        return
    if a.mode == "addsil_fig":
        addsil_fig()
        return
    if a.mode == "addsil_report":
        addsil_report()
        return
    if a.mode == "silencing":
        silencing(a.clone if not a.clone.isdigit() else SH.MID_SEARCH[int(a.clone)])
        return
    if a.mode == "decompose":
        decompose(a.clone, a.node, a.tag or f"{a.clone}_{a.node}")
    else:
        search()       # selection only; the fixed-height decomposition was found biased toward the truth (2026-10-26), so the
                       # chosen split is decomposed only with the corrected method, once approved


if __name__ == "__main__":
    main()
