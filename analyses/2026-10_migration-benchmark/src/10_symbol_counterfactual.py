#!/usr/bin/env python3
r"""
10_symbol_counterfactual.py -- does the defining symbol's frequency set the confidence in a split? (Justin's go 2026-10-26;
proposal in the session record, benchmark README "Showcase" A4.)

Split: S0901 node 380 (the A3 intermediate example): groups 1 (10 cells), 2 (13), 3 (4); ONE visible defining edit, symbol 1 at
slot 2 of tape 30 (index 29), shared by groups 1 and 2 and absent from group 3; posterior 0.63 on the true order.

Counterfactual data D_s': on tape 30 only, symbol 1 at slot 2 is replaced by s' in every cell of groups 1 and 2 that carries it;
everything else identical. s' ranges over symbols absent from slot 2 of tape 30 in every cell (no new coincidences), chosen
for a ladder of composition shares xi_s'. Also "edit not seen": tape 30 set to missing in groups 1 and 2.
Counterfactual posterior by importance reweighting of the existing draws d (second halves, all 4 chains, thinned):
    P_s'(order) = sum_d w_d 1[order_d] / sum_d w_d,   w_d = exp(l30(T_d; D_s') - l30(T_d; D)),
l30 = the engine's exact log-likelihood of tape 30 (nats) on draw d's tree (topology + node times), with tape-30 parameters at the
simulation's TRUTH: r_30, Lam_T, the clock-(ii) shape, xi, Gamma_T, silencing shape, and the true technical dropout
pi_c,30 = sigma(alpha_c + beta_30) regenerated from the simulator's seeds (checked: the regenerated technical+silencing mask
reproduces the stored `detected` exactly). All counterfactual versions are evaluated in ONE engine call per draw, as extra
"tapes" (tapes are independent given the tree, so this is exact).
Weight ESS (Kish) reported; a ladder point with ESS < 200 is dropped. Secondary: the inner branch (parent of the groups-1+2
clade -> that clade) in true-order draws, in hours, vs the true 1.9 h.
Writes results/symbol_counterfactual.json, figures/fig_show_A4_symbol.png.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
CLONE, NODE, TAPE, SLOT, SYM = "S0901", 380, 29, 1, 1
TARGET_SHARES = (0.001, 0.003, 0.006, 0.0176, 0.03, 0.07, 0.1, 0.15)
PER_CHAIN = 1000
plt.rcParams.update({"font.size": 12})


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


O = load("ours", HERE / "04_ours.py")                 # engine, topology, simulator modules, build()
SH = load("showcase", HERE / "09_showcase.py")
T, eng, jnp, SIMMOD = O.T, O.eng, O.jnp, O.SIMMOD


def true_dropout(meta):
    """Re-run the simulator for this clone and capture the technical-dropout draws (alpha_c, beta_z)."""
    rows = SIMMOD.grid()
    idx = int(CLONE[1:])
    row = dict(rows[idx], clone=CLONE)
    cap = {}
    orig = SIMMOD.dl.technical_mask

    def spy(md, beta, s_alpha):
        cap.update(a=np.array(md["a"]), beta=np.array(beta), s_alpha=float(s_alpha))
        return orig(md, beta, s_alpha)
    SIMMOD.dl.technical_mask = spy
    try:
        arr, _ = SIMMOD.simulate(row, idx)
    finally:
        SIMMOD.dl.technical_mask = orig
    return arr, cap["s_alpha"] * cap["a"], cap["beta"]


def main():
    meta = json.loads((ROOT / "results" / "sims" / f"{CLONE}.json").read_text())
    stored = dict(np.load(ROOT / "results" / "sims" / f"{CLONE}.npz"))
    n = meta["n"]
    assert meta["cells_filtered"] == 0
    regen, alpha, beta = true_dropout(meta)
    assert np.array_equal(regen["detected"], stored["detected"]) and np.array_equal(regen["sym"], stored["sym"]), \
        "regenerated simulation differs from the stored one"
    clone_model, arr, _ = O.build(CLONE)
    B = clone_model.B if hasattr(clone_model, "B") else None
    # true tree, groups
    P0, h0 = arr["parent"].astype(np.int64), 1 - arr["t"]
    m0 = SH.masks(P0, h0, n)
    kids = T.children_of(P0)
    x, y = kids[NODE]
    zs = next(c for c in kids[P0[NODE]] if c != NODE)
    X, Y, Z = m0[x], m0[y], m0[zs]
    cellsXY = [c for c in range(n) if (X | Y) >> c & 1]
    D, sym, Yobs = arr["D"].astype(int), arr["sym"].astype(int), arr["Y"].astype(bool)
    carriers = [c for c in cellsXY if D[c, TAPE] > SLOT and sym[c, TAPE, SLOT] == SYM]
    assert len(carriers) == len(cellsXY), "every cell of groups 1+2 should carry the inherited symbol"
    # the composition and the ladder
    rec = O.ed.Recorder(k=meta["k"], Lam_T=meta["Lam_T"], r=np.asarray(meta["tape_r"]), rate_knots=tuple(meta["rate_knots"]),
                        rate_levels=tuple(meta["rate_levels"]), shares=((0.0,),))
    ck, xi = eng.comp_epochs_from_recorder(rec)
    xi0 = np.asarray(xi)[0]
    used = set(sym[:, TAPE, SLOT][D[:, TAPE] > SLOT].tolist())
    free = [s for s in range(xi0.size) if s not in used and xi0[s] > 0]
    ladder = []
    for tgt in TARGET_SHARES:
        s = min(free, key=lambda s_: abs(np.log(xi0[s_]) - np.log(tgt)))
        if s not in [l_[0] for l_ in ladder]:
            ladder.append((s, float(xi0[s])))
    versions = [("actual", SYM, float(xi0[SYM]))] + [(f"s{s}", s, sh) for s, sh in ladder] + [("not seen", None, None)]
    # stacked single-tape datasets: column j = version j of tape 30
    L = len(versions)
    Dv = np.repeat(D[:, [TAPE]], L, 1)
    Sv = np.repeat(sym[:, [TAPE], :], L, 1)
    Yv = np.repeat(Yobs[:, [TAPE]], L, 1)
    for j, (_, s, _) in enumerate(versions):
        if s is None:
            Yv[cellsXY, j] = False
        elif s != SYM:
            Sv[carriers, j, SLOT] = s
    prm = dict(Lam_T=jnp.asarray(meta["Lam_T"]), r=jnp.full(L, meta["tape_r"][TAPE]),
               rate_levels=jnp.asarray(meta["rate_levels"], float), logxi=B["fixed"]["logxi"] if B else None,
               Gam_T=jnp.asarray(-np.log(1 - meta["Hbar"])), sil_levels=B["fixed"]["sil_levels"] if B else None,
               alpha=jnp.asarray(alpha), beta=jnp.full(L, beta[TAPE]), m=jnp.ones(2 * n - 1))
    ll = B["ll_const"]
    # draws
    res = dict(order=[], l=[], inner_h=[], chain=[])
    for f in sorted((ROOT / "results" / "ours").glob(f"{CLONE}_ch[0-3].npz")):
        with np.load(f) as z:
            Pz, Hz = z["parent"], z["h"]
        idx = np.arange(len(Pz) // 2, len(Pz))
        idx = idx[np.linspace(0, len(idx) - 1, min(PER_CHAIN, len(idx))).round().astype(int)]
        for i in idx:
            p = Pz[i].astype(np.int64)
            h = SH.full_h(Hz[i], n)
            mk = SH.masks(p, h, n)
            st = set(mk)
            if X in st and Y in st and Z in st:
                o = "XY" if X | Y in st else "XZ" if X | Z in st else "YZ" if Y | Z in st else "other"
            else:
                o = "other"
            inner = np.nan
            if o == "XY":
                v = mk.index(X | Y)
                inner = 45 * 24 * (h[p[v]] - h[v])
            data = T.prepare_ordered(p, n, Dv, Sv, Yv, 6, h)
            res["order"].append(o)
            res["l"].append(np.asarray(ll(jnp.asarray(1 - h), prm, data)))
            res["inner_h"].append(inner)
            res["chain"].append(f.name)
    l = np.array(res["l"])                                   # (draws, versions)
    order = np.array(res["order"])
    true_inner_h = 45 * 24 * (h0[P0[NODE]] - h0[NODE])
    # the actual posterior first, ESS of its indicator (per-chain series)
    out = dict(clone=CLONE, node=NODE, tape=TAPE + 1, slot=SLOT + 1, symbol=SYM, draws=int(len(order)),
               groups=[X.bit_count(), Y.bit_count(), Z.bit_count()], true_inner_hours=float(true_inner_h),
               regenerated_detected_identical=True, versions=[])
    for j, (name, s, share) in enumerate(versions):
        lw = l[:, j] - l[:, 0]
        w = np.exp(lw - lw.max())
        ess = float(w.sum() ** 2 / (w ** 2).sum())
        P = {k: float(w[order == k].sum() / w.sum()) for k in ("XY", "XZ", "YZ", "other")}
        out["versions"].append(dict(name=name, symbol=s, share=share, P=P, weight_ess=ess, kept=ess >= 200))
        print(f"{name:9s} share {share if share is None else round(share, 4)!s:>7}  P(true) {P['XY']:.3f}  "
              f"P(1+3) {P['XZ']:.3f}  P(2+3) {P['YZ']:.3f}  other {P['other']:.3f}  ESS {ess:.0f}", flush=True)
    ih = np.array(res["inner_h"])
    ih = ih[np.isfinite(ih)]
    out["inner_hours_true_order"] = dict(median=float(np.median(ih)), q025=float(np.quantile(ih, 0.025)),
                                         q975=float(np.quantile(ih, 0.975)), draws=int(ih.size))
    print("inner branch in true-order draws (h): median", round(np.median(ih), 1), "95%", np.round(np.quantile(ih, [0.025, 0.975]), 1),
          "truth", round(true_inner_h, 1))
    (ROOT / "results" / "symbol_counterfactual.json").write_text(json.dumps(out, indent=1, default=float))
    # figure
    fig = plt.figure(figsize=(10.5, 5.2))
    ax = fig.add_axes([0.08, 0.16, 0.58, 0.69])
    pts = [v for v in out["versions"] if v["share"] is not None and v["kept"]]
    pts.sort(key=lambda v: v["share"])
    xs = [100 * v["share"] for v in pts]
    ax.plot(xs, [v["P"]["XY"] for v in pts], "-o", color=SH.POST_C, ms=6, lw=2)
    act = out["versions"][0]
    ax.plot(100 * act["share"], act["P"]["XY"], "o", ms=13, mfc="none", mec="black", mew=2)
    ax.annotate(f"the actual edit: symbol {SYM},\nthe most common symbol\n({100 * act['share']:.1f}% of edits), P = {act['P']['XY']:.2f}",
                (100 * act["share"], act["P"]["XY"]), xytext=(-175, -85), textcoords="offset points", fontsize=10, arrowprops=dict(arrowstyle="-", color="#6b7280"))
    ns = out["versions"][-1]
    if ns["kept"]:
        ax.axhline(ns["P"]["XY"], color="#6b7280", ls="--", lw=1.4)
        ax.text(0.085, ns["P"]["XY"] + 0.015, f"if the edit were not seen: {ns['P']['XY']:.2f}", fontsize=9.5, color="#4b5563")
    ax.axhline(1 / 3, color="#9ca3af", ls=":", lw=1.2)
    ax.text(0.085, 1 / 3 - 0.045, "no information (1/3)", fontsize=9, color="#6b7280")
    ax.axvline(100 / 57, color="#9ca3af", lw=1)
    ax.text(100 / 57 * 1.05, 0.04, "average\nsymbol", fontsize=9, color="#6b7280")
    ax.set_xscale("log")
    ax.set_xlim(0.08, 7)
    ax.set_ylim(0, 1.02)
    ax.set_xticks([0.1, 0.3, 1, 3], ["0.1%", "0.3%", "1%", "3%"])
    ax.set_xlabel("how common the shared symbol is (share of all edits)")
    ax.set_ylabel("posterior probability of the true order")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Same tree, same tape, same position — only the symbol changes", fontsize=12, loc="left")
    ax2 = fig.add_axes([0.74, 0.16, 0.23, 0.69])
    ax2.hist(ih, bins=np.linspace(0, max(np.quantile(ih, 0.99), 2 * true_inner_h), 30), color=SH.POST_C, alpha=0.8)
    ax2.axvline(true_inner_h, color="black", lw=2)
    ax2.set_xlabel("inner branch (hours)")
    ax2.set_yticks([])
    ax2.spines[["top", "right", "left"]].set_visible(False)
    ax2.set_title("in trees with the true order;\nline = true length", fontsize=10)
    fig.suptitle("A rare shared symbol is strong evidence; a common one is weak — the method weighs how surprising a match is",
                 fontsize=12.5)
    fig.text(0.01, 0.005, f"Simulated clone {CLONE}, the intermediate split of the previous figure. Counterfactual: symbol {SYM} at "
             f"slot {SLOT + 1} of tape {TAPE + 1} replaced by another symbol in every cell of groups 1 and 2;\nposterior re-weighted "
             f"by the exact likelihood of that tape ({len(order):,} posterior trees; tape parameters at the simulation's truth).",
             fontsize=8, color="#4b5563")
    fig.savefig(ROOT / "figures" / "fig_show_A4_symbol.png", dpi=200)
    plt.close(fig)


def branch_figure():
    """Why a short branch weakens a shared edit (Justin's go 2026-10-26). One tape (30), one slot (2), closed form:
         P_s(branch) = (1 - exp(-mu)) xi_s,   mu = r_30 Lam_T [W(t1) - W(t0)]   (an edit happens on the branch, and it is s)
       true order : one write on the inner branch        -> P_s(inner)
       wrong order: two independent writes, one on each group's own branch -> P_s(a) P_s(b)
       log-odds for the truth = log(1 - e^-mu_i) - log xi_s - log(1 - e^-mu_a) - log(1 - e^-mu_b)   (nats)
    Checked against the engine's exact tape-30 log-likelihood ratio at the same node heights (11 decompose, branch what-if)."""
    meta = json.loads((ROOT / "results" / "sims" / f"{CLONE}.json").read_text())
    arr = np.load(ROOT / "results" / "sims" / f"{CLONE}.npz")
    P0, h0 = arr["parent"].astype(np.int64), 1 - arr["t"]
    kids = [[] for _ in P0]
    for v_, p_ in enumerate(P0):
        if p_ >= 0:
            kids[p_].append(v_)
    v, pv = NODE, P0[NODE]
    x, y = kids[v]
    r = meta["tape_r"][TAPE] * meta["Lam_T"]
    kap, om = np.asarray(meta["rate_knots"], float), np.asarray(meta["rate_levels"], float)
    om = om / np.sum(om * np.diff(kap))
    W = lambda t: np.interp(t, kap, np.concatenate([[0.0], np.cumsum(om * np.diff(kap))]))
    mu = lambda h_top, h_bot: r * (W(1 - h_bot) - W(1 - h_top))          # heights -> times
    shares = {"symbol 1 (4.4%, the commonest)": float(json.loads((ROOT / "results" / "symbol_counterfactual.json").read_text())
                                                      ["versions"][0]["share"]),
              "an average symbol (1.8%)": 1 / 57, "a rare symbol (0.1%)": 0.001}
    eng_pts = json.loads((ROOT / "results" / "split_information.json").read_text())["mid"]["branch_whatif"]
    L0 = h0[pv] - h0[v]
    floor = max(h0[x], h0[y])

    def logodds(hv, xi_s):
        out = {}
        mi = mu(h0[pv], hv)
        for alt, (a_top, b_top) in (("XZ", (hv, h0[pv])), ("YZ", (h0[pv], hv))):
            ma, mb = mu(a_top, h0[x]), mu(b_top, h0[y])                # group 1's and group 2's own branches
            out[alt] = float(np.log1p(-np.exp(-mi)) - np.log(xi_s) - np.log1p(-np.exp(-ma)) - np.log1p(-np.exp(-mb)))
        return out
    mults = np.exp(np.linspace(np.log(0.05), np.log(10), 60))
    hours = 45 * 24 * mults * L0
    ok = hours / 24 / 45 < (h0[pv] - floor)
    curves = {lab: {alt: [logodds(h0[pv] - m * L0, xi)[alt] for m in mults[ok]] for alt in ("XZ", "YZ")} for lab, xi in shares.items()}
    check = []
    for key, val in eng_pts.items():
        m = float(key[1:])
        cf = logodds(h0[pv] - m * L0, shares["symbol 1 (4.4%, the commonest)"])
        for alt in ("XZ", "YZ"):
            check.append(dict(mult=m, hours=val["inner_hours"], alt=alt, engine=val["dl"][alt]["tape30"], closed=cf[alt],
                              diff=cf[alt] - val["dl"][alt]["tape30"]))
    post = json.loads((ROOT / "results" / "symbol_counterfactual.json").read_text())["inner_hours_true_order"]
    ta = 45 * 24 * np.array([h0[v] - h0[x], h0[pv] - h0[y]])
    out = dict(true_inner_hours=float(45 * 24 * L0), group_branch_hours_XZ=[float(45 * 24 * (h0[v] - h0[x])),
               float(45 * 24 * (h0[pv] - h0[y]))], check=check, max_abs_diff=float(max(abs(c["diff"]) for c in check)))
    (ROOT / "results" / "branch_length_check.json").write_text(json.dumps(out, indent=1))
    for c in check:
        print(f"x{c['mult']:<4g} {c['hours']:5.1f} h  {c['alt']}: engine {c['engine']:+.2f}  closed form {c['closed']:+.2f}  "
              f"diff {c['diff']:+.2f} nats")
    # figure
    cols = {"symbol 1 (4.4%, the commonest)": SH.POST_C, "an average symbol (1.8%)": "#0d9488", "a rare symbol (0.1%)": "#ca8a04"}
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5.8), gridspec_kw=dict(wspace=0.28))
    fig.subplots_adjust(top=0.78, bottom=0.22, wspace=0.32)
    tau = np.exp(np.linspace(np.log(0.05), np.log(120), 200))                # hours, starting where the inner branch starts
    for lab, xi in shares.items():
        pr = [(1 - np.exp(-mu(h0[pv], h0[pv] - t_ / 24 / 45))) * xi for t_ in tau]
        ax.plot(tau, pr, color=cols[lab], lw=2.2, label=lab)
        two = np.prod([(1 - np.exp(-mu(*hh))) * xi for hh in ((h0[v], h0[x]), (h0[pv], h0[y]))])
        ax.axhline(two, color=cols[lab], ls="--", lw=1.2)
    ax.axvspan(post["q025"], post["q975"], color="#e5e7eb", zorder=0)
    ax.axvline(45 * 24 * L0, color="black", lw=1.6)
    ax.text(45 * 24 * L0 * 1.08, 0.12, "true inner\nbranch (1.9 h)", fontsize=9, va="top")
    ax.text(post["q025"] * 1.1, 1.5e-6, "posterior range\n(true order)", fontsize=8.5, color="#4b5563")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.05, 120)
    ax.set_ylim(2e-8, 0.5)
    ax.set_xlabel("length of the branch (hours)")
    ax.set_ylabel("chance the branch writes this symbol into the slot")
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")
    ax.set_title("solid: ONE write on the shared branch (true order)\ndashed: TWO coincident writes on the groups' own\n"
                 f"branches ({ta[0]:.0f} h and {ta[1]:.0f} h; other order)", fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    hk = hours[ok]
    for lab in shares:
        ax2.plot(hk, curves[lab]["XZ"], color=cols[lab], lw=2)
    ex = [c for c in check if c["alt"] == "XZ"]
    ax2.plot([c["hours"] for c in ex], [c["engine"] for c in ex], "o", ms=8, mfc="white", mec="black", mew=1.6,
             label="exact likelihood (engine), symbol 1")
    ax2.axhline(0, color="#9ca3af", ls=":")
    ax2.axvline(45 * 24 * L0, color="black", lw=1.6)
    ax2.axvspan(post["q025"], post["q975"], color="#e5e7eb", zorder=0)
    ax2.set_xscale("log")
    ax2.set_xlabel("length of the shared (inner) branch (hours)")
    ax2.set_ylabel("evidence for the true order from this edit (nats)")
    ax2.set_title("0 = no evidence; above 0 favours the true order\n(vs the order pairing groups 1 and 3)", fontsize=10, loc="left")
    ax2.legend(fontsize=8.5, frameon=False, loc="upper left")
    ax2.spines[["top", "right"]].set_visible(False)
    fig.suptitle("A shared edit is strong evidence only if writing it once on the shared branch is more likely than writing it twice "
                 "by chance", fontsize=12, y=0.99)
    fig.text(0.01, 0.01, f"Simulated clone {CLONE}, the intermediate split; tape {TAPE + 1}, slot {SLOT + 1}; true tape speed and editing "
             f"clock; one tape and one slot only\n(later edits, missing cells and other tapes ignored). Lines: closed form; circles: the "
             f"engine's\nexact likelihood ratio for the same tape at the same node times (max difference {out['max_abs_diff']:.2f} nats over "
             f"{len(check)} comparisons).", fontsize=8, color="#4b5563")
    fig.savefig(ROOT / "figures" / "fig_A4b_branch_check.png", dpi=200)      # analysis record (engine check)
    plt.close(fig)


def branch_figure2():
    """Slide version (Justin 2026-10-26): ONE curve -- the chance a branch writes the actual symbol (symbol 1, 4.4%) into the slot,
    (1 - exp(-mu)) xi_1 with mu = r_30 Lam_T [W(t0 + length) - W(t0)], t0 = the shared branch's start (true tree) -- against the
    branch's length, on log axes (left) and linear axes (right). Bands: the posterior range (2.5-97.5%) of the SHARED branch in
    true-order draws, and of group 1's OWN branch in draws with the order pairing groups 1 and 3 (where the same edit would have
    to be written under that order). Line: the true shared-branch length."""
    meta = json.loads((ROOT / "results" / "sims" / f"{CLONE}.json").read_text())
    arr = np.load(ROOT / "results" / "sims" / f"{CLONE}.npz")
    n = meta["n"]
    P0, h0 = arr["parent"].astype(np.int64), 1 - arr["t"]
    m0 = SH.masks(P0, h0, n)
    kids = T.children_of(P0)
    v, pv = NODE, P0[NODE]
    x, y = kids[v]
    zs = next(c for c in kids[pv] if c != v)
    X, Y, Z = m0[x], m0[y], m0[zs]
    inner_h, own1_h = [], []
    for f in sorted((ROOT / "results" / "ours").glob(f"{CLONE}_ch[0-3].npz")):
        with np.load(f) as zf:
            Pz, Hz = zf["parent"], zf["h"]
        idx = np.arange(len(Pz) // 2, len(Pz))
        idx = idx[np.linspace(0, len(idx) - 1, min(PER_CHAIN, len(idx))).round().astype(int)]
        for i in idx:
            p = Pz[i].astype(np.int64)
            h = SH.full_h(Hz[i], n)
            mk = SH.masks(p, h, n)
            st = set(mk)
            if not (X in st and Y in st and Z in st):
                continue
            if X | Y in st:
                w = mk.index(X | Y)
                inner_h.append(45 * 24 * (h[p[w]] - h[w]))
            elif X | Z in st:
                w = mk.index(X)
                own1_h.append(45 * 24 * (h[p[w]] - h[w]))          # group 1's own branch: from the (1+3) node down to group 1
    inner_h, own1_h = np.array(inner_h), np.array(own1_h)
    q = lambda a: (float(np.quantile(a, 0.025)), float(np.median(a)), float(np.quantile(a, 0.975)))
    r = meta["tape_r"][TAPE] * meta["Lam_T"]
    kap, om = np.asarray(meta["rate_knots"], float), np.asarray(meta["rate_levels"], float)
    om = om / np.sum(om * np.diff(kap))
    W = lambda t: np.interp(t, kap, np.concatenate([[0.0], np.cumsum(om * np.diff(kap))]))
    xi1 = float(json.loads((ROOT / "results" / "symbol_counterfactual.json").read_text())["versions"][0]["share"])
    t0 = 1 - h0[pv]
    prob = lambda hours: (1 - np.exp(-r * (W(t0 + np.asarray(hours) / 24 / 45) - W(t0)))) * xi1
    true_h = 45 * 24 * (h0[pv] - h0[v])
    qi, qo = q(inner_h), q(own1_h)
    out = dict(shared_branch_true_order=dict(q025=qi[0], median=qi[1], q975=qi[2], draws=int(inner_h.size), true=float(true_h)),
               group1_own_branch_order_1_3=dict(q025=qo[0], median=qo[1], q975=qo[2], draws=int(own1_h.size)),
               prob_at=dict(true_shared=float(prob(true_h)), shared_median=float(prob(qi[1])), own_median=float(prob(qo[1]))))
    (ROOT / "results" / "branch_length_slide.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    fig, ax0 = plt.subplots(figsize=(11, 5.0))
    fig.subplots_adjust(top=0.88, bottom=0.22, left=0.12, right=0.66)
    axes = [ax0]
    for k_, ax in enumerate(axes):
        log = False                                   # slide: linear scale only (Justin 2026-10-26)
        hx = np.exp(np.linspace(np.log(0.05), np.log(400), 400)) if log else np.linspace(0, 1.15 * qo[2], 400)
        ax.axvspan(qi[0], qi[2], color="#c7d2fe", alpha=0.8, lw=0, label="shared branch, true order\n(posterior range)")
        ax.axvspan(qo[0], qo[2], color="#fde68a", alpha=0.8, lw=0,
                   label="group 1's own branch, if paired\nwith group 3 (posterior range)")
        ax.plot(hx, prob(hx), color=SH.POST_C, lw=2.6)
        ax.axvline(true_h, color="black", lw=1.6, label=f"true shared branch ({true_h:.1f} h)")
        for med, col in ((qi[1], "#4338ca"), (qo[1], "#b45309")):
            ax.plot(med, prob(med), "o", ms=8, color=col, zorder=5)
        if log:
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(0.05, 400)
        else:
            ax.set_xlim(0, hx[-1])
            ax.set_ylim(0, prob(hx[-1]) * 1.1)
        ax.set_xlabel("length of the branch (hours)")
        ax.set_ylabel(f"chance the branch writes symbol {SYM}\ninto the slot")
        ax.spines[["top", "right"]].set_visible(False)
        odds = lambda pr: f"about 1 in {1 / pr:,.0f}" if 1 / pr < 200 else f"about 1 in {round(1 / pr, -2):,.0f}"
        ax.annotate(odds(prob(qi[1])), (qi[1], prob(qi[1])), xytext=(10, -4 if log else 12), textcoords="offset points",
                    fontsize=10, color="#4338ca", weight="bold")
        ax.annotate(odds(prob(qo[1])), (qo[1], prob(qo[1])), xytext=(-118, 4 if log else 10), textcoords="offset points",
                    fontsize=10, color="#b45309", weight="bold")
    axes[0].legend(fontsize=9.5, frameon=False, loc="center left", bbox_to_anchor=(1.03, 0.5))
    fig.suptitle(f"The same edit is far more likely on a long branch than on a short one", fontsize=13)
    fig.text(0.01, 0.01, f"Simulated clone {CLONE}, the intermediate split: symbol {SYM} ({100 * xi1:.1f}% of edits) at slot {SLOT + 1} of "
             f"tape {TAPE + 1}.\nCurve: chance that a branch starting on day {45 * t0:.1f} writes this symbol into the slot, at the "
             f"true tape speed and editing clock.\nBands: 95% posterior ranges ({inner_h.size:,} and {own1_h.size:,} posterior trees "
             f"with that order); dots: posterior medians.",
             fontsize=8, color="#4b5563")
    fig.savefig(ROOT / "figures" / "fig_show_A4b_branch.png", dpi=200, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "branch":
        branch_figure()
        branch_figure2()          # the slide version overwrites the two-panel analysis figure
    else:
        main()
