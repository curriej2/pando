#!/usr/bin/env python3
r"""
01_simulate.py -- simulated metastatic clones for the migration-count benchmark.
Approved by Justin 2026-10-23: ../../2026-10_likelihood-engine/CLAUDE.md section 12 (+ clock and arms decided the same day).

CLOCK (B2)  experiment time t = day/45 (Cre at 0, harvest at 1). Library trees (clone founder at 0, tips at 1) are scaled by
    42/45, so the clone founder sits at day 3; the root's edge always starts at t = 0 in the editing layer, so the day 0-3
    stem -- edits made before the bottleneck, shared by every cell -- comes for free. Editing rate, relative, day 0-10 = 1, then
      clock i:  0.25 for days 10-45            clock ii: 0.45 for days 10-24, 0.12 for days 24-45   (per-tape clock, §13)
    Lam_T = 5.4 (median tape's mu(45) measured 5.41). Same tree, labels and random numbers for both clocks.
MIGRATIONS  early = day 12-20, late = day 31-40, uniform; 9 patterns E, L, EE, EL, LL, EEE, EEL, ELL, LLL.
  (a) neutral painting on one library tree (n 210, rho in {0.002, 0.1}, theta 0.5): each migration picks uniformly a branch alive
      at its time whose subtree holds >= 5 tips and no liver tip and is not inside a liver clade; all its tips become liver.
  (b) grafted metastasis: lung = library tree (n 133, rho 0.002, theta 0.5); each liver clade = a library tree (n_L in {20, 63},
      rho_L in {0.0005, 0.25}, theta 0.5) rescaled onto [t_m, 1] and grafted on a lung branch alive at t_m (a new node at t_m).
      (n_L 63, not the proposal's 60: the library has no 60-tip trees at rho 0.0005.)
OTHER LAYERS  as the toy (profile run): Park-like panel (closed-locus class, tape speeds log-SD 0.3), technical dropout (mean 0.3),
    heritable silencing Hbar 0.10, Park mouse composition xi; k 166 tapes, N 6 sites. Park's cell filter: >= 20 detected tapes.
TRUTH  generative m and m^F = Fitch's minimum number of organ changes on the true tree with a lung root.
OUTPUT  results/sims/{clone}.npz (+ .json) for our sampler; park_out/work/trees/{clone}_Sim/{cells.tsv, chars.csv, meta.json} in
    Park's input format ("" detected and unedited, "s1-s2-..." insertion prefix, NA not detected); results/sims/manifest.tsv.
usage: 01_simulate.py [--only CLONE_INDEX ...] [--check]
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
SIM = ROOT.parents[0] / "2026-09_simulator" / "src"
OUT = ROOT / "results" / "sims"
PARK = ROOT / "park_out" / "work" / "trees"
SEED = 24102026
K, N = 166, 6
LAM_T = 5.4
HBAR = 0.10
THETA = 0.5
SCALE = 42.0 / 45.0
CLOCKS = {"i": ((0.0, 10 / 45, 1.0), (1.0, 0.25)), "ii": ((0.0, 10 / 45, 24 / 45, 1.0), (1.0, 0.45, 0.12))}
WINDOWS = {"E": (12 / 45, 20 / 45), "L": (31 / 45, 40 / 45)}
PATTERNS = ["E", "L", "EE", "EL", "LL", "EEE", "EEL", "ELL", "LLL"]
MIN_CLADE = 5
MIN_TAPES = 20


def load(name, path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


dl = load("dropout", SIM / "17_dropout.py")
ed = dl.ed
sl = load("silencing", SIM / "22_silencing.py")
PANEL = dl.PanelParams(phi=0.15, r_cl=0.6, s_r=0.3, delta_beta=2.0)
MASK = dl.MaskParams(pbar=0.3, s_beta=1.0, s_alpha=0.7)


# ---------------------------------------------------------------------------------------------------------------
# the grid
# ---------------------------------------------------------------------------------------------------------------

def grid():
    rows = []
    for rho in (0.002, 0.1):
        for pat in PATTERNS:
            for rep in range(20):
                for clock in ("i", "ii"):
                    rows.append(dict(gen="a", rho=rho, pattern=pat, rep=rep, clock=clock, n_lung=210))
    for rho_L in (0.0005, 0.25):
        for n_L in (20, 63):
            for pat in PATTERNS:
                for rep in range(10):
                    for clock in ("i", "ii"):
                        rows.append(dict(gen="b", rho=0.002, rho_L=rho_L, n_L=n_L, pattern=pat, rep=rep, clock=clock,
                                         n_lung=133))
    for i, r in enumerate(rows):
        r["clone"] = f"S{i:04d}"
    return rows


def feasible(row):
    """Neutral painting cannot place a late (day 31-40) liver clade of >= 5 cells at rho 0.002: measured 2026-10-23, the median
    tree has 0.0 such branches (0.3 at rho 0.01, 1.3 at 0.02, 3.6 at 0.05, 6.6 at 0.1). Those 240 cells await Justin's call."""
    return not (row["gen"] == "a" and row["rho"] == 0.002 and "L" in row["pattern"])


def ours_subset(rows):
    """The 24 clones for our sampler (clock ii): (a) 8 patterns x reps 0-1 -- E/EE/EEE at rho 0.002, L/EL/LL/ELL/LLL at rho 0.1
    (late patterns are infeasible at 0.002; Justin dropped those cells 2026-10-23); (b) n_L 63, both rho_L, L/EL/LL/ELL, rep 0."""
    pick = []
    for r in rows:
        if r["clock"] != "ii":
            continue
        if r["gen"] == "a" and r["pattern"] != "EEL" and r["rep"] < 2 and \
                r["rho"] == (0.1 if "L" in r["pattern"] else 0.002):     # late patterns infeasible at 0.002 (dropped)
            pick.append(r["clone"])
        if r["gen"] == "b" and r["n_L"] == 63 and r["pattern"] in ("L", "EL", "LL", "ELL") and r["rep"] == 0:
            pick.append(r["clone"])
    return pick


# ---------------------------------------------------------------------------------------------------------------
# trees
# ---------------------------------------------------------------------------------------------------------------

def library(n, rho, rep):
    parent, branch = ed.load_library_trees(n, rho, THETA)[rep]
    return np.asarray(parent, np.int64), np.asarray(branch, float)


def children(parent):
    ch = [[] for _ in range(len(parent))]
    for v, p in enumerate(parent):
        if p >= 0:
            ch[p].append(v)
    return ch


def tips_below(parent, n):
    ch = children(parent)
    out = [None] * len(parent)

    def rec(v):
        if out[v] is None:
            out[v] = {v} if v < n else set().union(*(rec(c) for c in ch[v]))
        return out[v]
    for v in range(len(parent)):
        rec(v)
    return out


def relabel(par, t, is_tip):
    """Arbitrary node set -> library convention: tips 0..n-1 (original tip order), internal nodes in decreasing time
    (children before parents), root last; branch = t - t(parent), root branch 0."""
    nodes = np.arange(len(par))
    tips = nodes[is_tip]
    internal = nodes[~is_tip]
    internal = internal[np.argsort(-t[internal], kind="stable")]
    order = np.concatenate([tips, internal])
    new_id = np.empty(len(par), np.int64)
    new_id[order] = np.arange(len(par))
    parent = np.full(len(par), -1, np.int64)
    for v in nodes:
        if par[v] >= 0:
            parent[new_id[v]] = new_id[par[v]]
    tt = t[order]
    branch = np.where(parent >= 0, tt - tt[np.maximum(parent, 0)], 0.0)
    assert np.sum(parent < 0) == 1 and parent[-1] == -1 and np.all(branch[:-1] > 0)
    return parent, branch, tt, new_id


def draw_times(pattern, rng):
    return sorted(rng.uniform(*WINDOWS[c]) for c in pattern)


def paint(parent, t, n, times, rng):
    """Generator (a): liver = tips of each chosen branch. Returns organ (n,) 0 lung / 1 liver, chosen nodes."""
    below = tips_below(parent, n)
    liver = set()
    chosen = []
    for tm in times:
        ok = [c for c in range(len(parent) - 1)
              if t[parent[c]] < tm < t[c] and len(below[c]) >= MIN_CLADE and not (below[c] & liver)]
        if not ok:
            return None, None
        c = ok[rng.integers(len(ok))]
        chosen.append(int(c))
        liver |= below[c]
    if n - len(liver) < MIN_CLADE:
        return None, None
    organ = np.zeros(n, np.int8)
    organ[list(liver)] = 1
    return organ, chosen


def graft(lung, livers, times, rng):
    """Generator (b). lung = (parent, t, n); livers = [(parent, t_lib, n_L)] (library times, founder 0, tips 1).
    Returns parent, branch, t (library convention), organ."""
    pl, tl, nl = lung
    par = list(pl)
    tt = list(tl)
    tip = [v < nl for v in range(len(pl))]
    organ = [0] * len(pl)
    in_liver = [False] * len(pl)
    for (pq, tq, nq), tm in zip(livers, times):
        alive = [c for c in range(len(par)) if par[c] >= 0 and tt[par[c]] < tm < tt[c] and not in_liver[c]]
        if not alive:
            return None
        c = alive[rng.integers(len(alive))]
        off = len(par)
        for v in range(len(pq)):                                     # the liver subtree, times on [tm, 1]
            par.append(pq[v] + off if pq[v] >= 0 else -1)
            tt.append(tm + (1.0 - tm) * tq[v])
            tip.append(v < nq)
            organ.append(1)
            in_liver.append(True)
        w = len(par)                                                 # the graft node, at tm on c's branch
        par.append(par[c])
        tt.append(tm)
        tip.append(False)
        organ.append(0)
        in_liver.append(False)
        par[c] = w
        par[off + len(pq) - 1] = w                                   # the liver subtree's root hangs from w
    par, tt, tip, organ = np.array(par), np.array(tt), np.array(tip), np.array(organ, np.int8)
    parent, branch, t, new_id = relabel(par, tt, tip)
    org = np.zeros(int(tip.sum()), np.int8)
    for v in np.nonzero(tip)[0]:
        org[new_id[v]] = organ[v]
    return parent, branch, t, org


def prune(parent, branch, n, keep):
    """Remove tips not in keep; suppress degree-2 nodes. Library convention in and out."""
    t = ed.node_times(parent, branch, n)
    alive = np.zeros(len(parent), bool)
    alive[:n] = keep
    for v in range(len(parent) - 1):                                 # children before parents
        if alive[v]:
            alive[parent[v]] = True
    ch = [[c for c in cs if alive[c]] for cs in children(parent)]
    par = parent.copy()
    drop = np.zeros(len(parent), bool)
    drop[:n] = ~keep
    for v in range(n, len(parent)):
        if alive[v] and len(ch[v]) == 1:                             # bypass v
            c = ch[v][0]
            par[c] = par[v]
            if par[v] >= 0:
                ch[par[v]] = [c if x == v else x for x in ch[par[v]]]
            drop[v] = True
        elif not alive[v]:
            drop[v] = True
    root = [v for v in range(len(parent)) if not drop[v] and (par[v] < 0 or drop[par[v]])]
    assert len(root) == 1
    par[root[0]] = -1
    idx = np.nonzero(~drop)[0]
    sub_par = np.array([np.searchsorted(idx, par[v]) if par[v] >= 0 else -1 for v in idx])
    p2, b2, t2, new_id = relabel(sub_par, t[idx], idx < n)
    return p2, b2, t2, idx[:int(keep.sum())]


def fitch_root_lung(parent, n, organ):
    """Minimum number of organ changes on the tree with the root's state fixed to lung (0)."""
    INF = 10 ** 9
    cost = np.full((len(parent), 2), 0, np.int64)
    for v in range(n):
        cost[v] = (0, INF) if organ[v] == 0 else (INF, 0)
    ch = children(parent)
    for v in range(n, len(parent)):                                  # children before parents
        for s in (0, 1):
            cost[v, s] = sum(min(cost[c, s], cost[c, 1 - s] + 1) for c in ch[v])
    return int(cost[-1, 0])


# ---------------------------------------------------------------------------------------------------------------
# one clone
# ---------------------------------------------------------------------------------------------------------------

def simulate(row, idx):
    rng = np.random.default_rng([SEED, idx // 2])                     # clocks i and ii share every random number
    for attempt in range(200):
        times = draw_times(row["pattern"], rng)
        if row["gen"] == "a":
            parent, branch = library(row["n_lung"], row["rho"], row["rep"])
            branch = branch * SCALE
            t = ed.node_times(parent, branch, row["n_lung"])
            organ, chosen = paint(parent, t, row["n_lung"], times, rng)
            if organ is not None:
                break
        else:
            pl, bl = library(row["n_lung"], 0.002, row["rep"])
            bl = bl * SCALE
            tl = ed.node_times(pl, bl, row["n_lung"])
            livers = []
            for j in range(len(times)):
                pq, bq = library(row["n_L"], row["rho_L"], (row["rep"] * 3 + j) % 20)
                livers.append((pq, ed.node_times(pq, bq, row["n_L"]), row["n_L"]))
            res = graft((pl, tl, row["n_lung"]), livers, times, rng)
            if res is not None:
                parent, branch, t, organ = res
                chosen = None
                break
    else:
        raise RuntimeError(f"{row['clone']}: no valid migration placement in 200 attempts")
    n = len(organ)
    erng = np.random.default_rng([SEED, idx // 2, 1])
    pdraw = dl.panel_draws(K, erng)
    u, r = dl.panel_tapes(pdraw, PANEL)
    beta, _ = dl.panel_beta(pdraw, u, PANEL, MASK)
    knots, levels = CLOCKS[row["clock"]]
    rec = ed.Recorder(k=K, Lam_T=LAM_T, r=r, rate_knots=knots, rate_levels=levels, shares=((0.0,),))
    D, sym, out, _ = dl.decorate_tips(parent, branch, n, rec, erng)
    md = dl.mask_draws(n, K, erng)
    X, _ = dl.technical_mask(md, beta, MASK.s_alpha)
    sp = sl.SilencingParams(HBAR, (0.0, 1.0), (1.0,))
    so = sl.silence(parent, out["t"], sl.loss_draws(len(parent), K, erng), sp)
    H = so["H"][:n]
    detected = (~X) & (~H)
    Y = sl.observe(X, D, H)
    keep = detected.sum(1) >= MIN_TAPES
    if not keep.all():
        parent, branch, t, kept = prune(parent, branch, n, keep)
        D, sym, Y, detected, organ = D[kept], sym[kept], Y[kept], detected[kept], organ[kept]
        n = len(kept)
    else:
        t = ed.node_times(parent, branch, n)
    mF = fitch_root_lung(parent, n, organ)
    meta = dict(row, migration_times=[float(x) for x in times], migration_days=[round(45 * x, 2) for x in times],
                m=len(times), mF=mF, n=int(n), n_liver=int(organ.sum()), cells_filtered=int((~keep).sum()),
                rate_knots=list(knots), rate_levels=list(levels), Lam_T=LAM_T, Hbar=HBAR, k=K, seed=[SEED, idx // 2],
                attempts=attempt + 1, tape_r=r.tolist())
    return dict(parent=parent, branch=branch, t=t, organ=organ, D=D, sym=sym, Y=Y, detected=detected), meta


def kmer(s):
    b = "ACGT"
    return "".join(b[(s >> (2 * j)) & 3] for j in range(4)) + "GGA"


def export_park(clone, arr, meta):
    d = PARK / f"{clone}_Sim"
    d.mkdir(parents=True, exist_ok=True)
    n = meta["n"]
    cells = [f"{clone}_c{i:04d}" for i in range(n)]
    order = np.argsort(cells)
    tissue = np.where(arr["organ"] == 1, "liver", "lung")
    with open(d / "cells.tsv", "w") as fh:
        fh.write("CellID\tSample\ttissue\tclone\n")
        for i in order:
            fh.write(f"{cells[i]}\t{'LV' if tissue[i] == 'liver' else 'LU'}\t{tissue[i]}\t{clone}\n")
    tapes = [f"TBC{z + 1:03d}" for z in range(K)]
    with open(d / "chars.csv", "w") as fh:
        fh.write("CellID," + ",".join(tapes) + "\n")
        for i in order:
            vals = []
            for z in range(K):
                if not arr["detected"][i, z]:
                    vals.append("NA")
                else:
                    vals.append("-".join(kmer(int(s)) for s in arr["sym"][i, z, :arr["D"][i, z]]))
            fh.write(cells[i] + "," + ",".join(vals) + "\n")
    (d / "meta.json").write_text(json.dumps(dict(step="Sim01", clone=clone, group="Sim", n_cells=n,
                                                 n_lung=int((arr["organ"] == 0).sum()), n_liver=int(arr["organ"].sum()),
                                                 n_tapes=K, char_sep="-", simulated=True), indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", type=int, nargs="*")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--slice", default=None, help="i/N: every N-th feasible clone starting at i")
    ap.add_argument("--manifest", action="store_true", help="only write the manifest")
    a = ap.parse_args()
    rows = grid()
    OUT.mkdir(parents=True, exist_ok=True)
    idxs = a.only if a.only else [i for i in range(len(rows)) if feasible(rows[i])]
    if a.slice:
        si, sn = map(int, a.slice.split("/"))
        idxs = idxs[si::sn]
    if a.manifest:
        idxs = []
    for i in idxs:
        arr, meta = simulate(rows[i], i)
        clone = rows[i]["clone"]
        np.savez_compressed(OUT / f"{clone}.npz", **arr)
        (OUT / f"{clone}.json").write_text(json.dumps(meta, indent=1))
        export_park(clone, arr, meta)
        if a.check:
            ed.node_times(arr["parent"], arr["branch"], meta["n"])     # asserts ultrametric, root last
            assert arr["organ"].sum() >= MIN_CLADE and meta["mF"] <= meta["m"]
            print(clone, rows[i]["gen"], rows[i]["pattern"], rows[i]["clock"], "n", meta["n"], "liver", meta["n_liver"],
                  "m", meta["m"], "mF", meta["mF"], "days", meta["migration_days"], "filtered", meta["cells_filtered"],
                  "mean depth %.2f" % arr["D"][arr["Y"]].mean(), "missing %.3f" % (1 - arr["Y"].mean()))
    if a.manifest:
        sub = set(ours_subset(rows))
        with open(OUT / "manifest.tsv", "w") as fh:
            fh.write("clone\tgen\trho\trho_L\tn_L\tpattern\trep\tclock\tours\tm\tmF\tn\tn_liver\n")
            for r in rows:
                if not feasible(r):
                    continue
                m = json.loads((OUT / f"{r['clone']}.json").read_text())
                fh.write(f"{r['clone']}\t{r['gen']}\t{r['rho']}\t{r.get('rho_L', '')}\t{r.get('n_L', '')}\t{r['pattern']}\t"
                         f"{r['rep']}\t{r['clock']}\t{int(r['clone'] in sub)}\t{m['m']}\t{m['mF']}\t{m['n']}\t{m['n_liver']}\n")


if __name__ == "__main__":
    main()
