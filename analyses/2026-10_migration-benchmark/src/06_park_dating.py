#!/usr/bin/env python3
r"""
06_park_dating.py WORKER NWORKERS -- the Park side of the dating arm (CLAUDE.md "PROPOSAL (2026-10-23) — dating", approved the
same day with the misspecified-prior bracket for ours). Park's Step8b, unchanged, on every single-founder clone of the grid
(m^F = 1 and pattern E or L; both clocks), given the TRUE clock in Park's functional form.

CLOCK  per clone, E_true(d) = mean over tapes of E[min(X, 6) | X >= 1], X ~ Pois(r_z Lam_T W(d/45)) (the simulator's tape
       speeds, Lam_T and rate shape); A, tau fitted by least squares to E_true at Park's calibration days 10/17/24/31/38/45; the
       misfit max_d |A(1 - e^{-d/tau}) - E_true(d)| over d = 0..45 is recorded. Written as clock_params.json (A, tau, Ttot 45).
CONFIG  Step8b dates only clones listed in params.dated_clones: each worker writes its clones there (expect_cells = n; no
       collision screen, so pruned = n). Config input only; Park's code is unchanged.
PARALLELISM  Step8b reads one clock file per config, so worker i uses its own copy of Park's repo whose config.yaml points `out`
       at park_out_w{i}/, with work/trees symlinked to the shared park_out/work/trees (per-clone files only; no races).
TRUTH  seeding day = the simulated migration day; liver MRCA day = 45 x time of the MRCA of the liver cells on the true tree.
OUTPUT results/park_dating/{clone}.json: truth, clock fit, Park's founder_day / seeding_day / interval / open-bound flag.
"""
from __future__ import annotations

import json
import math
import pathlib
import shutil
import subprocess
import sys

import numpy as np
from scipy import optimize, stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
SIMS = ROOT / "results" / "sims"
TREES = ROOT / "park_out" / "work" / "trees"
OUT = ROOT / "results" / "park_dating"
REPO = pathlib.Path("/data1/choij10/justin/tools/lung-xenograft-lineage")
WORKERS = pathlib.Path("/data1/choij10/justin/tools/park_workers")
PY = "/data1/choij10/justin/envs/park-cass/bin/python"
CAL_DAYS = np.array([10, 17, 24, 31, 38, 45], float)


def W(t, knots, levels):
    kap, om = np.asarray(knots), np.asarray(levels, float)
    om = om / np.sum(om * np.diff(kap))
    Wk = np.concatenate([[0.0], np.cumsum(om * np.diff(kap))])
    return np.interp(t, kap, Wk)


def e_true(days, meta):
    r = np.asarray(meta["tape_r"])
    mu = r[None, :] * meta["Lam_T"] * W(np.asarray(days) / 45.0, meta["rate_knots"], meta["rate_levels"])[:, None]
    k = np.arange(1, 6)
    num = (k[None, None, :] * stats.poisson.pmf(k[None, None, :], mu[..., None])).sum(-1) + 6 * stats.poisson.sf(5, mu)
    return (num / -np.expm1(-mu)).mean(1)


def fit_clock(meta):
    y = e_true(CAL_DAYS, meta)
    res = optimize.least_squares(lambda p: p[0] * (1 - np.exp(-CAL_DAYS / p[1])) - y, x0=[5.0, 10.0],
                                 bounds=([0.1, 0.1], [6.0, 200.0]))
    A, tau = res.x
    dd = np.linspace(1, 45, 441)                                   # day 0: no tape edited yet
    err = np.abs(A * (1 - np.exp(-dd / tau)) - e_true(dd, meta))
    return float(A), float(tau), (float(err.max()), float(err[dd >= 10].max()))   # (days 1-45, days 10-45)


def liver_mrca_day(arr, n):
    parent, t, organ = arr["parent"], arr["t"], arr["organ"]
    liver = np.nonzero(organ == 1)[0]
    anc = []
    for v in liver:
        path = []
        while v >= 0:
            path.append(int(v))
            v = parent[v]
        anc.append(path)
    common = set(anc[0]).intersection(*map(set, anc[1:]))
    mrca = max(common, key=lambda v: t[v])                          # the latest common ancestor
    return 45.0 * float(t[mrca])


def worker_repo(i):
    w = WORKERS / f"w{i:02d}"
    out = ROOT / f"park_out_w{i:02d}"
    if not w.exists():
        shutil.copytree(REPO, w, ignore=shutil.ignore_patterns(".git", "demo"))
        cfg = (REPO / "config.yaml").read_text().replace(str(ROOT / "park_out"), str(out))
        (w / "config.yaml").write_text(cfg)
    (out / "work" / "clock").mkdir(parents=True, exist_ok=True)
    if not (out / "work" / "trees").exists():
        (out / "work" / "trees").symlink_to(TREES)
    return w, out / "work" / "clock"


def main():
    wi, nw = int(sys.argv[1]), int(sys.argv[2])
    lines = (SIMS / "manifest.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    rows = [dict(zip(head, l.split("\t"))) for l in lines[1:]]
    todo = [r for r in rows if r["mF"] == "1" and r["pattern"] in ("E", "L")]
    todo = todo[wi::nw]
    repo, clockdir = worker_repo(wi)
    cfg = (repo / "config.yaml").read_text()                         # this worker's clones as params.dated_clones (config input)
    lines_cfg = cfg.splitlines()
    i0 = next(i for i, l in enumerate(lines_cfg) if l.strip() == "dated_clones:")
    i1 = next(i for i in range(i0 + 1, len(lines_cfg)) if not lines_cfg[i].strip().startswith("- {clone:"))
    entries = [f"    - {{clone: {r['clone']}, group: Sim, expect_cells: {r['n']}, expect_cells_pruned: {r['n']}}}" for r in todo]
    (repo / "config.yaml").write_text("\n".join(lines_cfg[:i0 + 1] + entries + lines_cfg[i1:]) + "\n")
    OUT.mkdir(parents=True, exist_ok=True)
    for r in todo:
        c = r["clone"]
        if (OUT / f"{c}.json").exists():
            continue
        meta = json.loads((SIMS / f"{c}.json").read_text())
        arr = np.load(SIMS / f"{c}.npz")
        A, tau, misfit = fit_clock(meta)
        (clockdir / "clock_params.json").write_text(json.dumps(dict(A=A, tau=tau, Ttot=45.0, source="true clock, Park form")))
        subprocess.run([PY, "Step8b_consensus_timetree.py", "--clone", c, "--group", "Sim", "--no-timetree"], cwd=repo,
                       check=True, stdout=subprocess.DEVNULL)
        pm = json.loads((TREES / f"{c}_Sim" / "meta.json").read_text())
        res = dict(clone=c, gen=r["gen"], rho=r["rho"], rho_L=r["rho_L"], n_L=r["n_L"], pattern=r["pattern"], rep=r["rep"],
                   clock=r["clock"], ours=r["ours"], true_seeding_day=meta["migration_days"][0],
                   true_liver_mrca_day=liver_mrca_day(arr, meta["n"]), clock_A=A, clock_tau=tau, clock_misfit_d1_45=misfit[0], clock_misfit_d10_45=misfit[1],
                   park={k: pm.get(k) for k in ("founder_depth", "founder_day", "seeding_depth", "seeding_day", "seeding_ci",
                                                "seeding_open_upper", "seeding_tree")})
        (OUT / f"{c}.json").write_text(json.dumps(res, indent=1, default=float))
        print(f"[dating] {c} {r['pattern']} clock {r['clock']}: true seeding {res['true_seeding_day']:.1f} d, liver MRCA "
              f"{res['true_liver_mrca_day']:.1f} d; Park {pm.get('seeding_day')} {pm.get('seeding_ci')} open "
              f"{pm.get('seeding_open_upper')}; clock misfit {misfit[0]:.3f} (days 10-45 {misfit[1]:.3f})", flush=True)


if __name__ == "__main__":
    main()
