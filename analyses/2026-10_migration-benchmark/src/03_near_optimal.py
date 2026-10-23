#!/usr/bin/env python3
r"""
03_near_optimal.py CLONE -- the near-optimal-set arm (approved 2026-10-23; engine CLAUDE.md section 12): Park's own pipeline
from 20 starts on one simulated clone, to expose topologies with (near-)equal parsimony that the published run reports one of.

Starts j = 0..19, each in its own work dir park_out/work/trees/{CLONE}_NO{j:02d} (a copy of the clone's cells.tsv / chars.csv /
meta.json written by 01_simulate.py):
   j <  10   Step7b + Step7c as published (the NJ start), then Step7d with --seed j+1 (their seed only reorders tied moves)
   j >= 10   the same NJ start perturbed by 30 random rooted NNI moves (seed j), then Step7d --seed 1
then Step7f (frontier) and Step7g (bootstrap + automated seeding count) unchanged. Park's code is not modified.
Interpreter: /data1/choij10/justin/envs/park-cass (dendropy for the perturbation).
"""
from __future__ import annotations

import pathlib
import random
import shutil
import subprocess
import sys

import dendropy

REPO = pathlib.Path("/data1/choij10/justin/tools/lung-xenograft-lineage")
PY = "/data1/choij10/justin/envs/park-cass/bin/python"
RS = "/admin/software/R/R-4.3.0/bin/Rscript"
TREES = pathlib.Path(__file__).resolve().parents[1] / "park_out" / "work" / "trees"
N_SEED, N_PERT, N_NNI = 10, 10, 30


def perturb(src, dst, seed):
    rng = random.Random(seed)
    tree = dendropy.Tree.get(path=str(src), schema="newick", preserve_underscores=True, rooting="force-rooted")
    for _ in range(N_NNI):
        cand = [u for u in tree.preorder_node_iter() if u.parent_node is not None and not u.is_leaf()]
        u = rng.choice(cand)
        p = u.parent_node
        s = [c for c in p.child_nodes() if c is not u][0]
        a = rng.choice(u.child_nodes())
        u.remove_child(a)
        p.remove_child(s)
        u.add_child(s)
        p.add_child(a)
    tree.write(path=str(dst), schema="newick", suppress_rooting=True, unquoted_underscores=True)


def run(args, cwd):
    subprocess.run(args, cwd=cwd, check=True, stdout=subprocess.DEVNULL)


def main():
    clone = sys.argv[1]
    global N_SEED, N_PERT
    if "--smoke" in sys.argv:
        N_SEED, N_PERT = 1, 1
    base = TREES / f"{clone}_Sim"
    env = dict(__import__("os").environ, R_LIBS_USER="/data1/choij10/justin/envs/R-park-lib")
    for j in range(N_SEED + N_PERT):
        grp = f"NO{j:02d}"
        d = TREES / f"{clone}_{grp}"
        if (d / "seeding_bootstrap.csv").exists():
            continue
        d.mkdir(parents=True, exist_ok=True)
        for f in ("cells.tsv", "chars.csv", "meta.json"):
            shutil.copy(base / f, d / f)
        common = ["--clone", clone, "--group", grp]
        subprocess.run([PY, "Step7b_lcp_distance.py", *common], cwd=REPO, check=True, stdout=subprocess.DEVNULL)
        subprocess.run([RS, "Step7c_nj_start_tree.R", *common], cwd=REPO, check=True, stdout=subprocess.DEVNULL, env=env)
        seed = j + 1 if j < N_SEED else 1
        if j >= N_SEED:                                              # NB: with --smoke the perturbed start is j = 1
            perturb(d / "nj_start.nwk", d / "nj_start.nwk", seed=j)
        for step, extra in (("Step7d_mp_seq_search.py", ["--seed", str(seed)]), ("Step7f_constrain_transitions.py", []),
                            ("Step7g_bootstrap_seeding.py", [])):
            subprocess.run([PY, step, *common, *extra], cwd=REPO, check=True, stdout=subprocess.DEVNULL)
        print(f"[near-optimal] {clone} start {j} done", flush=True)


if __name__ == "__main__":
    main()
