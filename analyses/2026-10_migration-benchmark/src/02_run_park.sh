#!/bin/bash
# 02_run_park.sh CLONE [CLONE ...] -- Park's published lineage steps on simulated clones, unchanged (repo
# github.com/choi-junhong/lung-xenograft-lineage @ 01b7629, cloned to /data1/choij10/justin/tools; config.yaml points its
# work dir at ../park_out). Steps 7b distance -> 7c NJ start (R ape) -> 7d NNI sequential parsimony -> 7f lambda-frontier ->
# 7g tape bootstrap + automated seeding count. Skipped: 7e (needs other clones), 7h/7i/8* (not part of the count).
# Approved 2026-10-23 (engine CLAUDE.md section 12). Inputs written by 01_simulate.py.
set -euo pipefail
REPO=/data1/choij10/justin/tools/lung-xenograft-lineage
PY=/data1/choij10/justin/envs/park-cass/bin/python
module load R/4.3.0 >/dev/null 2>&1 || true
export R_LIBS_USER=/data1/choij10/justin/envs/R-park-lib
cd "$REPO"
for CLONE in "$@"; do
  T0=$(date +%s)
  $PY Step7b_lcp_distance.py --clone "$CLONE" --group Sim
  Rscript Step7c_nj_start_tree.R --clone "$CLONE" --group Sim
  $PY Step7d_mp_seq_search.py --clone "$CLONE" --group Sim
  $PY Step7f_constrain_transitions.py --clone "$CLONE" --group Sim
  $PY Step7g_bootstrap_seeding.py --clone "$CLONE" --group Sim
  echo "[park] $CLONE done in $(( $(date +%s) - T0 )) s"
done
