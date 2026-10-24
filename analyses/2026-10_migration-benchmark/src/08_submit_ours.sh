#!/bin/bash
# Step 4 + dating arm (engine CLAUDE.md §12; benchmark CLAUDE.md "Dating APPROVED"): our sampler at k = 166, r and c fixed.
# Usage: 08_submit_ours.sh VERSION [all|dating]   (v1 | v2a | v2b, chosen at the topology toy's 4 h read under Justin's step-4 rule)
#   counting: 96 tasks = 24 clones x 4 chains (04_ours.py TASK)
#   dating:   16 oracle chains on the 4 early single-founder clones + 32 misspecified-prior chains (rho x10, x0.1;
#             chains 0 and 2) on all 8 -- task list results/sims/dating_tasks.tsv (clone, chain, rho_mult)
# Probe 2228494: peak RSS 3.3 G at k = 166 -> 6 G. 2 cores, 48 h wall, 46 h sampling cap. Wide CPU array -> -p cpu only.
set -e
V=${1:?version}
cd /data1/choij10/justin/pando
B=analyses/2026-10_migration-benchmark
PY=/data1/choij10/justin/envs/pando-hmc/bin/python
L=$B/results/sims/dating_tasks.tsv
{ for c in $(cat $B/results/sims/dating_early.txt); do for ch in 0 1 2 3; do echo -e "$c\t$ch\t1"; done; done
  for c in $(cat $B/results/sims/dating_clones.txt); do for m in 10 0.1; do for ch in 0 2; do echo -e "$c\t$ch\t$m"; done; done; done; } > $L
ND=$(($(wc -l < $L) - 1))
[ "${2:-all}" = dating ] || sbatch -A lesliec -p cpu -c 2 --mem 6G -t 2-00:00:00 --array=0-95 -J ours_count -o logs/ours_count-%A_%a.out \
  --wrap "$PY -u $B/src/04_ours.py \$SLURM_ARRAY_TASK_ID --version $V --hours 46"
sbatch -A lesliec -p cpu -c 2 --mem 6G -t 2-00:00:00 --array=0-$ND -J ours_date -o logs/ours_date-%A_%a.out \
  --wrap "set -- \$(sed -n \"\$((SLURM_ARRAY_TASK_ID+1))p\" $L); $PY -u $B/src/04_ours.py --clone \$1 --chain \$2 --rho-mult \$3 --version $V --hours 46"
