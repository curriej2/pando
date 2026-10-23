#!/usr/bin/env bash
# 56 one-chain tasks of 30_toy.py (approved 2026-10-22, ../CLAUDE.md section 10). Pure CPU, many tasks => -p cpu only.
# Each chain checkpoints every 100 draws (results/toy/taskNN.npz + .json, "n_done"), so partial results are readable.
set -euo pipefail
ROOT=/data1/choij10/justin/pando
mkdir -p "$ROOT/logs"
sbatch -A lesliec -p cpu -c 2 --mem 8G -t 18:00:00 --array=0-55 -J toy_nuts \
  -o "$ROOT/logs/%x-%A_%a.out" --wrap \
  "cd $ROOT && JAX_PLATFORMS=cpu /data1/choij10/justin/envs/pando-hmc/bin/python -u \
   analyses/2026-10_likelihood-engine/src/30_toy.py \$SLURM_ARRAY_TASK_ID"
