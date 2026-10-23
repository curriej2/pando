#!/usr/bin/env bash
# 48 one-dataset-one-profile tasks of 24_profile_shapes.py (approved 2026-10-21, ../CLAUDE.md section 9).
# Pure CPU, many small tasks => -p cpu only (never lesliec; CLAUDE.md "Do not list lesliec ...").
set -euo pipefail
ROOT=/data1/choij10/justin/pando
mkdir -p "$ROOT/logs"
sbatch -A lesliec -p cpu -c 2 --mem 8G -t 1-00:00:00 --array=0-47 -J profile_shapes \
  -o "$ROOT/logs/%x-%A_%a.out" --wrap \
  "cd $ROOT && XLA_FLAGS=--xla_cpu_multi_thread_eigen=false JAX_PLATFORMS=cpu \
   /data1/choij10/justin/envs/pando-hmc/bin/python -u analyses/2026-10_likelihood-engine/src/24_profile_shapes.py \$SLURM_ARRAY_TASK_ID"
