#!/bin/bash
# k = 30 topology toy (../CLAUDE.md section 11, revised; approved 2026-10-23 for k = 30 only).
# T-C1 (tasks 0-3, likelihood off, 4,000 iterations) and T-D (tasks 4-9, run until 11 h of wall-clock; 12 h limit).
# Wide array of one-chain CPU tasks -> -p cpu only (never lesliec).
cd /data1/choij10/justin/pando
PY=/data1/choij10/justin/envs/pando-hmc/bin/python
SRC=analyses/2026-10_likelihood-engine/src/35_topo_toy.py
sbatch -A lesliec -p cpu -c 2 --mem 8G -t 03:00:00 --array=0-3 -J topo_c1 -o logs/topo_c1-%A_%a.out \
       --wrap "$PY $SRC \$SLURM_ARRAY_TASK_ID"
sbatch -A lesliec -p cpu -c 2 --mem 8G -t 12:00:00 --array=4-9 -J topo_td -o logs/topo_td-%A_%a.out \
       --wrap "$PY $SRC \$SLURM_ARRAY_TASK_ID --hours 11"
# v2 (approved 2026-10-23): subtree slide (14-19), + one re-tuning at iteration 1,000 (20-25); T-C1 for v2b (10-13).
# sbatch -A lesliec -p cpu -c 2 --mem 8G -t 03:00:00 --array=10-13 -J topo_c1v2 -o logs/topo_c1v2-%A_%a.out --wrap "$PY $SRC \$SLURM_ARRAY_TASK_ID"
# sbatch -A lesliec -p cpu -c 2 --mem 8G -t 12:00:00 --array=14-25 -J topo_tdv2 -o logs/topo_tdv2-%A_%a.out --wrap "$PY $SRC \$SLURM_ARRAY_TASK_ID --hours 11"
