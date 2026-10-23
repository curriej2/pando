#!/bin/bash
# Park's pipeline on every simulated clone in the manifest: 100 array tasks, task i runs every 100th clone from row i.
# Wide array of small CPU tasks -> -p cpu only.
cd /data1/choij10/justin/pando
B=analyses/2026-10_migration-benchmark
sbatch -A lesliec -p cpu -c 1 --mem 4G -t 04:00:00 --array=0-99 -J park_grid -o logs/park_grid-%A_%a.out \
  --wrap "bash $B/src/02_run_park.sh \$(awk -F'\t' -v i=\$SLURM_ARRAY_TASK_ID 'NR>1 && (NR-2)%100==i {print \$1}' $B/results/sims/manifest.tsv)"
