#!/bin/bash
# scripts/submit.sh [sbatch options] <script> [script arguments]
#
# Submits a job from the repository root (so the job finds scripts/lib.sh and config.yaml), under the SLURM
# account in config.yaml (slurm.account),
# writes its log to <results>/logs/<job name>-<job id>.out, adds a line to
# <results>/logs/jobs.tsv (time, job id, command) and prints the job id.
# Time limits (G, 2026-11-27): short jobs with a known run time carry one (--time, about 10x their longest run),
# so SLURM can backfill them into gaps; long jobs that must not be cut off (training, TF-MoDISco, anything
# without a known run time) carry none. The orion and GPU partitions have no default or maximum.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
mkdir -p "$RESULTS/logs"
id=$(sbatch --parsable --account="$(cfg slurm.account)" --output="$RESULTS/logs/%x-%j.out" "$@")
printf '%s\t%s\t%s\n' "$(date '+%F %T')" "$id" "$*" >> "$RESULTS/logs/jobs.tsv"
echo "$id"
