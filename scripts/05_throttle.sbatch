#!/bin/bash
#SBATCH --job-name=throttle
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
# Step 5: change how many tasks of a training array may run at once, when another job ends. Used to keep the whole run
# at train.max_running GPUs (G, 2026-11-24: don't hog the GPUs): the main wave runs few tasks while the gill wave
# trains, and takes the full number once gill is done.
# With a third argument, another training array: at most <tasks at once> minus that array's running tasks, and never
# fewer than now. After a gill fold's held-out scoring job, this hands the GPU that fold freed to the main wave.
# Submit: scripts/submit.sh --dependency=afterany:<job> scripts/05_throttle.sbatch <array id> <tasks at once> [other array]
set -euo pipefail
array=${1:?usage: 05_throttle.sbatch <array id> <tasks at once> [other array]}
n=${2:?usage}
if [ -n "${3:-}" ]; then
  other=$( { squeue -h -r -j "$3" -t RUNNING 2>/dev/null || true; } | wc -l)
  now=$( { scontrol show job "$array" 2>/dev/null || true; } | grep -o -m1 "ArrayTaskThrottle=[0-9]*" | cut -d= -f2 || true)
  n=$((n - other))
  if [ "$n" -le "${now:-0}" ]; then
    echo "$(date '+%F %T') array $array: $other tasks of $3 running, so it keeps at most $now at once"
    exit 0
  fi
fi
scontrol update JobId="$array" ArrayTaskThrottle="$n"
echo "$(date '+%F %T') array $array: at most $n tasks at once"
scontrol show job "$array" 2>/dev/null | grep -o -m1 "ArrayTaskThrottle=[0-9]*" || true
