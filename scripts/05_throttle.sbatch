#!/bin/bash
#SBATCH --job-name=throttle
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
# Step 5: change how many tasks of a training array may run at once, when another job ends. Used to keep the whole run
# at train.max_running GPUs (G, 2026-11-24: don't hog the GPUs): the main wave runs few tasks while the gill wave
# trains, and takes the full number once gill is done.
# Submit: scripts/submit.sh --dependency=afterany:<job> scripts/05_throttle.sbatch <array id> <tasks at once>
set -euo pipefail
array=${1:?usage: 05_throttle.sbatch <array id> <tasks at once>}
n=${2:?usage}
scontrol update JobId="$array" ArrayTaskThrottle="$n"
echo "$(date '+%F %T') array $array: at most $n tasks at once"
scontrol show job "$array" 2>/dev/null | grep -o -m1 "ArrayTaskThrottle=[0-9]*" || true
