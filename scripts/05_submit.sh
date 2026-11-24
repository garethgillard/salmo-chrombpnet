#!/bin/bash
# Step 5: submit the full run: the training array (scripts/05_train.sbatch, one task per line of
# <results>/models/<run>/tasks.tsv from scripts/05_tasks.sh, at most train.max_running at once), and for each task of
# fold train.motif_fold a CPU TF-MoDISco job (scripts/04_modisco.sbatch) that starts when that task succeeds.
# Usage: scripts/05_submit.sh [sbatch dependency for the array, e.g. afterany:<bigwig job ids>]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
run=$(cfg train.run)
tasks=$RESULTS/models/$run/tasks.tsv
n=$(wc -l < "$tasks")
[ "$n" -gt 0 ] || { echo "no tasks in $tasks" >&2; exit 1; }
dep=()
[ -n "${1:-}" ] && dep=(--dependency="$1")
array=$(scripts/submit.sh --job-name="$run" "${dep[@]}" --array="1-$n%$(cfg train.max_running)" scripts/05_train.sbatch)
echo "training array $array: $n tasks, at most $(cfg train.max_running) at once"
awk -F'\t' -v f="$(cfg train.motif_fold)" '$2 == f { print NR "\t" $1 }' "$tasks" | while IFS=$'\t' read -r i cond; do
  m=$(scripts/submit.sh --job-name="modisco_$cond" --dependency="afterok:${array}_$i" scripts/04_modisco.sbatch \
      "$RESULTS/models/$run/$cond/fold_$(cfg train.motif_fold)/qc")
  echo "  TF-MoDISco $cond: job $m after task $i"
done
