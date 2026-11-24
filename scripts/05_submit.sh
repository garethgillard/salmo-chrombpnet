#!/bin/bash
# Step 5: submit one wave of the full run: the training array (scripts/05_train.sbatch, one task per line of
# <results>/models/<run>/tasks_<wave>.tsv from scripts/05_tasks.sh, at most <throttle> at once), and for each task of
# fold train.motif_fold a CPU TF-MoDISco job (scripts/04_modisco.sbatch) that starts when that task succeeds.
#   - The array runs at Nice 1000: other users' queued GPU jobs, and this project's short scoring jobs, take a freed
#     GPU before its next task (G, 2026-11-24: "try not to hog all the gpus if there are queued jobs").
#   - Models with train_mem_gb in models.tsv get that memory instead of the script's 64 GB (scontrol, per task).
#   - Start order is models.tsv's: each model's tasks get Nice 1000 x (its row - 1), at least 1000 (scontrol, per
#     task). SLURM starts pending tasks by priority, which grows with the time a task has been able to start ("age";
#     1,000 points are about 17 hours on Orion: PriorityWeightAge 10000 over 7 days), and breaks ties by job ID. At one
#     Nice, Brain, head kidney, a DevMap task and Muscle were ahead of Liver (2026-11-24).
#   - The wave is recorded in <results>/models/<run>/arrays.tsv (wave, array id, tasks file), which
#     scripts/06_bench_submit.sh reads.
# Usage: scripts/05_submit.sh <wave> <throttle> [sbatch dependency for the array, e.g. afterok:<job id>]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
wave=${1:?usage: 05_submit.sh <wave> <throttle> [dependency]}
throttle=${2:?usage}
run=$(cfg train.run)
tasks=$RESULTS/models/$run/tasks_$wave.tsv
n=$(wc -l < "$tasks")
[ "$n" -gt 0 ] || { echo "no tasks in $tasks" >&2; exit 1; }
dep=()
[ -n "${3:-}" ] && dep=(--dependency="$3")
array=$(scripts/submit.sh --job-name="${run}_$wave" --nice=1000 --export="ALL,TRAIN_TASKS=$tasks" "${dep[@]}" \
        --array="1-$n%$throttle" scripts/05_train.sbatch)
printf '%s\t%s\t%s\n' "$wave" "$array" "$tasks" >> "$RESULTS/models/$run/arrays.tsv"
echo "training array $array ($wave): $n tasks, at most $throttle at once"
# per-model memory
awk -F'\t' 'NR == FNR { if (FNR > 1 && $5 != "") mem[$1] = $5; next } ($1 in mem) { print FNR "\t" mem[$1] }' \
  "$(cfg train.models)" "$tasks" | while IFS=$'\t' read -r i gb; do
  scontrol update JobId="${array}_$i" MinMemoryNode=$((gb * 1024))
  echo "  task $i: ${gb} GB"
done
# start order (header)
awk -F'\t' 'NR == FNR { if (FNR > 1) row[$1] = FNR - 1; next } ($1 in row) && row[$1] > 2 { print FNR "\t" 1000 * (row[$1] - 1) }' \
  "$(cfg train.models)" "$tasks" | while IFS=$'\t' read -r i nice; do
  scontrol update JobId="${array}_$i" Nice="$nice"
done
echo "  start order: models.tsv's (Nice 1000 x (row - 1), at least 1000)"
awk -F'\t' -v f="$(cfg train.motif_fold)" '$2 == f { print NR "\t" $1 }' "$tasks" | while IFS=$'\t' read -r i m; do
  j=$(scripts/submit.sh --job-name="modisco_$m" --dependency="afterok:${array}_$i" scripts/04_modisco.sbatch \
      "$RESULTS/models/$run/$m/fold_$(cfg train.motif_fold)/qc")
  printf '%s\t%s\n' "$m" "$j" >> "$RESULTS/models/$run/modisco_jobs.tsv"
  echo "  TF-MoDISco $m: job $j after task $i"
done
