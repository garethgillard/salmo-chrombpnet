#!/bin/bash
#SBATCH --job-name=null
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G  # about 50 GB expected for a 1,000,000-variant null (reports/step11_significance.md)
# Significance: the full null runs as one array, one fold model a task (G, 2026-11-29: "Two GPUs now, Gill first").
# Task i runs line i of the task file: <model> <fold> [<layer name> <layer list>]:
#   1. scripts/11_null.sbatch <model> <fold> <null.total_shuf> <results>/<null.dir>/<release.version>/<model>: the
#      fold's null of null.total_shuf dinucleotide-shuffled variants, with the 100,000 random public SNPs' own scores;
#   2. with a layer, that layer's SNPs scored against the null just made (-sh), into .../<model>/<layer name>/.
# A task that is run again resumes: variant-scorer reuses a null table, and peak predictions, whose ids match.
# No time limit (hours a task; G's rule for long jobs).
# Submit: scripts/submit.sh --nice=1000 --array=1-<n>%<at once> scripts/11_null_array.sbatch <task file>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tasks=${1:?usage: 11_null_array.sbatch <task file>}
read -r model fold layer list < <(sed -n "${SLURM_ARRAY_TASK_ID:?runs as an array task}p" "$tasks") ||
  { echo "no line $SLURM_ARRAY_TASK_ID in $tasks" >&2; exit 1; }
out=$RESULTS/$(cfg null.dir)/$(cfg release.version)/$model
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID: $model fold $fold${layer:+, then layer $layer ($list)}"
bash "$REPO/scripts/11_null.sbatch" "$model" "$fold" "$(cfg null.total_shuf)" "$out"
if [ -n "${layer:-}" ]; then
  bash "$REPO/scripts/11_null.sbatch" "$model" "$fold" sh "$out/fold_$fold.variant_scores.shuffled.tsv" "$out/$layer" "$list"
fi
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID done"
