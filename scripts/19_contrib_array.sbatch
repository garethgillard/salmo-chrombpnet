#!/bin/bash
#SBATCH --job-name=contrib
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Contribution-score tracks (AGENTS.md, hand-back item 7; G, 2026-12-08: "Do in parallel the contribution-score
# tracks"). One task runs ChromBPNet's own interpret (chrombpnet.evaluation.interpret.interpret, the first half of
# `chrombpnet contribs_bw`) with the counts head only (-p counts) on one chunk of a model's training peaks, with the
# bias-free model of the fold that held their chromosomes out: the release's copy,
# <results>/release/<release.version>/<model>/folds/fold_<k>/chrombpnet_nobias.h5. ChromBPNet's defaults: DeepSHAP
# against 20 dinucleotide shuffles of each 2,114-bp sequence centred on the peak's summit.
# Output on scratch: <prefix>.counts_scores.h5 (raw, shap and projected_shap, as ChromBPNet writes them),
# <prefix>.interpreted_regions.bed, <prefix>.interpret.args.json, <prefix>.log and <prefix>.done.
# scripts/20_contrib_merge.sbatch makes each model's bigWig from them. A task whose output is complete is skipped.
# Task i runs line i of the task file: <model> <fold> <regions> <prefix> (scripts/19_contrib_tasks.sh).
# Submit, at most six GPUs with our other GPU jobs:
#   scripts/submit.sh --nice=1000 --array=1-<n>%<at once> scripts/19_contrib_array.sbatch <task file>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tasks=${1:?usage: 19_contrib_array.sbatch <task file>}
read -r model fold regions prefix < <(sed -n "${SLURM_ARRAY_TASK_ID:?runs as an array task}p" "$tasks") ||
  { echo "no line $SLURM_ARRAY_TASK_ID in $tasks" >&2; exit 1; }
[ -n "${prefix:-}" ] || { echo "line $SLURM_ARRAY_TASK_ID of $tasks: want <model> <fold> <regions> <prefix>" >&2; exit 1; }
h5=$RESULTS/release/$(cfg release.version)/$model/folds/fold_$fold/chrombpnet_nobias.h5
[ -s "$h5" ] || { echo "missing $h5" >&2; exit 1; }
n=$(wc -l < "$regions")
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID: $model fold $fold, $n peaks ($regions), $(hostname), GPU ${CUDA_VISIBLE_DEVICES:-none}"
if [ -e "$prefix.done" ] && [ -s "$prefix.counts_scores.h5" ] && [ -s "$prefix.interpreted_regions.bed" ]; then
  echo "already done: $prefix"; exit 0
fi
mkdir -p "$(dirname "$prefix")"
rm -f "$prefix".*
IMAGE_ENV=("TF_FORCE_GPU_ALLOW_GROWTH=true")
if ! in_image python -m chrombpnet.evaluation.interpret.interpret -g "$RESULTS/$(cfg genome.fasta_plain)" \
    -r "$regions" -m "$h5" -o "$prefix" -p counts > "$prefix.log" 2>&1; then
  tail -n 20 "$prefix.log" >&2; exit 1
fi
[ -s "$prefix.counts_scores.h5" ] || { echo "FAIL: no $prefix.counts_scores.h5" >&2; exit 1; }
m=$(wc -l < "$prefix.interpreted_regions.bed")
date '+%F %T' > "$prefix.done"
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID done: $m of $n peaks interpreted"
