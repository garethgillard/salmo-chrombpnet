#!/bin/bash
#SBATCH --job-name=public
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G  # stage 1's 250,000-SNP tasks peak at 8 GB (the array ran at 24 GB)
#SBATCH --time=1:30:00  # stage 1's 250,000-SNP tasks took 54.5-65 min on a GPU; a limit lets SLURM backfill them
# Public SNP effects for salmo-snp (G, 2026-12-02: "Yes start the public SNP scoring"; the lists from
# scripts/16_public_list.sbatch): one SNP list scored by one fold model against that fold's null of 1,000,000
# dinucleotide-shuffled variants, as the nulls' layers were (scripts/11_null.sbatch <model> <fold> sh ...:
# variant-scorer 0e1e341, both strands averaged, the null run's peak predictions reused), so every SNP gets logFC,
# |logFC|, JSD, the active-allele quantile and their p-values.
# Task i runs line i of the task file: <model> <fold> <list> <out dir>; output <out dir>/fold_<k>.variant_scores.tsv
# and fold_<k>.log (time-stamped lines, for timing). A task whose output is there already is skipped.
# Time limit 1:30 (G's rule for short jobs with a known run time): stage 1 ran without one until 4 December, and then
# none of its tasks could start beside other users' jobs. With 6 h still none did, as SLURM's backfill can only fit a
# task into the time before another job's planned start on a node; 3 h let them start, and from 11:31 that day the
# GPU tasks ran at 1:30 and the short last chunks at 0:45, none cut off. Stage 1's 370 GPU tasks took 54.5-65 min
# (full chunks of 250,000 SNPs) and about 20 min (the last chunks).
# On CPU nodes, as stage 1's DevMap models ran (reports/step13_public_snps.md): -p orion --gres=none -c 32 --mem=10G
# --time=30:00:00, at most 24 tasks at once; a full task took 10.2-17.6 h on busy nodes, peak memory 6 GB.
# Task files: scripts/17_public_tasks.sh. Submit, at most six GPUs with our other GPU jobs:
#   scripts/submit.sh --nice=1000 --array=1-<n>%<at once> scripts/17_public_array.sbatch <task file>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tasks=${1:?usage: 17_public_array.sbatch <task file>}
read -r model fold list out < <(sed -n "${SLURM_ARRAY_TASK_ID:?runs as an array task}p" "$tasks") ||
  { echo "no line $SLURM_ARRAY_TASK_ID in $tasks" >&2; exit 1; }
[ -n "${out:-}" ] || { echo "line $SLURM_ARRAY_TASK_ID of $tasks: want <model> <fold> <list> <out dir>" >&2; exit 1; }
null=$RESULTS/$(cfg null.dir)/$(cfg release.version)/$model/fold_$fold.variant_scores.shuffled.tsv
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID: $model fold $fold, $(wc -l < "$list") SNPs ($list) -> $out"
res=$out/fold_$fold.variant_scores.tsv
if [ -s "$res" ] && [ "$(($(wc -l < "$res") - 1))" -ge "$(($(wc -l < "$list") - 10))" ]; then
  echo "already scored: $res"; exit 0
fi
bash "$REPO/scripts/11_null.sbatch" "$model" "$fold" sh "$null" "$out" "$list"
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID done"
