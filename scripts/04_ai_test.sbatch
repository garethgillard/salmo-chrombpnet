#!/bin/bash
#SBATCH --job-name=ai_test
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Step 4, allelic imbalance: the test of one model's variant scores (scripts/ai_test.py) at the tissue's het sites,
# held-out chromosomes = the fold's test chromosomes. Needs the counts, the mapping check and the scores
# (scripts/04_vt_score.sbatch on <ai dir>/<tissue>/variants.tsv into <ai dir>/<tissue>/scores_<run>_fold_<k>/).
# Output: <ai dir>/<tissue>/ai_test_<run>_<condition>_fold_<k>.summary.tsv and .sites.tsv.gz.
# Submit: scripts/submit.sh scripts/04_ai_test.sbatch <tissue> <condition> <fold> <run>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissue=${1:?usage: 04_ai_test.sbatch <tissue> <condition> <fold> <run>}
cond=${2:?usage}
fold=${3:?usage}
run=${4:?usage}
dir=$RESULTS/$(cfg allelic_imbalance.dir)/$tissue
IMAGE_ENV=("CUDA_VISIBLE_DEVICES=")
in_image python "$REPO/scripts/ai_test.py" "$dir" "$dir/scores_${run}_fold_$fold/$cond.variant_scores.tsv" \
  "$RESULTS/folds/fold_$fold.json" "$(cfg allelic_imbalance.min_reads)" "$(cfg allelic_imbalance.fdr)" \
  "$dir/ai_test_${run}_${cond}_fold_$fold"
