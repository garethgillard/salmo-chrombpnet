#!/bin/bash
#SBATCH --job-name=deepfarm_compare
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 4, DeepFARM baseline: ChromBPNet against DeepFARM on the caQTL and allelic-imbalance tests
# (scripts/deepfarm_compare.py).
#   <condition> [scores dir]: the full run's <condition> models, with whichever folds' held-out scores exist in
#     <results>/variant_tests/deepfarm/<scores dir>/fold_<k>/ (default chrombpnet; chrombpnet_cpu for the CPU scores of
#     scripts/04_deepfarm.sbatch). Output: <results>/variant_tests/deepfarm/compare_<condition>[_<scores dir>].*
#   pilot: the pilot's Liver_Immature_Female fold 4 model, from the scores the earlier tests made (the caQTL list and
#     the allelic-imbalance list), kept to fold 4's test chromosomes so that every ChromBPNet score is held out.
#     Output: <results>/variant_tests/deepfarm/compare_pilot_Liver_Immature_Female.*
# Submit: scripts/submit.sh scripts/04_deepfarm_compare.sbatch <condition> [scores dir] | pilot
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
arg=${1:?usage: 04_deepfarm_compare.sbatch <condition> | pilot}
d=$RESULTS/variant_tests/deepfarm
py=$RESULTS/$(cfg tools.snpscore_venv)/bin/python
if [ "$arg" = pilot ]; then
  cond=Liver_Immature_Female
  dir=$d/chrombpnet_pilot
  mkdir -p "$dir/fold_4"
  chroms=$(python3 -c "import json, sys; print(' '.join(json.load(open(sys.argv[1]))['test']))" "$RESULTS/folds/fold_4.json")
  awk -F'\t' -v c=" $chroms " 'FNR == 1 { if (NR == 1) print; next } index(c, " " $1 " ") && !seen[$5]++' \
    "$RESULTS/variant_tests/fold_4/scores/$cond.variant_scores.tsv" \
    "$RESULTS/allelic_imbalance/Liver/scores_pilot_fold_4/$cond.variant_scores.tsv" > "$dir/fold_4/$cond.variant_scores.tsv"
  echo "pilot scores on fold 4's test chromosomes ($chroms): $(($(wc -l < "$dir/fold_4/$cond.variant_scores.tsv") - 1)) SNPs"
  "$py" "$REPO/scripts/deepfarm_compare.py" "$RESULTS" "$cond" "$d/compare_pilot_$cond" "$dir"
elif [ -n "${2:-}" ]; then
  "$py" "$REPO/scripts/deepfarm_compare.py" "$RESULTS" "$arg" "$d/compare_${arg}_$2" "$d/$2"
else
  "$py" "$REPO/scripts/deepfarm_compare.py" "$RESULTS" "$arg" "$d/compare_$arg"
fi
