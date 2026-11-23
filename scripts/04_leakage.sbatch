#!/bin/bash
#SBATCH --job-name=leakage
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Step 4: Ss4R leakage check (scripts/leakage_metrics.py): a finished model's test metrics split by Ss4R class (LORe
# with partner in training, AORe with partner in training, partner not in training, no block). Needs the model's
# full QC predictions (scripts/04_full_qc.sbatch writes them in its first minutes); CPU only.
# Writes <results>/models/<run>/<condition>/fold_<k>/qc/leakage.tsv.
# Submit: scripts/submit.sh [--dependency=afterok:<full QC job>] scripts/04_leakage.sbatch <condition> <fold> [run]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}/scripts/lib.sh"

cond=${1:?usage: 04_leakage.sbatch <condition> <fold> [run]}
fold=${2:?usage}
run=${3:-pilot}
qc=$RESULTS/models/$run/$cond/fold_$fold/qc
[ -s "$qc/evaluation/chrombpnet_metrics.json" ] || { echo "no QC predictions yet in $qc" >&2; exit 1; }
IMAGE_ENV=("CUDA_VISIBLE_DEVICES=" "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}")
echo "Ss4R leakage check of $cond fold $fold ($run) on $(hostname), $(date '+%F %T')"
in_image python "$REPO/scripts/leakage_metrics.py" "$qc/evaluation/chrombpnet_predictions.h5" \
  "$RESULTS/$(cfg bigwigs.dir)/${cond}_unstranded.bw" "$RESULTS/folds/fold_$fold.test_classes.bed" "$qc/leakage.tsv"
echo "done: $qc/leakage.tsv"
