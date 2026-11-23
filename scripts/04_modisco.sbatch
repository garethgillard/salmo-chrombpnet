#!/bin/bash
#SBATCH --job-name=modisco
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
# Step 4: TF-MoDISco on a QC folder's profile contribution scores (from scripts/04_full_qc.sbatch), on CPU, with
# ChromBPNet's settings (`modisco motifs -n 50000 -w 500`, report against ChromBPNet's motif database).
# Submit: scripts/submit.sh --dependency=afterok:<full QC job> scripts/04_modisco.sbatch <qc folder>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}/scripts/lib.sh"

qc=${1:?usage: 04_modisco.sbatch <qc folder>}
idir=$qc/auxiliary/interpret_subsample
scores=$idir/chrombpnet_nobias.profile_scores.h5
[ -s "$scores" ] || { echo "no contribution scores: $scores" >&2; exit 1; }
c=${SLURM_CPUS_PER_TASK:-4}
IMAGE_ENV=("CUDA_VISIBLE_DEVICES=" "OMP_NUM_THREADS=$c" "NUMBA_NUM_THREADS=$c")
echo "TF-MoDISco on $scores, $(hostname), $(date '+%F %T')"
in_image modisco motifs -i "$scores" -n 50000 -o "$idir/modisco_results_profile_scores.h5" -w 500
in_image bash -c 'modisco report -i "$1" -o "$2" -m "$(python -c "from chrombpnet.data import DefaultDataFile, get_default_data_path as p; print(p(DefaultDataFile.motifs_meme))")"' \
  _ "$idir/modisco_results_profile_scores.h5" "$qc/evaluation/modisco_profile"
echo "done: $qc/evaluation/modisco_profile"
