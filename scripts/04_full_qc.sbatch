#!/bin/bash
#SBATCH --job-name=full_qc
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
# Step 4: full QC of a finished model, ChromBPNet's `chrombpnet qc` steps (scripts/quick_qc.py) with:
#   - test metrics on the fold's test chromosomes (peaks and background regions);
#   - Tn5 footprints of the bias-free model in all test-chromosome background regions;
#   - profile contribution scores on 30,000 random peaks from all chromosomes (as `chrombpnet qc`, random_state 1234).
# TF-MoDISco is not run here (it holds the GPU for hours on one core): submit scripts/04_modisco.sbatch on the
# output folder with --dependency=afterok:<this job>.
# Reads <results>/models/<run>/<condition>/fold_<k> (finished, done.txt); writes .../fold_<k>/qc/.
# Submit: scripts/submit.sh scripts/04_full_qc.sbatch <condition> <fold> [run, default pilot]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}/scripts/lib.sh"

cond=${1:?usage: 04_full_qc.sbatch <condition> <fold> [run]}
fold=${2:?usage}
run=${3:-pilot}
src=$RESULTS/models/$run/$cond/fold_$fold
[ -f "$src/done.txt" ] || { echo "training not finished: $src" >&2; exit 1; }
out=$src/qc
[ -e "$out/summary.json" ] && { echo "already done: $out" >&2; exit 1; }
mkdir -p "$out"

IMAGE_ENV=("TF_FORCE_GPU_ALLOW_GROWTH=true" "QC_PEAK_SET=all" "QC_MODISCO=0")
echo "full QC of $src on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}', $(date '+%F %T')"
in_image python "$REPO/scripts/quick_qc.py" "$src" "$out" "$RESULTS/$(cfg bigwigs.dir)/${cond}_unstranded.bw" \
  "$RESULTS/$(cfg genome.fasta_plain)" "$RESULTS/$(cfg genome.chrom_sizes)" "$RESULTS/folds/fold_$fold.json" \
  "$RESULTS/nonpeaks/$cond/fold_${fold}_negatives.bed" 30000 100000000
echo "done: $out"
