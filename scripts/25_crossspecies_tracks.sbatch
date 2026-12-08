#!/bin/bash
#SBATCH --job-name=xs_tracks
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Predicted tracks (reports/step15_crossspecies.md, "Predicted tracks"), step 1: the full models of
# crossspecies.track_models from fold crossspecies.track_fold over the salmon region crossspecies.track_salmon and its
# trout ortholog crossspecies.track_trout, at base resolution (scripts/crossspecies_tracks.py predict).
# Needs the trout genome from scripts/21_trout_inputs.sbatch.
# Output: <results>/<crossspecies.dir>/tracks/ (<species>.<model>.bw, <species>.windows.tsv.gz, run.<species>.json).
# Submit, within our six GPUs: scripts/submit.sh --nice=1000 scripts/25_crossspecies_tracks.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
top=$RESULTS/$(cfg crossspecies.dir)
out=$top/tracks
rel=$RESULTS/release/$(cfg release.version)
fold=$(cfg crossspecies.track_fold)
models=$(cfg crossspecies.track_models)
[ -s "$top/trout/genome/Omyk_A1.1.chr.fa" ] || { echo "missing the trout genome (21_trout_inputs.sbatch)" >&2; exit 1; }
echo "$(date '+%F %T') predicted tracks ($models, fold $fold) on $(hostname), GPU ${CUDA_VISIBLE_DEVICES:-none}"
IMAGE_ENV=("TF_FORCE_GPU_ALLOW_GROWTH=true")
in_image python "$REPO/scripts/crossspecies_tracks.py" predict "$rel" "$fold" "$models" salmon \
  "$RESULTS/$(cfg genome.fasta_plain)" "$RESULTS/$(cfg genome.chrom_sizes)" "$(cfg crossspecies.track_salmon)" "$out"
in_image python "$REPO/scripts/crossspecies_tracks.py" predict "$rel" "$fold" "$models" trout \
  "$top/trout/genome/Omyk_A1.1.chr.fa" "$top/trout/genome/chrom.sizes" "$(cfg crossspecies.track_trout)" "$out"
echo "$(date '+%F %T') done"
