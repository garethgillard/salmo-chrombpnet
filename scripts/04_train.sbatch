#!/bin/bash
#SBATCH --job-name=train
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
# Steps 4 and 5: train one condition's ChromBPNet model for one fold with `chrombpnet train` (training only; the QC
# is scripts/04_quick_qc.sbatch, 04_full_qc.sbatch and 04_modisco.sbatch, so the GPU is not held during the long CPU
# motif discovery; the full run's array, scripts/05_train.sbatch, calls this script and then its QC).
#   - Inputs: the cut-site bigwig (<results>/bigwigs/<name>_unstranded.bw, scripts/03_bigwig.sbatch), training
#     peaks (<results>/peaks/<name>.narrowPeak), background regions (<results>/nonpeaks/<name>/fold_<k>_negatives.bed),
#     the fold, and the standard bias model of that fold (<results>/<bias.dir>/fold_<k>/models/bias.h5).
#   - <name> is a condition, or a merged model of models.tsv (config.yaml train.models, G 2026-11-24), whose inputs
#     scripts/05_model_inputs.sbatch makes under the same names.
#   - ChromBPNet's defaults otherwise (512 filters, 8 dilated layers, input 2114 bp, output 1000 bp, jitter 500,
#     10% background regions per epoch, up to 50 epochs, early stop after 5).
#   - TF_FORCE_GPU_ALLOW_GROWTH: TensorFlow takes GPU memory as it needs it, so a QC step can share the GPU
#     (srun --jobid=<this job> --overlap).
# Works in <scratch>/work/models/<run>/<condition>/fold_<k> (the QC can read checkpoints there while it trains), then
# copies the run to <results>/models/<run>/<condition>/fold_<k>/.
# Submit: scripts/submit.sh scripts/04_train.sbatch <condition> <fold> [run name, default pilot] [extra options]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

cond=${1:?usage: 04_train.sbatch <condition> <fold> [run] [extra chrombpnet options]}
fold=${2:?usage: 04_train.sbatch <condition> <fold> [run] [extra chrombpnet options]}
run=${3:-pilot}
shift $(($# > 2 ? 3 : 2))
peaks=$RESULTS/peaks/$cond.narrowPeak   # samples.tsv peaks for a condition
nonpeaks=$RESULTS/nonpeaks/$cond/fold_${fold}_negatives.bed
# The BAM is not read (see below). A merged model has none, so its first condition's BAM fills the argument.
bam=$RESULTS/bams/$cond.bam
[ -s "$bam" ] || bam=$RESULTS/bams/$(awk -F'\t' -v m="$cond" 'NR > 1 && $1 == m { split($3, a, ","); print a[1] }' \
  "$REPO/$(cfg train.models)").bam
peaks=${TRAIN_PEAKS:-$peaks}; nonpeaks=${TRAIN_NONPEAKS:-$nonpeaks}   # overrides, for tests
bigwig=$RESULTS/$(cfg bigwigs.dir)/${cond}_unstranded.bw
bias=$RESULTS/$(cfg bias.dir)/fold_$fold/models/bias.h5
work=$SCRATCH/work/models/$run/$cond/fold_$fold
final=$RESULTS/models/$run/$cond/fold_$fold
for f in "$peaks" "$nonpeaks" "$bigwig" "$bias" "$bam"; do
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
done
if [ -s "$final/done.txt" ]; then echo "done already: $final"; exit 0; fi
rm -rf "$work"
mkdir -p "$(dirname "$work")"

IMAGE_ENV=("CHROMBPNET_BIGWIG=$bigwig" "TF_FORCE_GPU_ALLOW_GROWTH=true")
if [ -z "${CUDA_VISIBLE_DEVICES:-}" ]; then
  n=${SLURM_CPUS_PER_TASK:-4}
  IMAGE_ENV+=("TF_NUM_INTRAOP_THREADS=$n" "TF_NUM_INTEROP_THREADS=2" "OMP_NUM_THREADS=$n" "CUDA_VISIBLE_DEVICES="
              "TF_ENABLE_ONEDNN_OPTS=1")
fi
echo "model $run/$cond/fold_$fold on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}', started $(date '+%F %T')"
echo "  peaks $(wc -l < "$peaks"), background regions $(wc -l < "$nonpeaks"), bias model $bias"

# -ibam is required by the command line but not read: the wrapper links the bigwig made from it instead
in_image python "$REPO/scripts/chrombpnet_with_bigwig.py" train \
  -ibam "$bam" -d ATAC \
  -g "$RESULTS/$(cfg genome.fasta_plain)" -c "$RESULTS/$(cfg genome.chrom_sizes)" \
  -p "$peaks" -n "$nonpeaks" -fl "$RESULTS/folds/fold_$fold.json" -b "$bias" -o "$work" "$@"

[ -s "$work/models/chrombpnet_nobias.h5" ] || { echo "FAIL: no chrombpnet_nobias.h5" >&2; exit 1; }
rm -f "$work/auxiliary/data_unstranded.bw"      # the link to the shared bigwig
rm -rf "$final"
mkdir -p "$final"
cp -r "$work"/. "$final"/
echo "finished $(date '+%F %T') by job ${SLURM_JOB_ID:-none} on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}'" > "$final/done.txt"
echo "done: $final"
