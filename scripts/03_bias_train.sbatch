#!/bin/bash
#SBATCH --job-name=bias_train
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
# Step 3: train and check the standard bias model for one fold: `chrombpnet bias pipeline` on the pooled dataset
# (its bigwig, its foreground peaks and the background regions matched to them; ChromBPNet's defaults; bias
# threshold factor from config.yaml). The pipeline trains on background regions with few reads, then writes its QC report: the model
# must learn the Tn5 motif and no TF motif.
# Works in scratch; copies the finished run to <results>/<bias.dir>/fold_<k>/ (models/bias.h5, logs/, evaluation/
# with overall_report.html, auxiliary/).
# Submit: scripts/submit.sh scripts/03_bias_train.sbatch <fold>
# On a CPU node instead (much slower, about 0.75 s per training step on 64 CPUs):
#   scripts/submit.sh --partition=orion --gres=none --cpus-per-task=64 scripts/03_bias_train.sbatch <fold>
# Second argument: another name for the run's folder (default fold_<k>). BIAS_SKIP_IF=<file>: do nothing if that
# file exists when the job starts (for a GPU job queued beside a CPU job for the same fold).
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

fold=${1:?usage: 03_bias_train.sbatch <fold> [name of a test run] [extra chrombpnet options]}
run=${2:-fold_$fold}
shift $(($# > 1 ? 2 : 1))
bias=$RESULTS/$(cfg bias.dir)
peaks=${BIAS_PEAKS:-$bias/peaks_foreground.narrowPeak}
nonpeaks=${BIAS_NONPEAKS:-$bias/nonpeaks/fold_${fold}_negatives.bed}
bigwig=${BIAS_BIGWIG:-$RESULTS/$(cfg bigwigs.dir)/pool_unstranded.bw}
final=$bias/$run
work=$SCRATCH/work/bias/$run
for f in "$peaks" "$nonpeaks" "$bigwig"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }; done
if [ -s "$final/models/bias.h5" ] && [ -s "$final/done.txt" ]; then echo "done already: $final"; exit 0; fi
if [ -n "${BIAS_SKIP_IF:-}" ] && [ -e "$BIAS_SKIP_IF" ]; then echo "not needed: $BIAS_SKIP_IF exists"; exit 0; fi
rm -rf "$work"
mkdir -p "$work"

IMAGE_ENV=("CHROMBPNET_BIGWIG=$bigwig")
if [ -z "${CUDA_VISIBLE_DEVICES:-}" ]; then      # no GPU: keep TensorFlow to the job's CPUs
  n=${SLURM_CPUS_PER_TASK:-4}
  IMAGE_ENV+=("TF_NUM_INTRAOP_THREADS=$n" "TF_NUM_INTEROP_THREADS=2" "OMP_NUM_THREADS=$n" "CUDA_VISIBLE_DEVICES="
              "TF_ENABLE_ONEDNN_OPTS=1")   # oneDNN: about twice as fast on CPU (tested 2026-11-21)
fi
for v in ${BIAS_ENV:-}; do IMAGE_ENV+=("$v"); done   # extra NAME=value settings for the container, for tests
echo "bias model $run: fold $fold on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}', started $(date '+%F %T')"
echo "  peaks $(wc -l < "$peaks"), background regions $(wc -l < "$nonpeaks"), bigwig $bigwig"

in_image python "$REPO/scripts/chrombpnet_with_bigwig.py" bias pipeline \
  -itag "$bias/pool.tsv" -d ATAC \
  -g "$RESULTS/$(cfg genome.fasta_plain)" -c "$RESULTS/$(cfg genome.chrom_sizes)" \
  -p "$peaks" -n "$nonpeaks" -fl "$RESULTS/folds/fold_$fold.json" \
  -b "$(cfg bias.threshold_factor)" -o "$work" "$@"

[ -s "$work/models/bias.h5" ] || { echo "FAIL: no bias model" >&2; exit 1; }
rm -f "$work/auxiliary/data_unstranded.bw"      # the link to the shared bigwig
rm -rf "$final"
mkdir -p "$final"
cp -r "$work"/. "$final"/
echo "finished $(date '+%F %T') by job ${SLURM_JOB_ID:-none} on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}'" > "$final/done.txt"
rm -rf "$work"
echo "done: $final"
