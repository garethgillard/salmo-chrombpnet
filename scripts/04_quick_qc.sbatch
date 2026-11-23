#!/bin/bash
#SBATCH --job-name=quick_qc
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
# Step 4: quick QC of a pilot model, also while it trains (scripts/quick_qc.py): test metrics, Tn5 footprints of the
# bias-free model in <nf> test background regions (default 4000), and TF-MoDISco on the contribution scores of
# <n> test-chromosome peaks (default 500).
# Reads the run in <scratch>/work/models/<run>/<condition>/fold_<k> (or <results>/models/... once it has finished);
# writes <results>/models/<run>/<condition>/fold_<k>_quickqc/<time>/.
# Submit: scripts/submit.sh scripts/04_quick_qc.sbatch <condition> <fold> [run, default pilot] [n peaks] [nf]
# Or inside a training job's allocation: srun --jobid=<train job> --overlap bash scripts/04_quick_qc.sbatch ...
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}/scripts/lib.sh"

cond=${1:?usage: 04_quick_qc.sbatch <condition> <fold> [run] [n peaks]}
fold=${2:?usage}
run=${3:-pilot}
n=${4:-500}
nf=${5:-4000}
src=$SCRATCH/work/models/$run/$cond/fold_$fold
[ -s "$src/models/chrombpnet.h5" ] || src=$RESULTS/models/$run/$cond/fold_$fold
[ -s "$src/models/chrombpnet.h5" ] || { echo "no checkpoint yet for $run/$cond/fold_$fold" >&2; exit 1; }
out=$RESULTS/models/$run/$cond/fold_${fold}_quickqc/$(date +%Y%m%d_%H%M)
mkdir -p "$out"

IMAGE_ENV=("TF_FORCE_GPU_ALLOW_GROWTH=true")
if [ -z "${CUDA_VISIBLE_DEVICES:-}" ]; then
  c=${SLURM_CPUS_PER_TASK:-4}
  IMAGE_ENV+=("TF_NUM_INTRAOP_THREADS=$c" "TF_NUM_INTEROP_THREADS=2" "OMP_NUM_THREADS=$c" "CUDA_VISIBLE_DEVICES="
              "TF_ENABLE_ONEDNN_OPTS=1")
fi
echo "quick QC of $src on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}', $(date '+%F %T')"
in_image python "$REPO/scripts/quick_qc.py" "$src" "$out" "$RESULTS/$(cfg bigwigs.dir)/${cond}_unstranded.bw" \
  "$RESULTS/$(cfg genome.fasta_plain)" "$RESULTS/$(cfg genome.chrom_sizes)" "$RESULTS/folds/fold_$fold.json" \
  "$RESULTS/nonpeaks/$cond/fold_${fold}_negatives.bed" "$n" "$nf"
echo "done: $out"
