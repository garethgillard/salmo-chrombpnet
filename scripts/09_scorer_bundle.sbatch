#!/bin/bash
#SBATCH --job-name=scorer_bundle
#SBATCH --partition=orion
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1:00:00  # short (longest run so far 7 min): a limit lets SLURM backfill it (G, 2026-11-27)
# Step 9, the scorer files of one model (AGENTS.md Plan step 7; "What to hand back to salmo-snp", items 6, 8, 9):
# ONNX copies of its five bias-free fold models, the reference distributions (peak predictions per fold, held-out
# scores of 100,000 random public SNPs), test SNPs with variant-scorer's scores, and a manifest, for
# scripts/chrombpnet_predict.py (scripts/scorer_bundle.py does the work, in the image, on CPU).
#   - Needs the model's benchmark scoring (06_bench_submit.sh: <results>/benchmark/scores/<model>/fold_<k>/).
#   - Fails unless the scorer, with the new files, reproduces variant-scorer's scores of the test SNPs with both
#     onnxruntime and Keras.
# Output: <results>/<scorer.dir>/<release.version>/<model>/; 07_release.sbatch copies it into the release as scorer/.
# Submit: scripts/submit.sh [--dependency=afterok:<bench scoring jobs>] scripts/09_scorer_bundle.sbatch <model>
# SLURM keeps the script as it was at submission: after changing this file, resubmit the queued jobs.
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 09_scorer_bundle.sbatch <model>}
run=$(cfg train.run)
version=$(cfg release.version)
out=$RESULTS/$(cfg scorer.dir)/$version/$model
bench=$RESULTS/$(cfg benchmark.dir)/scores/$model
for k in 0 1 2 3 4; do
  for f in "$RESULTS/models/$run/$model/fold_$k/models/chrombpnet_nobias.h5" "$bench/fold_$k/$model.variant_scores.tsv" \
    "$bench/fold_$k/$model.peak_scores.tsv"; do
    [ -s "$f" ] || { echo "missing $f (are the model's folds and benchmark scoring finished?)" >&2; exit 1; }
  done
done
head=$(cat "$REPO/.git/HEAD")  # the repository commit, without git (none on compute nodes)
case $head in
  ref:*) ref=${head#ref: }; commit=$(cat "$REPO/.git/$ref" 2>/dev/null || awk -v r="$ref" '$2 == r { print $1 }' "$REPO/.git/packed-refs") ;;
  *) commit=$head ;;
esac
prov=$(printf '{"release_version": "%s", "training_run": "%s", "image": "%s@%s", "variant_scorer_commit": "%s", "repository_commit": "%s", "slurm_job": "%s"}' \
  "$version" "$run" "$(cfg image.repository)" "$(cfg image.digest)" "$(cfg tools.variant_scorer_commit)" "${commit:0:7}" \
  "${SLURM_JOB_ID:-none}")
IMAGE_ENV=("PYTHONPATH=$RESULTS/$(cfg tools.onnx_py39)" "PYTHONUNBUFFERED=1" "TF_CPP_MIN_LOG_LEVEL=2")
echo "$(date '+%F %T') scorer files of $model ($version) on $(hostname), $SLURM_CPUS_PER_TASK CPUs -> $out"
rm -rf "$out.part"
mkdir -p "$(dirname "$out")"
in_image python "$REPO/scripts/scorer_bundle.py" "$model" "$out.part" "$RESULTS/models/$run/$model" "$bench" \
  "$RESULTS/$(cfg benchmark.dir)/caqtl/background.tsv.gz" "$RESULTS/folds" "$RESULTS/$(cfg genome.chrom_sizes)" \
  "$RESULTS/$(cfg genome.fasta_plain)" "$RESULTS/peaks/$model.narrowPeak" "$SCRATCH/work/scorer_stage/$model" "$prov"
rm -rf "$out" && mv "$out.part" "$out"
rm -rf "$SCRATCH/work/scorer_stage/$model"
echo "$(date '+%F %T') done: $out ($(du -sh "$out" | cut -f1))"
