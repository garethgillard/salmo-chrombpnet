#!/bin/bash
#SBATCH --job-name=null_scorer
#SBATCH --partition=orion
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# Significance, the scorer's files of one model (salmo-snp docs/CHROMBPNET.md, "Significance: p-values against a
# shuffled null", What to make 4), once its five nulls are made (scripts/11_null_array.sbatch):
#   1. variant-scorer (config.yaml tools.variant_scorer, pinned commit) scores the release's test SNPs again, each with
#      its fold model and -sh <that fold's null>, Keras on CPU, without peaks (the p-values of logFC, |logFC| and JSD
#      don't use them): their logfc.pval, abs_logfc.pval and jsd.pval;
#   2. scripts/null_bundle.py writes null.npz, manifest.json (with its null block), test_variants.tsv (with those
#      p-values) and chrombpnet_predict.py, and runs the scorer's --self-test on the release staged with them, with
#      onnxruntime and with Keras.
# Output: <null dir>/scorer/ (the files the release's scorer/ gains or that change), <null dir>/test_scores/.
# Publishing them in the release is a separate step, with G's go-ahead.
# Submit: scripts/submit.sh [--dependency=afterok:<null tasks>] scripts/13_null_scorer.sbatch <model> [<null dir>]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 13_null_scorer.sbatch <model> [<null dir>]}
version=$(cfg release.version)
null_dir=${2:-$RESULTS/$(cfg null.dir)/$version/$model}
rel=$RESULTS/release/$version/$model
vs=$RESULTS/$(cfg tools.variant_scorer)
case "$(cat "$vs/.git/HEAD")" in "$(cfg tools.variant_scorer_commit)"*) ;; *) false ;; esac ||   # no git on compute nodes
  { echo "variant-scorer is not at commit $(cfg tools.variant_scorer_commit)" >&2; exit 1; }
tests=$null_dir/test_scores
mkdir -p "$tests"
echo "$(date '+%F %T') $model: scorer p-value files from $null_dir, on $(hostname), $SLURM_CPUS_PER_TASK CPUs"
IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "PYTHONUNBUFFERED=1" "TF_CPP_MIN_LOG_LEVEL=2")
for k in 0 1 2 3 4; do
  shuf=$null_dir/fold_$k.variant_scores.shuffled.tsv
  [ -s "$shuf" ] || { echo "no null of fold $k: $shuf" >&2; exit 1; }
  awk -F'\t' -v OFS='\t' -v k="$k" 'NR > 1 && $5 == k { print "chr" $1, $2, $3, $4, $1 "_" $2 "_" $3 "_" $4 }' \
    "$rel/scorer/test_variants.tsv" > "$tests/fold_$k.variants.tsv"
  rm -f "$tests/fold_$k".chr*.variant_scores.tsv
  in_image python "$vs/src/variant_scoring.per_chrom.py" -l "$tests/fold_$k.variants.tsv" -sc chrombpnet \
    -g "$RESULTS/$(cfg genome.fasta_plain)" -s "$RESULTS/$(cfg genome.chrom_sizes)" \
    -m "$rel/folds/fold_$k/chrombpnet_nobias.h5" -o "$tests/fold_$k" --no_hdf5 -sh "$shuf" --merge \
    > "$tests/fold_$k.log" 2>&1 || { tail -20 "$tests/fold_$k.log" >&2; exit 1; }
  echo "$(date '+%F %T') fold $k: $(($(wc -l < "$tests/fold_$k.variant_scores.tsv") - 1)) test SNPs scored against the null"
done
head=$(cat "$REPO/.git/HEAD")  # the repository commit, without git (none on compute nodes)
case $head in
  ref:*) ref=${head#ref: }; commit=$(cat "$REPO/.git/$ref" 2>/dev/null || awk -v r="$ref" '$2 == r { print $1 }' "$REPO/.git/packed-refs") ;;
  *) commit=$head ;;
esac
prov=$(printf '{"total_shuf": %s, "random_seed": %s, "variant_scorer_commit": "%s", "image": "%s@%s", "repository_commit": "%s", "slurm_job": "%s", "created": "%s"}' \
  "$(cfg null.total_shuf)" "$(cfg null.random_seed)" "$(cfg tools.variant_scorer_commit)" "$(cfg image.repository)" \
  "$(cfg image.digest)" "${commit:0:7}" "${SLURM_JOB_ID:-none}" "$(date '+%F %T')")
IMAGE_ENV=("PYTHONPATH=$RESULTS/$(cfg tools.onnx_py39)" "PYTHONUNBUFFERED=1" "TF_CPP_MIN_LOG_LEVEL=2")
rm -rf "$null_dir/scorer.part"
in_image python "$REPO/scripts/null_bundle.py" "$model" "$rel" "$null_dir" "$tests" "$null_dir/scorer.part" \
  "$SCRATCH/work/null_stage/$model" "$RESULTS/$(cfg null.dir)/random_public.variants.tsv" \
  "$RESULTS/$(cfg genome.fasta_plain)" "$prov"
rm -rf "$null_dir/scorer" && mv "$null_dir/scorer.part" "$null_dir/scorer"
rm -rf "$SCRATCH/work/null_stage/$model"
echo "$(date '+%F %T') done: $null_dir/scorer ($(du -sh "$null_dir/scorer" | cut -f1))"
