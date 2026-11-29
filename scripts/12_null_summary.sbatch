#!/bin/bash
#SBATCH --job-name=null_summary
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
# Significance: what one model's five nulls give (scripts/null_summary.py), once they are made
# (scripts/11_null_array.sbatch): variant-scorer's variant_summary_across_folds.py (mean scores, geometric-mean
# p-values) over the five folds' scores of the 100,000 random public SNPs and, when given, of a score layer's SNPs;
# then their held-out p-values, the shares with P < 0.01 and P < 0.05, the null's quantiles, and the published score
# file again with pvalue and jsd_pvalue.
# Output: <null dir>/all.mean.variant_scores.tsv, heldout.variant_scores.tsv.gz, summary.json, summary.md; the same
# under <null dir>/<layer>/, with the score file (and its .sha256).
# Submit: scripts/submit.sh [--dependency=afterok:<null tasks>] scripts/12_null_summary.sbatch <model>
#         [<layer name> <published score file>]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 12_null_summary.sbatch <model> [<layer name> <published score file>]}
layer=${2:-}
published=${3:-}
version=$(cfg release.version)
null_dir=${NULL_DIR:-$RESULTS/$(cfg null.dir)/$version/$model}  # NULL_DIR: another folder, for tests
rel=$RESULTS/release/$version/$model
vs=$RESULTS/$(cfg tools.variant_scorer)
IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "PYTHONUNBUFFERED=1")
echo "$(date '+%F %T') $model: summary of $null_dir${layer:+ and its layer $layer} on $(hostname)"
for d in "$null_dir" ${layer:+"$null_dir/$layer"}; do
  in_image python "$vs/src/variant_summary_across_folds.py" -sd "$d" \
    -sl fold_0.variant_scores.tsv fold_1.variant_scores.tsv fold_2.variant_scores.tsv fold_3.variant_scores.tsv \
    fold_4.variant_scores.tsv -o "$d/all" -sc chrombpnet > "$d/all.mean.log" 2>&1 ||
    { tail -20 "$d/all.mean.log" >&2; exit 1; }
  echo "$(date '+%F %T') $d/all.mean.variant_scores.tsv: $(($(wc -l < "$d/all.mean.variant_scores.tsv") - 1)) SNPs"
done
in_image python "$REPO/scripts/null_summary.py" "$model" "$rel" "$null_dir" ${layer:+"$layer" "$published"}
echo "$(date '+%F %T') done: $null_dir/summary.md"
