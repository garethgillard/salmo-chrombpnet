#!/bin/bash
# Score your own SNPs with the released models, on Orion: checks the inputs and submits scripts/10_predict.sbatch.
# Usage: scripts/predict.sh [--gpu] [--models Gill[,Liver,...]] [--all-folds] [--top N] [--no-plots] <variants> <out dir>
#   <variants>  a VCF (.vcf, .vcf.gz), or a table with chrom, pos, ref, alt (and id) columns; Ssal_v3.1, 1-based
#   <out dir>   created; scores.tsv, salmo-snp/, variants.<model>.bed, profiles, plots and README.txt go there
#   --gpu       a GPU job (Keras) instead of 16 CPU cores (onnxruntime): for tens of thousands of SNPs or more
#   --all-folds the mean of the five fold models instead of each SNP's held-out fold (5 times the work)
# The default model is Gill. Prints the job ID; the log goes to <results>/logs/predict-<job ID>.out.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
models=Gill
sb=()
extra=()
while [ $# -gt 2 ]; do
  case $1 in
    --gpu) sb=(--partition=GPU --gres=gpu:1 --cpus-per-task=4); shift ;;
    --models) models=$2; shift 2 ;;
    --all-folds) extra+=(--folds all); shift ;;
    --top) extra+=(--top "$2"); shift 2 ;;
    --no-plots) extra+=(--no-plots); shift ;;
    *) echo "unknown option $1" >&2; sed -n '3,9p' "$0" >&2; exit 1 ;;
  esac
done
[ $# -eq 2 ] || { sed -n '2,9p' "$0" >&2; exit 1; }
[ -r "$1" ] || { echo "cannot read $1" >&2; exit 1; }
variants=$(realpath "$1")
out=$(realpath -m "$2")
version=$(cfg release.version)
for m in ${models//,/ }; do
  [ -s "$RESULTS/release/$version/$m/scorer/manifest.json" ] ||
    { echo "$m: no released model with scorer files in $RESULTS/release/$version/$m" >&2; exit 1; }
done
mkdir -p "$out"
id=$(scripts/submit.sh "${sb[@]}" scripts/10_predict.sbatch "$variants" "$out" "$models" "${extra[@]}")
echo "job $id: $models ($version) on $(basename "$variants") -> $out (log: $RESULTS/logs/predict-$id.out)"
