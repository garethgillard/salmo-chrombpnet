#!/bin/bash
#SBATCH --job-name=public_merge
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G  # the gill layer test (216,586 SNPs) used 1.5 GB; most of it the 9.3M-row peak masks
# Public SNP effects (step 13): one model's scored chunks (scripts/17_public_array.sbatch) as salmo-snp's files.
#   1. variant-scorer's variant_summary_across_folds.py in each chunk: the mean of five, geometric-mean p-values
#      (as scripts/12_null_summary.sbatch makes them);
#   2. scripts/public_merge.py: chrombpnet_<key>.tsv.gz (chrom pos ref alt score effect percentile pvalue jsd_pvalue),
#      the full table and its summary;
#   3. DuckDB writes the full table as chrombpnet_<key>.parquet (float32), then the TSV copy is removed;
#   4. SHA256SUMS of the model's files.
# Output: <results>/<public.dir>/<release.version>/scores/ (OUT_DIR: another folder; MODEL_DIR: chunks elsewhere, and
# LISTS=- when they have no chunk lists, for tests).
# Submit: scripts/submit.sh [--dependency=afterok:<the model's tasks>] scripts/18_public_merge.sbatch <model>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 18_public_merge.sbatch <model>}
version=$(cfg release.version)
pub=$RESULTS/$(cfg public.dir)/$version
mdir=${MODEL_DIR:-$pub/$model}
out=${OUT_DIR:-$pub/scores}
lists=${LISTS:-$pub/lists}
rel=$RESULTS/release/$version/$model
null_dir=$RESULTS/$(cfg null.dir)/$version/$model
vs=$RESULTS/$(cfg tools.variant_scorer)
duckdb=$RESULTS/$(cfg tools.duckdb)
key=$(tr ',' '\n' <<< "$(cfg public.keys)" | awk -F= -v m="$model" '$1 == m { print $2 }')
[ -n "$key" ] || { echo "no key for $model in config.yaml public.keys" >&2; exit 1; }
index=$(awk -F'\t' -v m="$model" 'NR > 1 && $1 == m { print NR - 2 }' "$REPO/models.tsv")
[ -n "$index" ] || { echo "$model is not in models.tsv" >&2; exit 1; }
IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "PYTHONUNBUFFERED=1")
echo "$(date '+%F %T') $model ($key, models.tsv index $index): $mdir -> $out on $(hostname)"
for d in "$mdir"/chunk_*/; do
  d=${d%/}
  for k in 0 1 2 3 4; do [ -s "$d/fold_$k.variant_scores.tsv" ] || { echo "no $d/fold_$k.variant_scores.tsv" >&2; exit 1; }; done
  if [ ! -s "$d/all.mean.variant_scores.tsv" ] || [ -n "$(find "$d" -name 'fold_*.variant_scores.tsv' -newer "$d/all.mean.variant_scores.tsv")" ]; then
    in_image python "$vs/src/variant_summary_across_folds.py" -sd "$d" \
      -sl fold_0.variant_scores.tsv fold_1.variant_scores.tsv fold_2.variant_scores.tsv fold_3.variant_scores.tsv \
      fold_4.variant_scores.tsv -o "$d/all" -sc chrombpnet > "$d/all.mean.log" 2>&1 ||
      { tail -20 "$d/all.mean.log" >&2; exit 1; }
  fi
  echo "$(date '+%F %T') $d: $(($(wc -l < "$d/all.mean.variant_scores.tsv") - 1)) SNPs with the mean of five"
done
mkdir -p "$out"
in_image python "$REPO/scripts/public_merge.py" "$model" "$key" "$index" "$rel" "$null_dir" "$mdir" "$lists" \
  "$pub/lists/snps.tsv.gz" "$out"
"$duckdb" < "$out/chrombpnet_$key.parquet.sql"
mv "$out/chrombpnet_$key.parquet.part" "$out/chrombpnet_$key.parquet"
n_pq=$("$duckdb" -noheader -list -c "SELECT count(*) FROM read_parquet('$out/chrombpnet_$key.parquet')")
n_tsv=$(($(zcat "$out/chrombpnet_$key.tsv.gz" | wc -l) - 1))
[ "$n_pq" = "$n_tsv" ] || { echo "FAIL: $n_pq Parquet rows, $n_tsv TSV rows" >&2; exit 1; }
rm -f "$out/chrombpnet_$key.full.tsv.gz" "$out/chrombpnet_$key.parquet.sql"
(cd "$out" && sha256sum "chrombpnet_$key.tsv.gz" "chrombpnet_$key.parquet" > "chrombpnet_$key.SHA256SUMS")
echo "$(date '+%F %T') done: $out/chrombpnet_$key.{tsv.gz,parquet} ($n_tsv SNPs; $(du -ch "$out/chrombpnet_$key".{tsv.gz,parquet} | tail -1 | cut -f1))"
