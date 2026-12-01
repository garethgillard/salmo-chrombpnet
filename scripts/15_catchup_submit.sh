#!/bin/bash
# The same release data for every model (G, 2026-12-01: "make sure all the release data is the same for every model"):
# for models released without benchmark scoring, scorer files or nulls (the head kidney and DevMap models), queue all
# of it at once:
#   1. benchmark scoring, as one GPU array (scripts/06_bench_array.sbatch; per model, its five folds' held-out scoring,
#      then their agreement scoring);
#   2. per model, after its scoring: its tests (06_bench_model.sbatch; it has no genotyped fish or caQTL, so fold
#      agreement, per-fold QC, and its scores of the other tissues' test SNPs for the cross-model tables), and its scorer
#      files (09_scorer_bundle.sbatch, after its held-out scoring); then its release with both (07_release.sbatch),
#      which the null scorer files need; the cross-model tables (06_bench_cross.sbatch) after every model's tests;
#   3. the nulls, as one GPU array after the scoring array (scripts/11_null_array.sbatch; one task per model and fold);
#   4. per model, after its five nulls and its release (both read the release's scorer/): 12_null_summary.sbatch,
#      then 13_null_scorer.sbatch.
# Publishing (14_null_publish.sh, the release, predict_test.sbatch, the upload) stays a separate step, as for the
# other models.
# Both arrays start with a throttle of 1 (%1): raise them with `scontrol update JobId=<array> ArrayTaskThrottle=<n>`
# as our other GPU jobs end, keeping ours at six in all (the null array waits for the whole scoring array).
# Writes <results>/benchmark/lists/tasks_catchup.tsv, <results>/<null dir>/<version>/tasks_catchup.tsv and a line per
# model in <results>/benchmark/chain_jobs_catchup.tsv (model, tests, scorer, release, summary, null scorer jobs).
# Usage: scripts/15_catchup_submit.sh <model> [<model> ...]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
[ $# -gt 0 ] || { echo "usage: 15_catchup_submit.sh <model> [<model> ...]" >&2; exit 1; }
models=("$@")
b=$RESULTS/$(cfg benchmark.dir)
version=$(cfg release.version)
nulldir=$RESULTS/$(cfg null.dir)/$version
for m in "${models[@]}"; do
  grep -q "^$m	" "$(cfg train.models)" || { echo "$m is not in $(cfg train.models)" >&2; exit 1; }
  [ -s "$RESULTS/release/$version/$m/folds/fold_4/chrombpnet_nobias.h5" ] || { echo "$m has no release" >&2; exit 1; }
  [ ! -e "$RESULTS/$(cfg scorer.dir)/$version/$m/manifest.json" ] || { echo "$m has scorer files already" >&2; exit 1; }
  [ ! -e "$nulldir/$m" ] || { echo "$nulldir/$m exists already" >&2; exit 1; }
done
btasks=$b/lists/tasks_catchup.tsv
ntasks=$nulldir/tasks_catchup.tsv
[ ! -e "$btasks" ] && [ ! -e "$ntasks" ] || { echo "$btasks or $ntasks exists already" >&2; exit 1; }
for m in "${models[@]}"; do
  for k in 0 1 2 3 4; do printf '%s\t%s\theldout\n' "$m" "$k"; done
  for k in 0 1 2 3 4; do printf '%s\t%s\tagreement\n' "$m" "$k"; done
done > "$btasks"
for m in "${models[@]}"; do for k in 0 1 2 3 4; do printf '%s\t%s\n' "$m" "$k"; done; done > "$ntasks"
nb=$(wc -l < "$btasks"); nn=$(wc -l < "$ntasks")

barr=$(scripts/submit.sh --nice=1000 --time=6:00:00 --array=1-"$nb"%1 scripts/06_bench_array.sbatch "$btasks")
narr=$(scripts/submit.sh --nice=1000 --dependency=afterany:"$barr" --array=1-"$nn"%1 scripts/11_null_array.sbatch "$ntasks")
echo "benchmark scoring array $barr ($nb tasks, $btasks); null array $narr ($nn tasks, $ntasks)"
tests_all=""
for m in "${models[@]}"; do
  bt=$(awk -F'\t' -v m="$m" -v a="$barr" '$1 == m { printf ":%s_%d", a, NR }' "$btasks")
  ht=$(awk -F'\t' -v m="$m" -v a="$barr" '$1 == m && $3 == "heldout" { printf ":%s_%d", a, NR }' "$btasks")
  nt=$(awk -F'\t' -v m="$m" -v a="$narr" '$1 == m { printf ":%s_%d", a, NR }' "$ntasks")
  t3=$(scripts/submit.sh --nice=1000 --dependency="afterok$bt" scripts/06_bench_model.sbatch "$m")
  t6=$(scripts/submit.sh --nice=1000 --dependency="afterok$ht" scripts/09_scorer_bundle.sbatch "$m")
  t5=$(scripts/submit.sh --nice=1000 --dependency="afterok:$t3:$t6" scripts/07_release.sbatch "$m")
  s=$(scripts/submit.sh --nice=1000 --dependency="afterok$nt:$t5" scripts/12_null_summary.sbatch "$m")
  c=$(scripts/submit.sh --nice=1000 --dependency="afterok:$s:$t5" scripts/13_null_scorer.sbatch "$m")
  tests_all+=":$t3"
  printf '%s\ttests %s\tscorer %s\trelease %s\tnull summary %s\tnull scorer %s\n' "$m" "$t3" "$t6" "$t5" "$s" "$c"
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$m" "$t3" "$t6" "$t5" "$s" "$c" >> "$b/chain_jobs_catchup.tsv"
done
t4=$(scripts/submit.sh --nice=1000 --dependency="afterany$tests_all" scripts/06_bench_cross.sbatch)
echo "cross-model tables $t4 (after every model's tests)"
