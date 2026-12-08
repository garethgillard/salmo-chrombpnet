#!/bin/bash
# scripts/19_contrib_tasks.sh [model ...]: the task file of the contribution-score tracks (AGENTS.md, hand-back
# item 7; G, 2026-12-08: "Do in parallel the contribution-score tracks").
# For each model of models.tsv (or each one named) and each fold k: the model's training peaks
# (<results>/peaks/<model>.narrowPeak) on fold k's test chromosomes (folds/folds.tsv), so that every peak is scored
# by the fold model that held its chromosome out, cut into chunks of tracks.chunk peaks:
#   <results>/<tracks.dir>/<release.version>/<model>/regions/fold_<k>.chunk_<c>.narrowPeak
# Writes <results>/<tracks.dir>/<release.version>/tasks.tsv, one line per task for scripts/19_contrib_array.sbatch:
#   <model> <fold> <regions> <output prefix: <scratch>/<tracks.dir>/<release.version>/<model>/fold_<k>.chunk_<c>>
# It stops unless each model's chunks hold all its training peaks once. Prints peaks and tasks per model.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
ver=$(cfg release.version)
top=$RESULTS/$(cfg tracks.dir)/$ver
work=$SCRATCH/$(cfg tracks.dir)/$ver
chunk=$(cfg tracks.chunk)
folds=$RESULTS/folds/folds.tsv
if [ $# -gt 0 ]; then models=("$@"); else mapfile -t models < <(awk -F'\t' 'NR > 1 { print $1 }' "$REPO/$(cfg train.models)"); fi
mkdir -p "$top"
tasks=$top/tasks.tsv
: > "$tasks.part"
printf 'model\tpeaks\ttasks\n'
for m in "${models[@]}"; do
  peaks=$RESULTS/peaks/$m.narrowPeak
  [ -s "$peaks" ] || { echo "missing $peaks" >&2; exit 1; }
  rdir=$top/$m/regions
  rm -rf "$rdir"
  mkdir -p "$rdir" "$work/$m"
  for k in $(seq 0 $(($(cfg folds.n) - 1))); do
    test=$(awk -F'\t' -v k="$k" '$1 == k { print $2 }' "$folds")
    [ -n "$test" ] || { echo "fold $k: no test chromosomes in $folds" >&2; exit 1; }
    awk -F'\t' -v t="$test" 'BEGIN { n = split(t, a, ","); for (i = 1; i <= n; i++) keep[a[i]] = 1 } $1 in keep' "$peaks" |
      split -l "$chunk" -d -a 3 --additional-suffix=.narrowPeak - "$rdir/fold_$k.chunk_"
    for f in "$rdir"/fold_"$k".chunk_*.narrowPeak; do
      [ -e "$f" ] || continue
      c=$(basename "$f" .narrowPeak)
      printf '%s\t%s\t%s\t%s\n' "$m" "$k" "$f" "$work/$m/$c" >> "$tasks.part"
    done
  done
  n_in=$(wc -l < "$peaks")
  n_out=$(cat "$rdir"/*.narrowPeak | wc -l)
  [ "$n_in" -eq "$n_out" ] || { echo "$m: $n_out peaks in the chunks, $n_in training peaks" >&2; exit 1; }
  [ "$(cat "$rdir"/*.narrowPeak | sort -u | wc -l)" -eq "$(sort -u "$peaks" | wc -l)" ] ||
    { echo "$m: the chunks don't hold every training peak" >&2; exit 1; }
  printf '%s\t%s\t%s\n' "$m" "$n_in" "$(ls "$rdir" | wc -l)"
done
mv "$tasks.part" "$tasks"
echo "$(wc -l < "$tasks") tasks: $tasks"
