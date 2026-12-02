#!/bin/bash
# scripts/17_public_tasks.sh pilot|inpeak: the task file for scripts/17_public_array.sbatch, one line a task
# (<model> <fold> <list> <out dir>), printed with its path.
#   pilot   one task: the first model of models.tsv, fold 0, lists/pilot.variants.tsv -> <public>/pilot/<model>/
#   inpeak  every model (models.tsv order: BodyMap, head kidney, then DevMap, whose nulls end last), every in-peak
#           chunk, every fold -> <public>/<model>/chunk_<c>/ (the five folds of a chunk side by side, as
#           variant-scorer's variant_summary_across_folds.py reads them)
# <public> is <results>/<public.dir>/<release.version>.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
what=${1:?usage: 17_public_tasks.sh pilot|inpeak}
pub=$RESULTS/$(cfg public.dir)/$(cfg release.version)
lists=$pub/lists
models=$(awk -F'\t' 'NR > 1 { print $1 }' models.tsv)
f=$pub/tasks_$what.tsv
case $what in
  pilot)
    m=$(head -n 1 <<< "$models")
    printf '%s\t0\t%s\t%s\n' "$m" "$lists/pilot.variants.tsv" "$pub/pilot/$m" > "$f" ;;
  inpeak)
    n=$(find "$lists" -maxdepth 1 -name 'inpeak.chunk_*.tsv' | wc -l)
    [ "$n" -gt 0 ] || { echo "no chunks in $lists (scripts/16_public_list.sbatch)" >&2; exit 1; }
    for m in $models; do
      for c in $(seq 1 "$n"); do
        for k in 0 1 2 3 4; do printf '%s\t%s\t%s\t%s\n' "$m" "$k" "$lists/inpeak.chunk_$c.tsv" "$pub/$m/chunk_$c"; done
      done
    done > "$f" ;;
  *) echo "usage: 17_public_tasks.sh pilot|inpeak" >&2; exit 1 ;;
esac
echo "$f: $(wc -l < "$f") tasks"
