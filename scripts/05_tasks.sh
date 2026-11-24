#!/bin/bash
# Step 5: the task list of the full run, <results>/models/<run>/tasks.tsv (line N = array task N: condition, fold),
# for scripts/05_train.sbatch. Light work: run it on the login node.
#   - Order: the conditions whose names start with train.first (liver), then the others by training peaks, largest
#     first (the long jobs start early); folds 0-4 within each.
#   - A model already finished (done.txt) is left out. Fold models of the run train.reuse_pilot (the pilot) are linked
#     into this run instead of trained again: same inputs, settings and image.
# Usage: scripts/05_tasks.sh   (prints the number of tasks)
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
run=$(cfg train.run)
pilot=$(cfg train.reuse_pilot)
first=$(cfg train.first)
dir=$RESULTS/models/$run
mkdir -p "$dir"

# reuse the pilot's finished models
for d in "$RESULTS/models/$pilot"/*/fold_*; do
  [ -s "$d/done.txt" ] || continue
  cond=$(basename "$(dirname "$d")"); fold=$(basename "$d")
  mkdir -p "$dir/$cond"
  [ -e "$dir/$cond/$fold" ] || ln -s "../../$pilot/$cond/$fold" "$dir/$cond/$fold"
done

awk -F'\t' -v first="$first" 'NR > 1 { print (index($1, first) == 1 ? 0 : 1) "\t" $6 "\t" $1 }' reports/step2_peaks.tsv |
  sort -k1,1n -k2,2nr | cut -f3 |
  while read -r cond; do
    for fold in $(seq 0 $(($(cfg folds.n) - 1))); do
      [ -s "$dir/$cond/fold_$fold/done.txt" ] || printf '%s\t%s\n' "$cond" "$fold"
    done
  done > "$dir/tasks.tsv"
wc -l < "$dir/tasks.tsv"
