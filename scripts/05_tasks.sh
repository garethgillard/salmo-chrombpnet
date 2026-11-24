#!/bin/bash
# Step 5: the task list of the full run, <results>/models/<run>/tasks.tsv (line N = array task N: model, fold),
# for scripts/05_train.sbatch. Light work: run it on the login node.
#   - The models and their order are models.tsv's rows (config.yaml train.models; G, 2026-11-24: one model per tissue,
#     with ovary and testis, the head kidney treatments and the DevMap stages apart; BodyMap and gill first, then
#     ImmunoMap, DevMap last); folds 0-4 within each.
#   - A model already finished (done.txt) is left out. Fold models of the run train.reuse_pilot (the pilot) whose
#     name is a model of models.tsv are linked into this run instead of trained again: same inputs, settings and image.
# Usage: scripts/05_tasks.sh   (prints the number of tasks)
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
run=$(cfg train.run)
pilot=$(cfg train.reuse_pilot)
models=$(cfg train.models)
dir=$RESULTS/models/$run
mkdir -p "$dir"

# reuse the pilot's finished models of the same name
for d in "$RESULTS/models/$pilot"/*/fold_*; do
  [ -s "$d/done.txt" ] || continue
  m=$(basename "$(dirname "$d")"); fold=$(basename "$d")
  awk -F'\t' -v m="$m" 'NR > 1 && $1 == m { found = 1 } END { exit !found }' "$models" || continue
  mkdir -p "$dir/$m"
  [ -e "$dir/$m/$fold" ] || ln -s "../../$pilot/$m/$fold" "$dir/$m/$fold"
done

awk -F'\t' 'NR > 1 { print $1 }' "$models" |
  while read -r m; do
    for fold in $(seq 0 $(($(cfg folds.n) - 1))); do
      [ -s "$dir/$m/fold_$fold/done.txt" ] || printf '%s\t%s\n' "$m" "$fold"
    done
  done > "$dir/tasks.tsv"
wc -l < "$dir/tasks.tsv"
