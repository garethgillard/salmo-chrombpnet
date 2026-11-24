#!/bin/bash
# Step 6, benchmark: submit the scoring of the benchmark SNPs for every BodyMap and gill model and fold. Each job waits
# for its training task (afterok on <training array>_<task>; no wait if the fold model is finished already) and scores
# the SNPs on that fold's test chromosomes (<results>/<benchmark.dir>/lists/fold_<k>.variants.tsv, from
# scripts/06_bench_lists.sh), so every SNP is scored by the fold that held it out. Scoring is scripts/04_vt_score.sbatch:
# variant-scorer as everywhere (both strands averaged; active-allele quantiles from the model's own peaks).
# The training array runs at Nice 1000, so these short jobs take the next free GPU before the next training task.
# Output: <results>/<benchmark.dir>/scores/<model>/fold_<k>/<model>.variant_scores.tsv
# Usage: scripts/06_bench_submit.sh <training array id> [models, default "Liver Brain Muscle Ovary Testis Gill"]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
array=${1:?usage: 06_bench_submit.sh <training array id> [models]}
models=${2:-Liver Brain Muscle Ovary Testis Gill}
run=$(cfg train.run)
b=$RESULTS/$(cfg benchmark.dir)
tasks=$RESULTS/models/$run/tasks.tsv
for m in $models; do
  for k in $(seq 0 $(($(cfg folds.n) - 1))); do
    dep=()
    if [ ! -s "$RESULTS/models/$run/$m/fold_$k/done.txt" ]; then
      i=$(awk -F'\t' -v m="$m" -v k="$k" '$1 == m && $2 == k { print NR; exit }' "$tasks")
      [ -n "$i" ] || { echo "no training task for $m fold $k in $tasks" >&2; exit 1; }
      dep=(--dependency="afterok:${array}_$i")
    fi
    j=$(scripts/submit.sh "${dep[@]}" --job-name="bench_$m" scripts/04_vt_score.sbatch "$m" "$k" "$run" \
        "$b/lists/fold_$k.variants.tsv" "$b/scores/$m/fold_$k")
    echo "$m fold $k: job $j ${dep[*]}"
  done
done
