#!/bin/bash
# Steps 6 and 7: queue each model's benchmark and release behind its own training, so models are tested and packaged
# one by one as they finish (G, 2026-11-24: "publish the models as we go in steps").
# For every BodyMap and gill model (Gill, Liver, Brain, Testis, Ovary, Muscle), with each fold job waiting for that fold's
# training task (afterok; none for folds trained already):
#   1. held-out scoring: the fold's benchmark SNPs (<bench>/lists/fold_<k>.variants.tsv) -> <bench>/scores/<model>/fold_<k>/;
#   2. agreement scoring: the agreement SNPs (<bench>/lists/agreement.variants.tsv) by every fold, without the peaks
#      (VT_PEAKS=0) -> <bench>/scores_allfolds/<model>/fold_<k>/;
#   3. the model's tests (scripts/06_bench_model.sbatch), after its ten scoring jobs and DeepFARM's scores;
#   4. the cross-model tables (scripts/06_bench_cross.sbatch), after 3 whatever its outcome;
#   5. its release folder (scripts/07_release.sbatch), after 3 and its fold-4 TF-MoDISco job, and after 6 whatever its
#      outcome;
#   6. its scorer files (scripts/09_scorer_bundle.sbatch: ONNX models, references, test SNPs), after the held-out
#      scoring jobs of 1.
# Head kidney and DevMap models get step 5 only (QC and motifs), after their training and TF-MoDISco.
# Training arrays and tasks come from <results>/models/<run>/arrays.tsv and the tasks files; TF-MoDISco jobs from
# <results>/models/<run>/modisco_jobs.tsv (both written by scripts/05_submit.sh).
# Usage: scripts/06_bench_submit.sh <agreement-list job or -> <DeepFARM job or -> [model ...]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
agree_job=${1:?usage: 06_bench_submit.sh <agreement-list job or -> <DeepFARM job or -> [model ...]}
dfm_job=${2:?usage}
shift 2
run=$(cfg train.run)
b=$RESULTS/$(cfg benchmark.dir)
arrays=$RESULTS/models/$run/arrays.tsv
mod_jobs=$RESULTS/models/$run/modisco_jobs.tsv
bench_models=" Gill Liver Brain Testis Ovary Muscle "
models=("$@")
[ ${#models[@]} -gt 0 ] || mapfile -t models < <(awk -F'\t' 'NR > 1 { print $1 }' "$(cfg train.models)")

pending() {  # ":<job>" if the job is still queued or running, so finished jobs are not waited on
  [ "$1" != - ] && squeue -h -j "$1" 2>/dev/null | grep -q . && printf ':%s' "$1" || true
}
task_of() {  # "<array>_<task>" of a model and fold, or nothing if no unfinished task trains it
  while IFS=$'\t' read -r wave array tasks; do
    i=$(awk -F'\t' -v m="$1" -v k="$2" '$1 == m && $2 == k { print NR; exit }' "$tasks")
    [ -n "$i" ] && { echo "${array}_$i"; return; }
  done < "$arrays"
  true
}
dep_opt() { [ -n "$1" ] && echo "--dependency=afterok$1" || true; }

for m in "${models[@]}"; do
  train_deps=""
  for k in 0 1 2 3 4; do
    t=$(task_of "$m" "$k")
    [ -n "$t" ] && train_deps+=":$t"
  done
  mod=$(awk -F'\t' -v m="$m" '$1 == m { print $2; exit }' "$mod_jobs" 2>/dev/null || true)
  if [[ "$bench_models" == *" $m "* ]]; then
    score_jobs=""
    heldout_jobs=""
    for k in 0 1 2 3 4; do
      t=$(task_of "$m" "$k"); d=""; [ -n "$t" ] && d=":$t"
      # time limits (G, 2026-11-27: short jobs carry one, so SLURM can backfill them): held-out scoring took at most
      # 1 h so far, agreement scoring 4 min
      j=$(scripts/submit.sh $(dep_opt "$d") --job-name="bench_${m}_$k" --time=6:00:00 scripts/04_vt_score.sbatch \
          "$m" "$k" "$run" "$b/lists/fold_$k.variants.tsv" "$b/scores/$m/fold_$k")
      a=$(scripts/submit.sh $(dep_opt "$d$(pending "$agree_job")") --job-name="agree_${m}_$k" --time=1:00:00 \
          --export=ALL,VT_PEAKS=0 scripts/04_vt_score.sbatch "$m" "$k" "$run" "$b/lists/agreement.variants.tsv" \
          "$b/scores_allfolds/$m/fold_$k")
      score_jobs+=":$j:$a"
      heldout_jobs+=":$j"
    done
    t3=$(scripts/submit.sh --dependency="afterok$score_jobs$(pending "$dfm_job")" scripts/06_bench_model.sbatch "$m")
    t4=$(scripts/submit.sh --dependency="afterany:$t3" scripts/06_bench_cross.sbatch)
    t6=$(scripts/submit.sh --dependency="afterok$heldout_jobs" scripts/09_scorer_bundle.sbatch "$m")
    t5=$(scripts/submit.sh --dependency="afterok:$t3$(pending "${mod:--}"),afterany:$t6" scripts/07_release.sbatch "$m")
    printf '%s\tscoring%s\ttests %s\tcross %s\tscorer %s\trelease %s\n' "$m" "$score_jobs" "$t3" "$t4" "$t6" "$t5"
    printf '%s\t%s\t%s\t%s\t%s\n' "$m" "$t3" "$t4" "$t5" "$t6" >> "$b/chain_jobs.tsv"
  else
    t5=$(scripts/submit.sh $(dep_opt "$train_deps$(pending "${mod:--}")") scripts/07_release.sbatch "$m")
    printf '%s\trelease %s (after training%s)\n' "$m" "$t5" "$train_deps"
    printf '%s\t-\t-\t%s\t-\n' "$m" "$t5" >> "$b/chain_jobs.tsv"
  fi
done
