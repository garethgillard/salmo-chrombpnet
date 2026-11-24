#!/bin/bash
#SBATCH --job-name=main
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
# Step 5: the full run, one array task per condition and fold (line N of <results>/models/<run>/tasks.tsv, from
# scripts/05_tasks.sh). Each task:
#   1. trains the model (scripts/04_train.sbatch: ChromBPNet's defaults, the fold's standard bias model);
#   2. runs its QC on the same GPU (scripts/quick_qc.py, output <model>/qc/): test metrics on the fold's test
#      chromosomes and Tn5 footprints in all their background regions; for fold train.motif_fold also profile
#      contribution scores on 30,000 peaks (as `chrombpnet qc`), whose TF-MoDISco then runs on CPU
#      (scripts/04_modisco.sbatch, submitted with a dependency on this task);
#   3. runs the Ss4R leakage check (scripts/leakage_metrics.py, <model>/qc/leakage.tsv).
# Resumable: a finished model is not retrained, and a finished QC is not rerun.
# Submit (scripts/05_submit.sh does this): scripts/submit.sh --array=1-<n>%<max running> scripts/05_train.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

run=$(cfg train.run)
task=${SLURM_ARRAY_TASK_ID:?run as an array job}
tasks=${TRAIN_TASKS:-$RESULTS/models/$run/tasks.tsv}   # scripts/05_submit.sh passes the wave's list
read -r cond fold < <(awk -F'\t' -v i="$task" 'NR == i { print $1, $2 }' "$tasks") || true
[ -n "${fold:-}" ] || { echo "no task $task in $tasks" >&2; exit 1; }
echo "task $task: $cond fold $fold"

# 1. training
bash "$REPO/scripts/04_train.sbatch" "$cond" "$fold" "$run"
model=$RESULTS/models/$run/$cond/fold_$fold
[ -s "$model/done.txt" ] || { echo "FAIL: training did not finish" >&2; exit 1; }

# 2. QC
qc=$model/qc
if [ ! -s "$qc/summary.json" ]; then
  mkdir -p "$qc"
  IMAGE_ENV=("TF_FORCE_GPU_ALLOW_GROWTH=true")
  if [ "$fold" = "$(cfg train.motif_fold)" ]; then
    IMAGE_ENV+=("QC_PEAK_SET=all" "QC_MODISCO=0"); n=30000
  else
    IMAGE_ENV+=("QC_CONTRIB=0"); n=0
  fi
  echo "QC of $model, $(date '+%F %T')"
  in_image python "$REPO/scripts/quick_qc.py" "$model" "$qc" "$RESULTS/$(cfg bigwigs.dir)/${cond}_unstranded.bw" \
    "$RESULTS/$(cfg genome.fasta_plain)" "$RESULTS/$(cfg genome.chrom_sizes)" "$RESULTS/folds/fold_$fold.json" \
    "$RESULTS/nonpeaks/$cond/fold_${fold}_negatives.bed" "$n" 100000000
fi

# 3. Ss4R leakage check
if [ ! -s "$qc/leakage.tsv" ]; then
  IMAGE_ENV=("CUDA_VISIBLE_DEVICES=")
  in_image python "$REPO/scripts/leakage_metrics.py" "$qc/evaluation/chrombpnet_predictions.h5" \
    "$RESULTS/$(cfg bigwigs.dir)/${cond}_unstranded.bw" "$RESULTS/folds/fold_$fold.test_classes.bed" "$qc/leakage.tsv" |
    tail -n 16
fi
echo "task $task done: $cond fold $fold, $(date '+%F %T')"
