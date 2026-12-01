#!/bin/bash
#SBATCH --job-name=bench
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
# Step 6, benchmark scoring as one array (G, 2026-12-01: "make sure all the release data is the same for every model"):
# the scoring jobs of scripts/06_bench_submit.sh, one task each, so the array's throttle keeps our GPUs at six.
# Task i runs line i of the task file: <model> <fold> <heldout|agreement>, with scripts/04_vt_score.sbatch:
#   - heldout: the fold's benchmark SNPs (<bench>/lists/fold_<k>.variants.tsv), with the peaks (active-allele
#     quantiles; the peak predictions the scorer files need) -> <bench>/scores/<model>/fold_<k>/;
#   - agreement: the agreement SNPs (<bench>/lists/agreement.variants.tsv), which every fold scores, without the peaks
#     (VT_PEAKS=0) -> <bench>/scores_allfolds/<model>/fold_<k>/.
# Submit: scripts/submit.sh --nice=1000 --time=6:00:00 --array=1-<n>%<at once> scripts/06_bench_array.sbatch <task file>
#   (short tasks: held-out scoring took 32-80 min, agreement 3-4 min, so a limit lets SLURM backfill them)
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tasks=${1:?usage: 06_bench_array.sbatch <task file>}
read -r model fold kind < <(sed -n "${SLURM_ARRAY_TASK_ID:?runs as an array task}p" "$tasks") ||
  { echo "no line $SLURM_ARRAY_TASK_ID in $tasks" >&2; exit 1; }
b=$RESULTS/$(cfg benchmark.dir)
run=$(cfg train.run)
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID: $model fold $fold, $kind"
case $kind in
  heldout) bash "$REPO/scripts/04_vt_score.sbatch" "$model" "$fold" "$run" "$b/lists/fold_$fold.variants.tsv" \
             "$b/scores/$model/fold_$fold" ;;
  agreement) VT_PEAKS=0 bash "$REPO/scripts/04_vt_score.sbatch" "$model" "$fold" "$run" \
               "$b/lists/agreement.variants.tsv" "$b/scores_allfolds/$model/fold_$fold" ;;
  *) echo "unknown kind $kind (heldout or agreement)" >&2; exit 1 ;;
esac
echo "$(date '+%F %T') task $SLURM_ARRAY_TASK_ID done"
