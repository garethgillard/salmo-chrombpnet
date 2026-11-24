#!/bin/bash
#SBATCH --job-name=ai_motif_baseline
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 4, allelic imbalance: salmo-snp's motif rule as a direction baseline (scripts/ai_motif_baseline.py) for one
# ai_test run. Output: <ai dir>/<tissue>/ai_test_<run>_<condition>_fold_<k>.motif_baseline.tsv
# Submit: scripts/submit.sh scripts/04_ai_motif_baseline.sbatch <tissue> <condition> <fold> <run>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissue=${1:?usage: 04_ai_motif_baseline.sbatch <tissue> <condition> <fold> <run>}
cond=${2:?usage}
fold=${3:?usage}
run=${4:?usage}
p=$RESULTS/$(cfg allelic_imbalance.dir)/$tissue/ai_test_${run}_${cond}_fold_$fold
"$RESULTS/$(cfg tools.snpscore_venv)/bin/python" "$REPO/scripts/ai_motif_baseline.py" "$p.sites.tsv.gz" \
  "$RESULTS/$(cfg tools.salmosnp_release)/pool/pool.parquet" "$p.motif_baseline.tsv"
