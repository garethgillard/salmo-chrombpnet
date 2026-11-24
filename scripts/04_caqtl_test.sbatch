#!/bin/bash
#SBATCH --job-name=caqtl_test
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 4, variant tests: the caQTL test of one model's scores and the scoring speed (scripts/caqtl_test.py), from the
# sets of scripts/04_vt_sets.sbatch and the scores of scripts/04_vt_score.sbatch in <results>/variant_tests/fold_<k>/.
# Output: <results>/variant_tests/fold_<k>/caqtl_<tissue>_<condition>.tsv and .speed.tsv.
# Within-peak rows use the model's training peaks (<results>/models/<run>/<condition>/fold_<k>/auxiliary/filtered.peaks.bed).
# Submit: scripts/submit.sh scripts/04_caqtl_test.sbatch <tissue> <condition> <fold> [run, default pilot]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissue=${1:?usage: 04_caqtl_test.sbatch <tissue> <condition> <fold>}
cond=${2:?usage}
fold=${3:?usage}
run=${4:-pilot}
d=$RESULTS/variant_tests/fold_$fold
"$RESULTS/$(cfg tools.snpscore_venv)/bin/python" "$REPO/scripts/caqtl_test.py" "$d" "$d/scores/$cond.variant_scores.tsv" \
  "$d/scores/$cond.log" "$tissue" "$d/caqtl_${tissue}_${cond}.tsv" \
  "$RESULTS/models/$run/$cond/fold_$fold/auxiliary/filtered.peaks.bed" "$(cfg genome.prefix)"
