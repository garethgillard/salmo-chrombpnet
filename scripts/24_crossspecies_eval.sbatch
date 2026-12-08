#!/bin/bash
#SBATCH --job-name=xs_eval
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Cross-species pilot (reports/step15_crossspecies.md), step 3: the two tests' results for the pilot tissues
# (scripts/crossspecies_eval.py), from the pairs and every pilot model's predictions.
# Output: <results>/<crossspecies.dir>/results/ (test1.tsv, test2.tsv, results.json, results.md, two plots).
# Submit: scripts/submit.sh --nice=1000 --time=1:00:00 [--dependency=afterok:<predict jobs>] scripts/24_crossspecies_eval.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
top=$RESULTS/$(cfg crossspecies.dir)
echo "$(date '+%F %T') cross-species results on $(hostname)"
in_image python "$REPO/scripts/crossspecies_eval.py" "$top" "$(cfg crossspecies.tissues)" "$RESULTS/folds/folds.tsv" \
  "$RESULTS/models/$(cfg train.run)" "$(cfg crossspecies.bootstrap)" "$(cfg crossspecies.seed)"
echo "$(date '+%F %T') done"
