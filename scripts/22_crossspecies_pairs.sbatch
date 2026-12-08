#!/bin/bash
#SBATCH --job-name=xs_pairs
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Cross-species pilot (G, 2026-12-08: "Run the cross-species pilot, but only select conditions. Start with bodymap
# liver and brain for testing"; reports/step15_crossspecies.md), step 1: the copy pairs of AQUA-FAANG's comparison
# table (crossspecies.comparison) for the pilot tissues (crossspecies.tissues), each copy's window and fold
# (scripts/crossspecies_pairs.py). Needs the trout chrom.sizes from scripts/21_trout_inputs.sbatch.
# Output: <results>/<crossspecies.dir>/pairs/ (windows.tsv.gz, pairs.tsv.gz, summary.json).
# Submit: scripts/submit.sh --nice=1000 --time=0:30:00 scripts/22_crossspecies_pairs.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
top=$RESULTS/$(cfg crossspecies.dir)
echo "$(date '+%F %T') copy pairs on $(hostname)"
in_image python "$REPO/scripts/crossspecies_pairs.py" "$(cfg crossspecies.comparison)" "$(cfg crossspecies.tissues)" \
  "$RESULTS/folds/folds.tsv" "$RESULTS/$(cfg genome.chrom_sizes)" "$top/trout/genome/chrom.sizes" \
  "$RESULTS/$(cfg salmosnp.dir)/lore.tsv" "$top/pairs"
echo "$(date '+%F %T') done"
