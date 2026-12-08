#!/bin/bash
#SBATCH --job-name=results_figures
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
# The figures of reports/results.md (scripts/results_figures.py), from the benchmark tables.
# Output: <results>/report/ (fig1-fig4 PNGs and figures.tsv, the numbers they show); the PNGs that the report uses are
# copied to reports/figures/.
# Submit: scripts/submit.sh --nice=1000 --time=0:15:00 scripts/27_results_figures.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
echo "$(date '+%F %T') results figures on $(hostname)"
in_image python "$REPO/scripts/results_figures.py" "$RESULTS/$(cfg benchmark.dir)/results" "$RESULTS/report"
echo "$(date '+%F %T') done"
