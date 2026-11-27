#!/bin/bash
#SBATCH --job-name=bench_cross
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G  # was 8G; small tables (2026-11-27)
#SBATCH --time=0:30:00  # short (longest run so far 5 s): a limit lets SLURM backfill it (G, 2026-11-27)
# Step 6, benchmark across models (scripts/bench_cross.py): headline numbers, tissue specificity, merged against
# per-condition liver, and the QC of every model so far. Cheap, so it reruns after every model's benchmark.
# Output: <results>/<benchmark.dir>/results/cross/
# Submit: scripts/submit.sh [--dependency=afterany:<bench job>] scripts/06_bench_cross.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
in_image python "$REPO/scripts/bench_cross.py" "$RESULTS" --run "$(cfg train.run)" --bench "$(cfg benchmark.dir)" --repo "$REPO"
