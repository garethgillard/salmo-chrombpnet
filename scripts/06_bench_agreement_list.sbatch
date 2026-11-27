#!/bin/bash
#SBATCH --job-name=bench_agree_list
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=0:30:00  # short (longest run so far 18 s): a limit lets SLURM backfill it (G, 2026-11-27)
# Step 6, benchmark: the SNPs every fold of a model scores, for fold agreement (scripts/bench_agreement_list.py:
# allelic-imbalance sites with binomial p < 0.01 in a fish, caQTL leads, likely-causal eQTL SNPs).
# Output: <results>/<benchmark.dir>/lists/agreement.variants.tsv
# Submit: scripts/submit.sh scripts/06_bench_agreement_list.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
b=$RESULTS/$(cfg benchmark.dir)
in_image python "$REPO/scripts/bench_agreement_list.py" "$RESULTS/$(cfg allelic_imbalance.dir)" "$b" \
  "$b/lists/agreement.variants.tsv" "$(cfg allelic_imbalance.min_reads)" 0.01
