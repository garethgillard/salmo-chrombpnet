#!/bin/bash
#SBATCH --job-name=bench_model
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G  # at most 1 GB used so far (2026-11-27: was 24G; the CPU nodes' memory is often fully booked)
#SBATCH --time=1:00:00  # short (longest run so far 2 min): a limit lets SLURM backfill it (G, 2026-11-27)
# Step 6, benchmark: the tests of one model (scripts/bench_model.py: allelic imbalance, caQTL leads, Synchrosmolt eQTLs,
# DeepFARM on the same sites, fold agreement, per-fold QC), from its held-out scores in <results>/<benchmark.dir>/scores/.
# Settings from config.yaml (allelic_imbalance, including the libraries it leaves out; benchmark, train.run). Extra
# arguments go to bench_model.py, e.g. --scores <dir> --as-model Liver --run main to test the per-condition
# Liver_Mature_Female model on the same sites.
# Output: <results>/<benchmark.dir>/results/<name>/ (name: the model, or <model>_as_<as-model>)
# Submit: scripts/submit.sh [--dependency=afterok:<scoring jobs>] scripts/06_bench_model.sbatch <model> [extra arguments]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 06_bench_model.sbatch <model> [extra arguments]}
shift
name=$model
as=$(printf '%s\n' "$@" | awk 'prev == "--as-model" { print; exit } { prev = $0 }')
[ -n "$as" ] && name=${model}_as_$as
out=$RESULTS/$(cfg benchmark.dir)/results/$name
in_image python "$REPO/scripts/bench_model.py" "$RESULTS" "$model" "$out" \
  --min-reads "$(cfg allelic_imbalance.min_reads)" --fdr "$(cfg allelic_imbalance.fdr)" \
  --likely "$(cfg benchmark.eqtl_pip_likely)" --unlikely "$(cfg benchmark.eqtl_pip_unlikely)" \
  --run "$(cfg train.run)" --bench "$(cfg benchmark.dir)" --ai "$(cfg allelic_imbalance.dir)" \
  --ai-exclude "$(cfg allelic_imbalance.exclude_libraries)" --repo "$REPO" "$@"
echo "== $out"; ls "$out"
