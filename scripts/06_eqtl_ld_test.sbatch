#!/bin/bash
#SBATCH --job-name=eqtl_ld_test
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Benchmark: the LD-expanded Synchrosmolt gill eQTL test (scripts/eqtl_ld_test.py; AGENTS.md, Evaluation, item 5b),
# for each model whose scores of the blocks' SNPs are in <results>/<benchmark.dir>/eqtl_ld/scores/scores.tsv
# (scripts/predict.sh --gpu --models Gill,Liver --no-plots eqtl_ld/sets/candidates.tsv eqtl_ld/scores).
# Output: <results>/<benchmark.dir>/eqtl_ld/test/<model>/ (eqtl_ld.tsv, blocks_scored.tsv), and eqtl_ld/test/
# eqtl_ld.tsv with every model. Internal only, like the rest of the Synchrosmolt eQTL results.
# Submit: scripts/submit.sh scripts/06_eqtl_ld_test.sbatch [models, default Gill,Liver]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
bench=$RESULTS/$(cfg benchmark.dir)/eqtl_ld
models=${1:-Gill,Liver}
for m in ${models//,/ }; do
  in_image python "$REPO/scripts/eqtl_ld_test.py" "$bench/sets" "$bench/scores/scores.tsv" "$m" "$bench/test/$m"
done
awk 'FNR > 1 || NR == 1' "$bench"/test/*/eqtl_ld.tsv > "$bench/test/eqtl_ld.tsv"
echo "done: $bench/test/eqtl_ld.tsv"
