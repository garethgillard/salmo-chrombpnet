#!/bin/bash
#SBATCH --job-name=snpscore_pool
#SBATCH --partition=orion
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# Step 4, variant tests: salmo-snp's public background pool for its benchmark (`snpscore pool`): the release's common
# public sites (salmo-snp's rule: public MAF >= its design.min_maf, at most 4M; 3.4M salmon sites) annotated against
# the release, in <release>/pool/pool.parquet. The caQTL test draws its matched controls from it, as salmo-snp's
# `snpscore benchmark` does (scripts/caqtl_sets.py).
# Submit: scripts/submit.sh scripts/04_vt_pool.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
release=$RESULTS/$(cfg tools.salmosnp_release)
echo "snpscore pool for $release on $(hostname), $(date '+%F %T')"
"$RESULTS/$(cfg tools.snpscore_venv)/bin/snpscore" pool --release "$release" --threads "${SLURM_CPUS_PER_TASK:-8}" --memory 24GB
ls -la "$release/pool"
echo "done $(date '+%F %T')"
