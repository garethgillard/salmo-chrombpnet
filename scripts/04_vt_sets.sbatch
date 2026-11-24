#!/bin/bash
#SBATCH --job-name=vt_sets
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Step 4, variant tests: the caQTL test's SNP sets (scripts/caqtl_sets.py, salmo-snp's own matching) for one or more
# tissues and a fold, plus the background sample, in <out dir> (default <results>/variant_tests/fold_<fold>/). Needs
# the pool (scripts/04_vt_pool.sbatch). Several tissues run one after the other, because each run rewrites the folder's
# variants.tsv with every set in it.
# Submit: scripts/submit.sh scripts/04_vt_sets.sbatch <tissue[,tissue...], e.g. Liver> <fold> [background n=100000]
#         [out dir]
#   The benchmark (2026-11-24): scripts/submit.sh scripts/04_vt_sets.sbatch Liver,Brain,Gonad,Muscle 4 100000
#   <results>/benchmark/caqtl
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissues=${1:?usage: 04_vt_sets.sbatch <tissue[,tissue...]> <fold> [background n] [out dir]}
fold=${2:?usage}
n=${3:-100000}
out=${4:-$RESULTS/variant_tests/fold_$fold}
duckdb=$RESULTS/$(cfg tools.duckdb)
for tissue in ${tissues//,/ }; do
  echo "== $tissue"
  "$RESULTS/$(cfg tools.snpscore_venv)/bin/python" "$REPO/scripts/caqtl_sets.py" "$RESULTS/$(cfg tools.salmosnp_release)" \
    "$out" "$tissue" "$RESULTS/folds/fold_$fold.json" "$n" 10 1 "$(cfg genome.prefix)"
  # TSV copies of the columns the benchmark uses: the ChromBPNet image has no parquet reader
  "$duckdb" -c "COPY (SELECT set_role, chrom, pos, ref, alt, chromatin, motif, motif_changed, tier__liver, tier__brain,
    tier__muscle, tier__gonad, tier__gill FROM read_parquet('$out/caqtl_${tissue}_all.parquet'))
    TO '$out/caqtl_${tissue}_all.tsv.gz' (DELIMITER '\t', HEADER true, COMPRESSION gzip)"
done
"$duckdb" -c "COPY (SELECT chrom, pos, ref, alt FROM read_parquet('$out/background.parquet'))
  TO '$out/background.tsv.gz' (DELIMITER '\t', HEADER true, COMPRESSION gzip)"
ls -la "$out"
