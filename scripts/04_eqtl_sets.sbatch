#!/bin/bash
#SBATCH --job-name=eqtl_sets
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Benchmark: the Synchrosmolt gill eQTL test sets (scripts/eqtl_synchrosmolt_sets.py; AGENTS.md, Evaluation, "Benchmark
# and QC plan", item 5).
#   - Fetches the two tables of github.com/celiand/eQTL_WGD_salmo at config.yaml benchmark.eqtl_commit into
#     <results>/<benchmark.dir>/eqtl_synchrosmolt/source/, with their sha256 (no licence: an internal test only).
#   - Alleles from salmo-snp's release (synchrosmolt_af.parquet); thresholds benchmark.eqtl_pip_likely and _unlikely.
# Output: <results>/<benchmark.dir>/eqtl_synchrosmolt/ (finemap_sets.tsv, cis_leads.tsv, variants.tsv, summary.tsv).
# Submit: scripts/submit.sh scripts/04_eqtl_sets.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
out=$RESULTS/$(cfg benchmark.dir)/eqtl_synchrosmolt
src=$out/source
mkdir -p "$src"
base_url=https://raw.githubusercontent.com/celiand/eQTL_WGD_salmo/$(cfg benchmark.eqtl_commit)/scripts/Data
for f in synchroLL_cis_finemap.txt cistrans_gene_August.csv; do
  [ -s "$src/$f" ] || curl -sS --fail -L --retry 3 -o "$src/$f" "$base_url/$f"
done
(cd "$src" && sha256sum synchroLL_cis_finemap.txt cistrans_gene_August.csv > SHA256 && echo "commit $(cfg benchmark.eqtl_commit)" >> SHA256)
cat "$src/SHA256"
"$RESULTS/$(cfg tools.snpscore_venv)/bin/python" "$REPO/scripts/eqtl_synchrosmolt_sets.py" "$src" \
  "$RESULTS/$(cfg tools.salmosnp_release)/synchrosmolt_af.parquet" "$RESULTS/$(cfg genome.fasta_plain)" "$out" \
  "$(cfg benchmark.eqtl_pip_likely)" "$(cfg benchmark.eqtl_pip_unlikely)" "$(cfg genome.prefix)"
